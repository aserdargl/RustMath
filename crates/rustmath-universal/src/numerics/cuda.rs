//! Optional CUDA driver API. A private context owns all device allocations
//! and the module. Destroying it pops it and restores the caller's context.
use std::ffi::{CStr, c_void};
type Handle = *mut c_void;
#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryExA(name: *const u8, file: Handle, flags: u32) -> Handle;
    fn GetProcAddress(module: Handle, name: *const u8) -> Handle;
    fn FreeLibrary(module: Handle) -> i32;
}
struct Library(Handle);
impl Drop for Library {
    fn drop(&mut self) {
        unsafe {
            FreeLibrary(self.0);
        }
    }
}
type Destroy = unsafe extern "system" fn(Handle) -> i32;
struct Context(Handle, Destroy);
impl Drop for Context {
    fn drop(&mut self) {
        unsafe {
            (self.1)(self.0);
        }
    }
}
const PTX:&CStr=cr#"
.version 7.0
.target sm_75
.address_size 64
.visible .entry product(.param .u64 A,.param .u64 X,.param .u64 Y,.param .u32 rows,.param .u32 cols){
.reg .pred p;
.reg .b32 r<9>;
.reg .b64 q<9>;
.reg .f64 d<4>;
ld.param.u64 q0,[A];
ld.param.u64 q1,[X];
ld.param.u64 q2,[Y];
ld.param.u32 r0,[rows];
ld.param.u32 r1,[cols];
mov.u32 r2,%ctaid.x;
mov.u32 r3,%ntid.x;
mov.u32 r4,%tid.x;
mad.lo.u32 r5,r2,r3,r4;
setp.ge.u32 p,r5,r0;
@p bra DONE;
mov.u32 r6,0;
mov.f64 d0,0d0000000000000000;
LOOP:
mad.lo.u32 r7,r6,r0,r5;
mul.wide.u32 q3,r7,8;
add.u64 q4,q0,q3;
mul.wide.u32 q5,r6,8;
add.u64 q6,q1,q5;
ld.global.f64 d1,[q4];
ld.global.f64 d2,[q6];
fma.rn.f64 d0,d1,d2,d0;
add.u32 r6,r6,1;
setp.lt.u32 p,r6,r1;
@p bra LOOP;
mul.wide.u32 q7,r5,8;
add.u64 q8,q2,q7;
st.global.f64 [q8],d0;
DONE:
ret;
}
"#;
fn check(code: i32) -> Result<(), String> {
    if code == 0 {
        Ok(())
    } else {
        Err(format!("CUDA hata kodu {code}"))
    }
}
pub(super) fn run(a: &[f64], x: &[f64]) -> Result<Vec<f64>, String> {
    let mut n = (a.len() / x.len()) as u32;
    let mut m = x.len() as u32;
    let mut transposed = vec![0.; a.len()];
    for (i, row) in a.chunks_exact(x.len()).enumerate() {
        for (j, v) in row.iter().enumerate() {
            transposed[j * n as usize + i] = *v
        }
    }
    let mut y = vec![0f64; n as usize];
    let null = std::ptr::null_mut();
    // SAFETY: resolve only versioned driver signatures from System32. All
    // pointers are valid until the synchronous DtoH copy completes. PTX uses
    // a guarded row and a bounded column index, n*m <= i32::MAX.
    unsafe {
        let h = LoadLibraryExA(c"nvcuda.dll".as_ptr().cast(), null, 0x800);
        if h.is_null() {
            return Err("NVIDIA CUDA sürücüsü bulunamadı".into());
        }
        let lib = Library(h);
        macro_rules! api{($name:literal,$($ty:ty),*)=>{{
 let ptr=GetProcAddress(lib.0,concat!($name,"\0").as_ptr());
 if ptr.is_null(){return Err(format!("CUDA işlevi eksik: {}",$name))}
 std::mem::transmute::<Handle,unsafe extern "system" fn($($ty),*)->i32>(ptr)
 }}}
        check(api!("cuInit", u32)(0))?;
        let mut device = 0;
        check(api!("cuDeviceGet", *mut i32, i32)(&mut device, 0))?;
        let destroy = api!("cuCtxDestroy_v2", Handle);
        let mut ctx = null;
        check(api!("cuCtxCreate_v2", *mut Handle, u32, i32)(
            &mut ctx, 0, device,
        ))?;
        let _ctx = Context(ctx, destroy);
        let mut module = null;
        check(api!("cuModuleLoadData", *mut Handle, *const c_void)(
            &mut module,
            PTX.as_ptr().cast(),
        ))?;
        let mut fun = null;
        check(api!("cuModuleGetFunction", *mut Handle, Handle, *const i8)(
            &mut fun,
            module,
            c"product".as_ptr(),
        ))?;
        let alloc = api!("cuMemAlloc_v2", *mut u64, usize);
        let copy = api!("cuMemcpyHtoD_v2", u64, *const f64, usize);
        let (mut da, mut dx, mut dy) = (0, 0, 0);
        check(alloc(&mut da, std::mem::size_of_val(a)))?;
        check(alloc(&mut dx, std::mem::size_of_val(x)))?;
        check(alloc(&mut dy, y.len() * 8))?;
        check(copy(da, transposed.as_ptr(), std::mem::size_of_val(a)))?;
        check(copy(dx, x.as_ptr(), std::mem::size_of_val(x)))?;
        let mut args = [
            (&raw mut da).cast(),
            (&raw mut dx).cast(),
            (&raw mut dy).cast(),
            (&raw mut n).cast(),
            (&raw mut m).cast(),
        ];
        check(api!(
            "cuLaunchKernel",
            Handle,
            u32,
            u32,
            u32,
            u32,
            u32,
            u32,
            u32,
            Handle,
            *mut Handle,
            *mut Handle
        )(
            fun,
            n.div_ceil(128),
            1,
            1,
            128,
            1,
            1,
            0,
            null,
            args.as_mut_ptr(),
            std::ptr::null_mut(),
        ))?;
        check(api!("cuMemcpyDtoH_v2", *mut f64, u64, usize)(
            y.as_mut_ptr(),
            dy,
            y.len() * 8,
        ))?;
    }
    if !y.iter().all(|v| v.is_finite()) {
        return Err("Sonlu olmayan CUDA çıktısı".into());
    }
    Ok(y)
}
