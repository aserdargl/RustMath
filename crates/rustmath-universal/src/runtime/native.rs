//! x86-64 leaf kernel. The only pointer is supplied by the executor.
//! Each displacement is a checked, fixed offset into the private f64 slice.
use super::graph::{Node, Op::*};
use dynasmrt::{AssemblyOffset, DynasmApi, ExecutableBuffer, dynasm};
pub(super) struct Kernel {
    code: ExecutableBuffer,
    slots: usize,
    variable: Option<usize>,
}
impl Kernel {
    pub fn build(nodes: &[Node]) -> Option<Self> {
        let mut ops = dynasmrt::x64::Assembler::new().ok()?;
        #[cfg(windows)]
        dynasm!(ops ; .arch x64 ; mov rax,rcx);
        #[cfg(not(windows))]
        dynasm!(ops ; .arch x64 ; mov rax,rdi);
        let offset = |x: usize| i32::try_from(x.checked_mul(8)?).ok();
        for (i, &Node(op, a, b)) in nodes.iter().enumerate() {
            if matches!(op, X | Lit(_)) {
                continue;
            }
            if a >= i || b >= i {
                return None;
            }
            let (dst, l, r) = (offset(i)?, offset(a)?, offset(b)?);
            dynasm!(ops ; .arch x64 ; movsd xmm0, QWORD [rax+l]);
            match op {
                Add => dynasm!(ops ; addsd xmm0,QWORD [rax+r]),
                Sub => dynasm!(ops ; subsd xmm0,QWORD [rax+r]),
                Mul => dynasm!(ops ; mulsd xmm0,QWORD [rax+r]),
                Div => dynasm!(ops ; divsd xmm0,QWORD [rax+r]),
                Square => dynasm!(ops ; mulsd xmm0,xmm0),
                Sqrt => dynasm!(ops ; sqrtsd xmm0,xmm0),
                _ => return None,
            }
            dynasm!(ops ; movsd QWORD [rax+dst],xmm0);
        }
        dynasm!(ops ; ret);
        Some(Self {
            code: ops.finalize().ok()?,
            slots: nodes.len(),
            variable: nodes.iter().position(|n| n.0 == X),
        })
    }
    pub fn run(&self, x: f64, slots: &mut [f64]) {
        if let Some(i) = self.variable {
            slots[i] = x;
        }
        assert_eq!(self.slots, slots.len());
        // SAFETY: the buffer is executable and live for this call, the leaf
        // uses only volatile registers in both C ABIs and accesses slots
        // checked at construction. No addresses come from the expression.
        unsafe {
            let f: unsafe extern "C" fn(*mut f64) =
                std::mem::transmute(self.code.ptr(AssemblyOffset(0)));
            f(slots.as_mut_ptr())
        }
    }
}
