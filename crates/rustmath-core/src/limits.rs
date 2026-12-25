//! Time limit and cancellation for symbolic work on the current thread.
//!
//! [`run`] stops the computation inside the next call of `simplify`, `eval` or a polynomial
//! product. Nothing is returned from a stopped computation, so a partial result can never be
//! taken for a complete one.
use std::cell::{Cell, RefCell};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, Instant};

/// Shared flag that stops a running computation from another thread.
#[derive(Debug, Clone, Default)]
pub struct Cancel(Arc<AtomicBool>);

impl Cancel {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Limit {
    end: Option<Instant>,
    cancel: Cancel,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stopped {
    TimeLimit,
    Cancelled,
}

impl std::fmt::Display for Stopped {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TimeLimit => "Süre sınırı doldu; sonuç üretilmedi",
            Self::Cancelled => "İşlem iptal edildi; sonuç üretilmedi",
        })
    }
}

/// Payload of the unwinding that leaves a stopped computation.
struct Leave;

/// Failure of a helper thread; a stop continues on the waiting thread.
pub(crate) fn helper_failed(payload: Box<dyn std::any::Any + Send>) -> String {
    if payload.is::<Leave>() {
        std::panic::resume_unwind(payload);
    }
    "Sembolik hesaplama başarısız oldu".into()
}

thread_local! {
    static ACTIVE: Cell<bool> = const { Cell::new(false) };
    static TICKS: Cell<u32> = const { Cell::new(0) };
    static LIMIT: RefCell<Option<Limit>> = const { RefCell::new(None) };
}

pub(crate) fn current() -> Option<Limit> {
    if ACTIVE.with(Cell::get) { LIMIT.with(|l| l.borrow().clone()) } else { None }
}

/// Install the limit of the calling thread on a helper thread.
pub(crate) fn adopt(limit: Option<Limit>) {
    ACTIVE.with(|a| a.set(limit.is_some()));
    LIMIT.with(|l| *l.borrow_mut() = limit);
}

fn state(limit: &Limit) -> Option<Stopped> {
    if limit.cancel.is_cancelled() {
        Some(Stopped::Cancelled)
    } else if limit.end.is_some_and(|end| Instant::now() >= end) {
        Some(Stopped::TimeLimit)
    } else {
        None
    }
}

/// Leave the computation when the limit is over. Costs one thread-local read otherwise.
#[inline]
pub fn tick() {
    if ACTIVE.with(Cell::get) {
        slow_tick();
    }
}

#[cold]
fn slow_tick() {
    let count = TICKS.with(|t| {
        t.set(t.get().wrapping_add(1));
        t.get()
    });
    if count.is_multiple_of(32) && !std::thread::panicking() && LIMIT.with(|l| l.borrow().as_ref().and_then(state)).is_some() {
        std::panic::resume_unwind(Box::new(Leave));
    }
}

struct Restore(Option<Limit>);
impl Drop for Restore {
    fn drop(&mut self) {
        adopt(self.0.take());
    }
}

/// Tighten the deadline without losing the caller's cancellation flag.
pub fn with_deadline<T>(time: Option<Duration>, f: impl FnOnce() -> T) -> Result<T, Stopped> {
    let cancel = current().map(|limit| limit.cancel).unwrap_or_default();
    run(time, &cancel, f)
}

/// Run `f` with a time limit and a cancel flag. An enclosing limit stays in force.
pub fn run<T>(time: Option<Duration>, cancel: &Cancel, f: impl FnOnce() -> T) -> Result<T, Stopped> {
    let outer = current();
    let mut end = time.map(|t| Instant::now() + t);
    if let Some(o) = outer.as_ref().and_then(|o| o.end) {
        end = Some(end.map_or(o, |e| e.min(o)));
    }
    let limit = Limit { end, cancel: cancel.clone() };
    let restore = Restore(outer);
    adopt(Some(limit.clone()));
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    drop(restore);
    match result {
        // A helper thread that was stopped looks like an ordinary failure to its caller.
        Ok(value) => state(&limit).map_or(Ok(value), Err),
        Err(payload) if payload.is::<Leave>() => Err(state(&limit).unwrap_or(Stopped::TimeLimit)),
        Err(payload) => std::panic::resume_unwind(payload),
    }
}
