// Shared by test binaries only. Count on the current test thread so the
// harness and unrelated parallel tests cannot affect the measurement.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
struct Counter;
thread_local! {
    static CALLS: Cell<usize> = const {Cell::new(0)};
}
#[global_allocator]
static ALLOC: Counter = Counter;
pub fn allocations() -> usize {
    CALLS.with(Cell::get)
}

// SAFETY: forward each request and its original layout to System unchanged.
// The non-dropping TLS cell requires no heap storage.
unsafe impl GlobalAlloc for Counter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let _ = CALLS.try_with(|n| n.set(n.get().wrapping_add(1)));
        unsafe { System.alloc(l) }
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) }
    }
}
