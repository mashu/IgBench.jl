mod align;
mod score;

pub use align::{overlap_align, project_query_span};
pub use score::{allele_score, call_field_empty, span_exact, span_iou, span_start, span_end, span_stop, Span};

use std::cell::RefCell;
use std::slice;
use std::str;

thread_local! {
    static LAST: RefCell<Vec<u8>> = RefCell::new(Vec::new());
}

fn read_str<'a>(ptr: *const u8, len: usize) -> &'a str {
    unsafe { str::from_utf8_unchecked(slice::from_raw_parts(ptr, len)) }
}

#[no_mangle]
pub extern "C" fn igb_alloc(n: usize) -> *mut u8 {
    let mut v = Vec::with_capacity(n);
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

#[no_mangle]
pub unsafe extern "C" fn igb_free(ptr: *mut u8, n: usize) {
    if ptr.is_null() || n == 0 {
        return;
    }
    let _ = Vec::from_raw_parts(ptr, 0, n);
}

#[no_mangle]
pub extern "C" fn igb_out_ptr() -> *const u8 {
    LAST.with(|c| c.borrow().as_ptr())
}

#[no_mangle]
pub extern "C" fn igb_out_len() -> u32 {
    LAST.with(|c| c.borrow().len() as u32)
}

#[no_mangle]
pub extern "C" fn igb_allele_score(pp: *const u8, pl: usize, gp: *const u8, gl: usize) -> f64 {
    allele_score(read_str(pp, pl), read_str(gp, gl))
}

#[no_mangle]
pub extern "C" fn igb_span_start(ps: i32, pe: i32, gs: i32, ge: i32) -> f64 {
    span_start(Span { start: ps, stop: pe }, Span { start: gs, stop: ge })
}

#[no_mangle]
pub extern "C" fn igb_span_stop(ps: i32, pe: i32, gs: i32, ge: i32) -> f64 {
    span_stop(Span { start: ps, stop: pe }, Span { start: gs, stop: ge })
}

#[no_mangle]
pub extern "C" fn igb_span_exact(ps: i32, pe: i32, gs: i32, ge: i32) -> f64 {
    span_exact(Span { start: ps, stop: pe }, Span { start: gs, stop: ge })
}

#[no_mangle]
pub extern "C" fn igb_span_iou(ps: i32, pe: i32, gs: i32, ge: i32) -> f64 {
    span_iou(Span { start: ps, stop: pe }, Span { start: gs, stop: ge })
}

fn put_out(parts: &[&str]) {
    LAST.with(|c| {
        let mut buf = c.borrow_mut();
        buf.clear();
        for p in parts {
            let b = p.as_bytes();
            buf.extend_from_slice(&(b.len() as u32).to_le_bytes());
            buf.extend_from_slice(b);
        }
    });
}

#[no_mangle]
pub extern "C" fn igb_overlap_align(ap: *const u8, al: usize, bp: *const u8, bl: usize) -> u32 {
    let (qa, sa, mid) = overlap_align(read_str(ap, al), read_str(bp, bl));
    put_out(&[&qa, &sa, &mid]);
    igb_out_len()
}

#[no_mangle]
pub extern "C" fn igb_project_span(qp: *const u8, ql: usize, start: i32, stop: i32) -> u32 {
    let out = project_query_span(read_str(qp, ql), start, stop);
    put_out(&[&out]);
    igb_out_len()
}
