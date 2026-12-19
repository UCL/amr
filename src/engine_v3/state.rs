//! Cache-line aligned columns for worker-owned data.

use std::alloc::{alloc, dealloc, handle_alloc_error, Layout};
use std::marker::PhantomData;
use std::ptr::NonNull;
use std::slice;

const COLUMN_ALIGN: usize = 64;

pub struct AlignedColumn<T: Copy> {
    ptr: NonNull<T>,
    len: usize,
    layout: Option<Layout>,
    _marker: PhantomData<T>,
}

unsafe impl<T: Copy + Send> Send for AlignedColumn<T> {}
unsafe impl<T: Copy + Sync> Sync for AlignedColumn<T> {}

impl<T: Copy> AlignedColumn<T> {
    pub fn filled(len: usize, value: T) -> Self {
        if len == 0 {
            return Self {
                ptr: NonNull::dangling(),
                len,
                layout: None,
                _marker: PhantomData,
            };
        }

        let layout = aligned_array_layout::<T>(len);
        let raw = unsafe { alloc(layout) };
        let ptr = match NonNull::new(raw.cast::<T>()) {
            Some(ptr) => ptr,
            None => handle_alloc_error(layout),
        };
        for idx in 0..len {
            unsafe {
                ptr.as_ptr().add(idx).write(value);
            }
        }
        Self {
            ptr,
            len,
            layout: Some(layout),
            _marker: PhantomData,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub fn as_slice(&self) -> &[T] {
        unsafe { slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [T] {
        unsafe { slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }

    #[inline]
    pub fn as_ptr(&self) -> *const T {
        self.ptr.as_ptr()
    }

    #[inline]
    pub fn alignment_offset(&self) -> usize {
        self.as_ptr() as usize % COLUMN_ALIGN
    }
}

impl<T: Copy> Drop for AlignedColumn<T> {
    fn drop(&mut self) {
        if let Some(layout) = self.layout {
            unsafe {
                dealloc(self.ptr.as_ptr().cast::<u8>(), layout);
            }
        }
    }
}

fn aligned_array_layout<T>(len: usize) -> Layout {
    let array = Layout::array::<T>(len).expect("v3 column layout should fit address space");
    array
        .align_to(COLUMN_ALIGN)
        .expect("v3 column alignment should be valid")
        .pad_to_align()
}
