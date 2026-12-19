use std::alloc::{alloc_zeroed, dealloc, handle_alloc_error, Layout};
use std::fmt;
use std::marker::PhantomData;
use std::ops::{Deref, DerefMut};
use std::ptr::NonNull;

const HUGE_PAGE_BYTES: usize = 2 * 1024 * 1024;
const BASE_PAGE_BYTES: usize = 4 * 1024;

pub(crate) struct OwnerArenaLayout {
    bytes: usize,
}

impl OwnerArenaLayout {
    pub(crate) const fn new() -> Self {
        Self { bytes: 0 }
    }

    pub(crate) fn add<T>(&mut self, len: usize) -> usize {
        self.bytes = align_up(self.bytes, std::mem::align_of::<T>());
        let offset = self.bytes;
        self.bytes = self
            .bytes
            .checked_add(
                std::mem::size_of::<T>()
                    .checked_mul(len)
                    .expect("owner arena plane size should fit usize"),
            )
            .expect("owner arena size should fit usize");
        offset
    }

    pub(crate) const fn bytes(&self) -> usize {
        self.bytes
    }
}

pub(crate) struct OwnerArena {
    ptr: NonNull<u8>,
    layout: Layout,
}

impl OwnerArena {
    pub(crate) fn new(bytes: usize) -> Self {
        let allocation_bytes = align_up(bytes.max(1), HUGE_PAGE_BYTES);
        let layout = Layout::from_size_align(allocation_bytes, HUGE_PAGE_BYTES)
            .expect("owner arena layout should be valid");
        let ptr = NonNull::new(unsafe { alloc_zeroed(layout) }).unwrap_or_else(|| {
            handle_alloc_error(layout);
        });

        advise_huge_pages(ptr, allocation_bytes);
        // Zeroed allocations can remain lazily mapped. Prefaulting here keeps
        // later random first accesses from fragmenting eligible 2 MiB regions.
        for offset in (0..allocation_bytes).step_by(BASE_PAGE_BYTES) {
            unsafe { ptr.as_ptr().add(offset).write_volatile(0) };
        }
        collapse_huge_pages(ptr, allocation_bytes);

        Self { ptr, layout }
    }

    pub(crate) unsafe fn slice<T>(&self, offset: usize, len: usize) -> ArenaSlice<T> {
        let bytes = std::mem::size_of::<T>()
            .checked_mul(len)
            .expect("owner arena slice size should fit usize");
        assert!(offset <= self.layout.size());
        assert!(bytes <= self.layout.size() - offset);
        let ptr = unsafe { self.ptr.as_ptr().add(offset).cast::<T>() };
        assert_eq!(ptr.align_offset(std::mem::align_of::<T>()), 0);
        ArenaSlice {
            ptr: unsafe { NonNull::new_unchecked(ptr) },
            len,
            marker: PhantomData,
        }
    }
}

impl Drop for OwnerArena {
    fn drop(&mut self) {
        unsafe { dealloc(self.ptr.as_ptr(), self.layout) };
    }
}

// Owner arenas are exclusively owned by one shard and may move with that
// shard between construction and worker execution.
unsafe impl Send for OwnerArena {}

pub(crate) struct ArenaSlice<T> {
    ptr: NonNull<T>,
    len: usize,
    marker: PhantomData<T>,
}

impl<T> Deref for ArenaSlice<T> {
    type Target = [T];

    fn deref(&self) -> &Self::Target {
        unsafe { std::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

impl<T> DerefMut for ArenaSlice<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        unsafe { std::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}

impl<T> AsRef<[T]> for ArenaSlice<T> {
    fn as_ref(&self) -> &[T] {
        self
    }
}

impl<T> AsMut<[T]> for ArenaSlice<T> {
    fn as_mut(&mut self) -> &mut [T] {
        self
    }
}

impl<T: fmt::Debug> fmt::Debug for ArenaSlice<T> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.deref().fmt(formatter)
    }
}

unsafe impl<T: Send> Send for ArenaSlice<T> {}

#[cfg(target_os = "linux")]
fn advise_huge_pages(ptr: NonNull<u8>, bytes: usize) {
    use std::ffi::{c_int, c_void};

    const MADV_HUGEPAGE: c_int = 14;
    unsafe extern "C" {
        fn madvise(addr: *mut c_void, length: usize, advice: c_int) -> c_int;
    }

    let _ = unsafe { madvise(ptr.as_ptr().cast(), bytes, MADV_HUGEPAGE) };
}

#[cfg(not(target_os = "linux"))]
fn advise_huge_pages(_ptr: NonNull<u8>, _bytes: usize) {}

#[cfg(target_os = "linux")]
fn collapse_huge_pages(ptr: NonNull<u8>, bytes: usize) {
    use std::ffi::{c_int, c_void};

    const MADV_COLLAPSE: c_int = 25;
    unsafe extern "C" {
        fn madvise(addr: *mut c_void, length: usize, advice: c_int) -> c_int;
    }

    let _ = unsafe { madvise(ptr.as_ptr().cast(), bytes, MADV_COLLAPSE) };
}

#[cfg(not(target_os = "linux"))]
fn collapse_huge_pages(_ptr: NonNull<u8>, _bytes: usize) {}

fn align_up(value: usize, alignment: usize) -> usize {
    value
        .checked_add(alignment - 1)
        .expect("owner arena alignment should fit usize")
        & !(alignment - 1)
}

#[cfg(test)]
mod tests {
    use super::{OwnerArena, OwnerArenaLayout};

    #[test]
    fn typed_planes_are_disjoint_and_mutable() {
        let mut layout = OwnerArenaLayout::new();
        let bytes_offset = layout.add::<u8>(37);
        let words_offset = layout.add::<u64>(19);
        let arena = OwnerArena::new(layout.bytes());
        let mut bytes = unsafe { arena.slice::<u8>(bytes_offset, 37) };
        let mut words = unsafe { arena.slice::<u64>(words_offset, 19) };

        bytes.fill(7);
        words.fill(0xA17E_5EED_D15E_A5E5);

        assert!(bytes.iter().all(|&value| value == 7));
        assert!(words.iter().all(|&value| value == 0xA17E_5EED_D15E_A5E5));
    }
}
