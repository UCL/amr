#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CpuAffinity {
    pub requested_cpu: Option<usize>,
    pub pinned: bool,
    pub observed_cpu: Option<usize>,
}

impl CpuAffinity {
    pub fn unpinned() -> Self {
        Self {
            requested_cpu: None,
            pinned: false,
            observed_cpu: current_cpu(),
        }
    }
}

pub fn pin_current_thread(cpu_idx: usize) -> CpuAffinity {
    let pinned = platform_pin_current_thread(cpu_idx);
    CpuAffinity {
        requested_cpu: Some(cpu_idx),
        pinned,
        observed_cpu: current_cpu(),
    }
}

pub fn current_cpu() -> Option<usize> {
    platform_current_cpu()
}

pub fn numa_node_for_cpu(cpu_idx: usize) -> Option<usize> {
    platform_numa_node_for_cpu(cpu_idx)
}

#[cfg(target_os = "linux")]
fn platform_pin_current_thread(cpu_idx: usize) -> bool {
    const CPU_SET_WORDS: usize = 16;
    let bits_per_word = usize::BITS as usize;
    if cpu_idx >= CPU_SET_WORDS * bits_per_word {
        return false;
    }

    let mut set = CpuSet {
        bits: [0; CPU_SET_WORDS],
    };
    set.bits[cpu_idx / bits_per_word] |= 1usize << (cpu_idx % bits_per_word);
    unsafe { sched_setaffinity(0, std::mem::size_of::<CpuSet>(), &set) == 0 }
}

#[cfg(target_os = "linux")]
fn platform_current_cpu() -> Option<usize> {
    let cpu = unsafe { sched_getcpu() };
    (cpu >= 0).then_some(cpu as usize)
}

#[cfg(target_os = "linux")]
fn platform_numa_node_for_cpu(cpu_idx: usize) -> Option<usize> {
    let path = format!("/sys/devices/system/cpu/cpu{cpu_idx}");
    std::fs::read_dir(path)
        .ok()?
        .filter_map(Result::ok)
        .filter_map(|entry| entry.file_name().into_string().ok())
        .find_map(|name| name.strip_prefix("node")?.parse().ok())
}

#[cfg(target_os = "linux")]
#[repr(C)]
struct CpuSet {
    bits: [usize; 16],
}

#[cfg(target_os = "linux")]
extern "C" {
    fn sched_setaffinity(pid: i32, cpusetsize: usize, mask: *const CpuSet) -> i32;
    fn sched_getcpu() -> i32;
}

#[cfg(not(target_os = "linux"))]
fn platform_pin_current_thread(_cpu_idx: usize) -> bool {
    false
}

#[cfg(not(target_os = "linux"))]
fn platform_current_cpu() -> Option<usize> {
    None
}

#[cfg(not(target_os = "linux"))]
fn platform_numa_node_for_cpu(_cpu_idx: usize) -> Option<usize> {
    None
}
