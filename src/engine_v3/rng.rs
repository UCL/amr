//! Reproducible draws keyed by person, epoch, stream and draw index.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CounterRngKey {
    pub seed: u64,
}

impl CounterRngKey {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self { seed }
    }

    #[inline]
    pub fn draw_u64(self, person_id: u64, epoch: u64, stream: u64, draw: u64) -> u64 {
        counter_u64(self.seed, person_id, epoch, stream, draw)
    }
}

#[inline]
pub fn counter_u64(seed: u64, person_id: u64, epoch: u64, stream: u64, draw: u64) -> u64 {
    let counter = seed
        ^ person_id.wrapping_mul(0xA076_1D64_78BD_642F)
        ^ epoch.wrapping_mul(0xE703_7ED1_A0B4_28DB)
        ^ stream.wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
        ^ draw.wrapping_mul(0x5899_65CC_7537_4CC3);
    splitmix64(counter)
}

#[inline]
pub fn splitmix64(mut value: u64) -> u64 {
    value = value.wrapping_add(0x9E37_79B9_7F4A_7C15);
    value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    value ^ (value >> 31)
}
