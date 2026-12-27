pub const RATE: usize = 48000;
pub const HOP: usize = 120;
pub const WINDOW: usize = 960;
pub const FFT: usize = 1024;
pub const DELAY: usize = WINDOW - HOP;
pub const TAPS: usize = 128;
pub const MAX_VERTICES: usize = 16;
pub type Block = [f32; HOP];
