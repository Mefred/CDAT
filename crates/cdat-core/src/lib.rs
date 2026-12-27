pub const RATE: usize = 48000;
pub const HOP: usize = 120;
pub const WINDOW: usize = 960;
pub const FFT: usize = 1024;
pub const DELAY: usize = WINDOW - HOP;
pub const TAPS: usize = 128;
pub const MAX_VERTICES: usize = 16;
pub type Block = [f32; HOP];

/// Two cascaded bilinear high-pass sections at 600 Hz, unity at Nyquist.
#[derive(Default)]
pub struct VoicedSplit([f64; 2]);
impl VoicedSplit {
    pub fn high(&mut self, mut sample: f64) -> f64 {
        const G: f64 = 0.037_804_754_170_896_5; // tan(pi/80)/(1+tan(pi/80))
        for state in &mut self.0 {
            let delta = sample - *state;
            *state += 2. * G * delta;
            sample = (1. - G) * delta;
        }
        sample
    }
}
