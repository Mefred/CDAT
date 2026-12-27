mod noise;
use cdat_analysis::{offline, HISTORY};
use cdat_core::{HOP, MAX_VERTICES};
use cdat_profile::{Profile, Vertex};
use sha2::{Digest, Sha256};

#[derive(Default)]
pub struct Compiler {
    hash: Sha256,
    noise: noise::NoiseCorpus,
    recordings: u32,
    fractions: Vec<f64>,
    frames: Vec<(f64, f64, Vertex)>,
}
impl Compiler {
    pub fn add(&mut self, x: &[f64]) -> Result<usize, &'static str> {
        if x.iter().any(|v| !v.is_finite() || v.abs() > 1.) {
            return Err("invalid PCM level");
        }
        self.hash.update((x.len() as u64).to_le_bytes());
        for s in x {
            self.hash.update(s.to_le_bytes())
        }
        self.recordings += 1;
        self.noise.add(x);
        let before = self.frames.len();
        for (i, chunk) in x.windows(HISTORY).step_by(4 * HOP).enumerate() {
            let Some(e) = offline(chunk.try_into().unwrap(), (i * 4 * HOP) as i64 + 960) else {
                continue;
            };
            if e.confidence < 0.4 {
                continue;
            }
            // Prime the crossover on the first half of the history.
            let mut split = cdat_core::VoicedSplit::default();
            let mut total = 0.;
            let mut high = 0.;
            for (j, &sample) in chunk.iter().enumerate() {
                let y = split.high(sample);
                if j >= HISTORY / 2 {
                    high += y * y;
                    total += sample * sample;
                }
            }
            self.fractions.push((high / total.max(1e-12)).min(1.));
            let sum = e.amplitude.iter().sum::<f64>();
            self.frames.push((
                e.pitch,
                e.rms,
                Vertex {
                    formants: e.formants.map(|x| x as f32),
                    confidence: e.confidence as f32,
                    harmonics: e.amplitude.map(|x| (x / sum) as f32),
                },
            ));
        }
        Ok(self.frames.len() - before)
    }
    pub fn finish(mut self) -> Result<Profile, &'static str> {
        let n = self.frames.len();
        if n == 0 {
            return Err("no reliable oral voiced frames");
        }
        self.frames.sort_by(|a, b| a.0.total_cmp(&b.0));
        let pitch = [10, 50, 90].map(|q| self.frames[(n - 1) * q / 100].0 as f32);
        self.frames.sort_by(|a, b| a.1.total_cmp(&b.1));
        let rms = self.frames[n / 2].1 as f32;
        // Confidence weighted farthest-point sampling in log frequency.
        let mut distances = vec![1.; n];
        let mut vertices = Vec::new();
        for _ in 0..MAX_VERTICES {
            let mut best = 0.0004;
            let mut selected = None;
            for ((_, _, v), d) in self.frames.iter().zip(&distances) {
                let score = *d * v.confidence as f64;
                if score > best {
                    best = score;
                    selected = Some(*v);
                }
            }
            let Some(v) = selected else { break };
            vertices.push(v);
            for ((_, _, u), d) in self.frames.iter().zip(&mut distances) {
                let dist = u
                    .formants
                    .iter()
                    .zip(v.formants)
                    .map(|(&x, y)| (x as f64 / y as f64).ln().powi(2))
                    .sum::<f64>();
                *d = d.min(dist);
            }
        }
        vertices.sort_by(|a, b| a.formants[0].total_cmp(&b.formants[0]));
        let high_fraction = (n >= 500).then(|| {
            self.fractions.sort_by(f64::total_cmp);
            self.fractions[n / 2] as f32
        });
        let p = Profile {
            high_fraction,
            id: self.hash.finalize()[..16].try_into().unwrap(),
            recordings: self.recordings,
            frames: n.try_into().map_err(|_| "too many frames")?,
            pitch,
            rms,
            noise: self.noise.regions(),
            vertices,
        };
        p.validate()?;
        Ok(p)
    }
}

#[test]
fn sustained_coverage_enables_repeatable_balance() {
    let tone: Vec<_> = (0..(HISTORY + 499 * 4 * HOP))
        .map(|i| {
            let phase = std::f64::consts::TAU * i as f64 / 384.;
            0.1 * (phase.sin() + (4. * phase).sin() + (12. * phase).sin() + (20. * phase).sin())
        })
        .collect();
    let compile = || {
        let mut compiler = Compiler::default();
        assert_eq!(compiler.add(&tone).unwrap(), 500);
        compiler.finish().unwrap()
    };
    let p = compile();
    assert!((0.3..0.6).contains(&p.high_fraction.unwrap()));
    assert_eq!(p.encode().unwrap(), compile().encode().unwrap());
}
