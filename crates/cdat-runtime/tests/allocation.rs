use cdat_profile::{Profile, Vertex};
use cdat_runtime::{Budget, Engine};
#[path = "../../../tests/allocation_counter.rs"]
mod allocation_counter;
use allocation_counter::allocations;
#[test]
fn processing_does_not_allocate() {
    check(None, None, false);
    check(Some([1. / 9.; 9]), None, false);
    check(Some([1. / 9.; 9]), Some([1800., 3000.]), false);
    check(Some([1. / 9.; 9]), Some([1800., 3000.]), true);
}
fn engine(
    spectrum: Option<cdat_core::Spectrum>,
    upper_formants: Option<[f32; 2]>,
    joint: bool,
) -> Engine {
    Engine::new(
        Profile {
            id: [0; 16],
            recordings: 1,
            frames: if upper_formants.is_some() { 2000 } else { 500 },
            speech: joint.then_some(cdat_profile::SpeechStats {
                count: 2400,
                mean: [-25.; cdat_core::DETAIL],
                covariance: [4.; cdat_core::MOMENTS],
            }),
            vowels: upper_formants.map(|_| cdat_profile::VowelStats {
                count: 1500,
                mean: [-25.; cdat_core::DETAIL],
                deviation: [7.; cdat_core::DETAIL],
            }),
            harmonic_db: upper_formants.map(|_| cdat_profile::HarmonicBalance {
                levels: [[-6., -18., -20.]; 4],
                counts: [0, 2000, 0],
            }),
            upper_formants,
            spectrum,
            high_fraction: Some(0.2),
            pitch: [100., 150., 220.],
            rms: 0.1,
            noise: vec![cdat_profile::NoiseRegion {
                observations: 25,
                power: [0.125; 8],
            }],
            vertices: vec![Vertex {
                formants: [500., 1500., 2500.],
                confidence: 1.,
                harmonics: [0.125; 8],
            }],
        },
        1.,
        true,
    )
    .unwrap()
}
fn check(spectrum: Option<cdat_core::Spectrum>, upper_formants: Option<[f32; 2]>, joint: bool) {
    let mut e = engine(spectrum, upper_formants, joint);
    let mut bypass = Engine::default();
    let mut history = [[0.; cdat_core::HOP]; 4];
    let lag = if joint { 3 } else { 0 };
    assert_eq!(e.delay_samples(), cdat_core::DELAY + lag * cdat_core::HOP);
    let before = allocations();
    for n in 0..90 {
        let x = std::array::from_fn(|i| {
            let phase = std::f32::consts::TAU * (n * 120 + i) as f32 / 384.;
            if n > 65 {
                f32::NAN
            } else {
                [4., 12., 20., 1.]
                    .iter()
                    .map(|h| (h * phase).sin() * 0.1)
                    .sum()
            }
        });
        let budget = match n {
            20..=24 => Budget::HoldFilter,
            25..=35 => Budget::FadeToDry,
            _ => Budget::Full,
        };
        history.rotate_right(1);
        history[0] = bypass.process(&x);
        let dry = history[lag];
        let y = e.process_with_budget(&x, budget);
        assert!(y.iter().all(|s| s.is_finite()));
        if (30 + lag..=35).contains(&n) {
            if joint {
                assert!(dry.iter().zip(y).all(|(a, b)| (a - b).abs() < 2e-6));
            } else {
                assert_eq!(dry, y);
            }
        }
        if n == 50 {
            assert_ne!(dry, y);
        }
    }
    for n in 0..128 {
        let x = std::array::from_fn(|i| {
            0.1 * (std::f32::consts::TAU * (n * 120 + i) as f32 / 400.).sin()
        });
        if (100..104).contains(&n) {
            assert_eq!(e.emergency_budget(), Budget::HoldTrack);
            let observations = e.voiced;
            let y = e.process_with_budget(&x, Budget::HoldTrack);
            assert_eq!(e.voiced, observations);
            assert!(y.iter().all(|v| v.is_finite()));
        } else {
            if n == 104 {
                assert_eq!(e.emergency_budget(), Budget::FadeToDry);
            }
            e.process(&x);
        }
    }
    assert_eq!(e.emergency_budget(), Budget::HoldTrack);
    e.discontinuity();
    assert_eq!(e.emergency_budget(), Budget::FadeToDry);
    if joint {
        for i in 0..600 {
            let x = std::array::from_fn(|j| 0.1 * ((i * 120 + j) as f32 * 0.03).sin());
            assert!(e.process(&x).iter().all(|v| v.is_finite()));
        }
    }
    let mut seed = 31u32;
    for _ in 0..30 {
        let noise = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed as i32 as f32 / 21474836480.
        });
        assert!(e.process(&noise).iter().all(|s| s.is_finite()));
    }
    assert!(e.shaped > 0);
    e.discontinuity();
    for _ in 0..10 {
        assert_eq!(e.process(&[0.; 120]), [0.; 120]);
    }
    assert_eq!(before, allocations());
    assert!(e.voiced > 0);
}

#[test]
fn short_deadline_bursts_preserve_transposition() {
    // Stress one 10 ms emergency per 57.5 ms on a steady 120 Hz vowel.
    // Compare projection onto the source and target fundamentals at the
    // output against uninterrupted rendering and the dry fallback.
    fn run(fallback: Budget) -> [f64; 2] {
        let mut e = engine(Some([1. / 9.; 9]), Some([1800., 3000.]), true);
        let mut sums = [[0.; 2]; 2];
        for n in 0..1200 {
            let x = std::array::from_fn(|i| {
                let phase = std::f64::consts::TAU * (n * 120 + i) as f64 / 400.;
                (0.1 * phase.sin() + 0.04 * (phase * 2.).sin()) as f32
            });
            let tier = if n >= 400 && n % 23 < 4 {
                fallback
            } else {
                Budget::Full
            };
            let y = e.process_with_budget(&x, tier);
            if n >= 400 {
                for (i, value) in y.into_iter().enumerate() {
                    for (sum, hz) in sums.iter_mut().zip([120., 150.]) {
                        let angle = std::f64::consts::TAU * hz * (n * 120 + i) as f64 / 48000.;
                        sum[0] += value as f64 * angle.sin();
                        sum[1] += value as f64 * angle.cos();
                    }
                }
            }
        }
        sums.map(|[a, b]| a.hypot(b) / 48000.)
    }
    let full = run(Budget::Full);
    let dry = run(Budget::FadeToDry);
    let held = run(Budget::HoldTrack);
    eprintln!("full {full:?} dry {dry:?} held {held:?}");
    assert!(full[1] > 0.02);
    assert!(held[1] > 0.9 * full[1]);
    assert!(held[0] < 0.2 * dry[0]);
}
