use cdat_profile::{Profile, LIMIT};
use sha2::{Digest, Sha256};
const REFERENCE: &[u8] = include_bytes!("../../../fixtures/reference.cdvp");

#[test]
fn python_vector() {
    let p = Profile::decode(REFERENCE).unwrap();
    assert_eq!(p.vertices[1].formants, [600., 1500., 2700.]);
    assert_eq!(p.pitch, [110., 140., 160.]);
    assert_eq!(p.encode().unwrap(), REFERENCE);
}

#[test]
fn deterministic_mutation_fuzz() {
    let mut seed = 42u32;
    let mut random = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed >> 8) as usize
    };
    for i in 0..2048 {
        let mut file = REFERENCE.to_vec();
        if i % 3 == 0 {
            file.resize(random() % (LIMIT + 128), 0)
        }
        if file.is_empty() {
            continue;
        }
        for _ in 0..1 + random() % 12 {
            let j = random() % file.len();
            file[j] ^= 1 << (random() % 8);
        }
        if i % 2 == 0 && file.len() >= 32 {
            let end = file.len() - 32;
            file[end..].fill(0);
            let hash = Sha256::digest(&file);
            file[end..].copy_from_slice(&hash);
        }
        if let Ok(p) = Profile::decode(&file) {
            assert_eq!(p.encode().unwrap(), file);
        }
    }
}

#[test]
fn noise_extension_requires_valid_measured_regions() {
    use cdat_profile::NoiseRegion;
    let mut p = Profile::decode(REFERENCE).unwrap();
    for i in 0..4 {
        let mut power = [0.; 8];
        power[i + 2] = 1.;
        p.noise.push(NoiseRegion {
            observations: 15,
            power,
        });
        let b = p.encode().unwrap();
        assert_eq!(b[6], 1);
        assert_eq!(Profile::decode(&b).unwrap(), p);
        let offset = u64::from_le_bytes(b[584..592].try_into().unwrap()) as usize;
        for (pos, value) in [
            (4, 1u32),
            (600, u32::MAX),
            (offset, 4),
            (offset + 4, f32::NAN.to_bits()),
            (offset + 4, 1f32.to_bits()),
        ] {
            let mut bad = b.clone();
            bad[pos..pos + 4].copy_from_slice(&value.to_le_bytes());
            let end = bad.len() - 32;
            bad[end..].fill(0);
            let hash = Sha256::digest(&bad);
            bad[end..].copy_from_slice(&hash);
            assert!(Profile::decode(&bad).is_err());
        }
    }
    p.noise.reverse();
    assert!(p.encode().is_err());
}

#[test]
fn voiced_extension_checks_support_and_fraction() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    p.high_fraction = Some(0.25);
    p.frames = 499;
    assert!(p.encode().is_err());
    p.frames = 500;
    for noise in [false, true] {
        if noise {
            p.noise.push(cdat_profile::NoiseRegion {
                observations: 20,
                power: [0.125; 8],
            });
        }
        let data = p.encode().unwrap();
        assert_eq!(data[6], 2);
        assert_eq!(Profile::decode(&data).unwrap(), p);
        let pos = u64::from_le_bytes(data[136..144].try_into().unwrap()) as usize + 16;
        for invalid in [f32::NAN, -0.01, 1.01] {
            let mut bad = data.clone();
            bad[pos..pos + 4].copy_from_slice(&invalid.to_le_bytes());
            let end = bad.len() - 32;
            bad[end..].fill(0);
            let hash = Sha256::digest(&bad);
            bad[end..].copy_from_slice(&hash);
            assert!(Profile::decode(&bad).is_err());
        }
    }
}

#[test]
fn spectrum_requires_valid_normalized_powers_and_coverage() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    p.frames = 500;
    p.spectrum = Some([1. / 9.; 9]);
    assert!(p.encode().is_err());
    p.high_fraction = Some(0.15);
    for with_noise in [false, true] {
        if with_noise {
            p.noise.push(cdat_profile::NoiseRegion {
                observations: 30,
                power: [0.125; 8],
            });
        }
        let data = p.encode().unwrap();
        assert_eq!(data[6], 3);
        assert_eq!(Profile::decode(&data).unwrap(), p);
        let pos = u64::from_le_bytes(data[136..144].try_into().unwrap()) as usize + 20;
        for invalid in [f32::NAN, f32::INFINITY, -0.1, 0.8] {
            let mut bad = data.clone();
            bad[pos..pos + 4].copy_from_slice(&invalid.to_le_bytes());
            let end = bad.len() - 32;
            bad[end..].fill(0);
            let hash = Sha256::digest(&bad);
            bad[end..].copy_from_slice(&hash);
            assert!(Profile::decode(&bad).is_err());
        }
    }
}

#[test]
fn upper_formants_require_spectrum_coverage_and_order() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    p.high_fraction = Some(0.2);
    p.upper_formants = Some([1750., 2950.]);
    p.frames = 1000;
    assert!(p.encode().is_err());
    p.spectrum = Some([1. / 9.; 9]);
    p.frames = 999;
    assert!(p.encode().is_err());
    p.frames = 1000;
    let data = p.encode().unwrap();
    assert_eq!(data[6], 4);
    assert_eq!(Profile::decode(&data).unwrap(), p);
    let base = u64::from_le_bytes(data[136..144].try_into().unwrap()) as usize;
    for (offset, bad) in [(56, f32::NAN), (56, 499.), (60, 1800.), (60, 5001.)] {
        let mut bytes = data.clone();
        bytes[base + offset..base + offset + 4].copy_from_slice(&bad.to_le_bytes());
        let end = bytes.len() - 32;
        bytes[end..].fill(0);
        let hash = Sha256::digest(&bytes);
        bytes[end..].copy_from_slice(&hash);
        assert!(Profile::decode(&bytes).is_err());
    }
}

#[test]
fn conditional_harmonics_validate_coverage_and_fall_back() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    let db = cdat_profile::HarmonicBalance {
        levels: [[-6., -17., -22.], [1.; 3], [-8., -20., -25.], [-20.; 3]],
        counts: [0, 2000, 0],
    };
    assert_eq!(db.at(0.7), db.levels[0]);
    assert_eq!(db.at(1.5), db.levels[0]);
    assert!(db.at(1.)[1] < -19.);
    p.frames = 2000;
    p.harmonic_db = Some(db);
    assert!(p.encode().is_err());
    p.high_fraction = Some(0.2);
    p.spectrum = Some([1. / 9.; 9]);
    p.upper_formants = Some([1750., 2875.]);
    let data = p.encode().unwrap();
    assert_eq!(data[6], 5);
    assert_eq!(Profile::decode(&data).unwrap(), p);
    for (offset, word) in [
        (64, f32::NAN.to_bits()),
        (108, 31f32.to_bits()),
        (112, u32::MAX),
        (116, 1999),
    ] {
        let mut bytes = data.clone();
        let base = u64::from_le_bytes(bytes[136..144].try_into().unwrap()) as usize;
        bytes[base + offset..base + offset + 4].copy_from_slice(&word.to_le_bytes());
        let end = bytes.len() - 32;
        bytes[end..].fill(0);
        let hash = Sha256::digest(&bytes);
        bytes[end..].copy_from_slice(&hash);
        assert!(Profile::decode(&bytes).is_err());
    }
}

#[test]
fn vowel_statistics_require_coverage_and_bounded_finite_moments() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    p.frames = 2000;
    p.high_fraction = Some(0.2);
    p.spectrum = Some([1. / 9.; 9]);
    p.upper_formants = Some([1750., 2875.]);
    p.vowels = Some(cdat_profile::VowelStats {
        count: 1000,
        mean: [-30.; cdat_core::DETAIL],
        deviation: [10.; cdat_core::DETAIL],
    });
    assert!(p.encode().is_err());
    p.harmonic_db = Some(cdat_profile::HarmonicBalance {
        levels: [[-10.; 3]; 4],
        counts: [300, 1400, 300],
    });
    let data = p.encode().unwrap();
    assert_eq!(data[6], 6);
    assert_eq!(Profile::decode(&data).unwrap(), p);
    assert!(data.len() <= cdat_profile::LIMIT);
    for (offset, value) in [
        (124, 999),
        (124, 2001),
        (128, 0.1f32.to_bits()),
        (204, f32::NAN.to_bits()),
        (208, (-1f32).to_bits()),
        (284, 41f32.to_bits()),
    ] {
        let mut bytes = data.clone();
        let base = u64::from_le_bytes(bytes[136..144].try_into().unwrap()) as usize;
        bytes[base + offset..base + offset + 4].copy_from_slice(&value.to_le_bytes());
        let end = bytes.len() - 32;
        bytes[end..].fill(0);
        let hash = Sha256::digest(&bytes);
        bytes[end..].copy_from_slice(&hash);
        assert!(Profile::decode(&bytes).is_err());
    }
}

#[test]
fn joint_envelope_rejects_invalid_even_when_checksum_matches() {
    let mut p = Profile::decode(REFERENCE).unwrap();
    p.frames = 2000;
    p.high_fraction = Some(0.1);
    p.spectrum = Some([1. / 9.; 9]);
    p.upper_formants = Some([1600., 2800.]);
    p.harmonic_db = Some(cdat_profile::HarmonicBalance {
        levels: [[-8.; 3]; 4],
        counts: [0, 2000, 0],
    });
    p.speech = Some(cdat_profile::SpeechStats {
        count: 3400,
        mean: [-25.; cdat_core::DETAIL],
        covariance: [4.; cdat_core::MOMENTS],
    });
    assert!(p.encode().is_err());
    p.vowels = Some(cdat_profile::VowelStats {
        count: 1500,
        mean: [-25.; cdat_core::DETAIL],
        deviation: [2.; cdat_core::DETAIL],
    });
    let bytes = p.encode().unwrap();
    assert_eq!(bytes[6], 7);
    assert_eq!(Profile::decode(&bytes).unwrap(), p);
    assert!(bytes.len() <= cdat_profile::LIMIT);
    for (offset, value) in [
        (288, 1999),
        (292, f32::NAN.to_bits()),
        (372, (-1f32).to_bits()),
        (376, 8f32.to_bits()),
        (1208, f32::INFINITY.to_bits()),
    ] {
        let mut data = bytes.clone();
        let base = u64::from_le_bytes(data[136..144].try_into().unwrap()) as usize;
        data[base + offset..base + offset + 4].copy_from_slice(&value.to_le_bytes());
        let end = data.len() - 32;
        data[end..].fill(0);
        let hash = Sha256::digest(&data);
        data[end..].copy_from_slice(&hash);
        assert!(Profile::decode(&data).is_err());
    }
}
