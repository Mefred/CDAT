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
