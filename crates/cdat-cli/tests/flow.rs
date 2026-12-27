use std::process::Command;
#[test]
fn flow() {
    let dir = std::env::temp_dir().join(format!("cdat-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let run = |args: &[&str]| {
        assert!(Command::new(env!("CARGO_BIN_EXE_cdat"))
            .current_dir(&dir)
            .args(args)
            .status()
            .unwrap()
            .success())
    };
    for (name, pitch) in [("target.wav", 160.), ("source.wav", 125.)] {
        let mut w = hound::WavWriter::create(
            dir.join(name),
            hound::WavSpec {
                channels: 1,
                sample_rate: 48000,
                bits_per_sample: 16,
                sample_format: hound::SampleFormat::Int,
            },
        )
        .unwrap();
        for i in 0..48037 {
            let x = (1..=30)
                .map(|h| {
                    let f = h as f64 * pitch;
                    let gain = [500., 1500., 2500.]
                        .iter()
                        .map(|p| 1. / (1. + ((f - p) / 90.).powi(2)))
                        .sum::<f64>();
                    gain * (std::f64::consts::TAU * f * i as f64 / 48000.).sin()
                })
                .sum::<f64>();
            w.write_sample((x * 3000.) as i16).unwrap();
        }
        w.finalize().unwrap();
    }
    for name in ["a.cdvp", "b.cdvp"] {
        run(&["compile", "target.wav", "--output", name]);
        run(&["validate", name]);
    }
    assert_eq!(
        std::fs::read(dir.join("a.cdvp")).unwrap(),
        std::fs::read(dir.join("b.cdvp")).unwrap()
    );
    std::fs::remove_dir_all(dir).unwrap();
}
