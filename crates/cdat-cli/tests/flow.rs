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
    run(&["test-identity", "--input", "source.wav"]);
    for out in ["one.wav", "two.wav"] {
        run(&[
            "convert",
            "source.wav",
            "--profile",
            "a.cdvp",
            "--output",
            out,
        ]);
    }
    assert_eq!(
        std::fs::read(dir.join("one.wav")).unwrap(),
        std::fs::read(dir.join("two.wav")).unwrap()
    );
    let y: Vec<_> = hound::WavReader::open(dir.join("one.wav"))
        .unwrap()
        .samples::<f32>()
        .map(Result::unwrap)
        .collect();
    assert_eq!(y.len(), 48037);
    assert!(y.iter().all(|s| s.abs() <= 0.98));
    let power = |f: f32| {
        let (mut re, mut im) = (0., 0.);
        for (i, x) in y[24000..47000].iter().enumerate() {
            let (s, c) = (std::f32::consts::TAU * f * i as f32 / 48000.).sin_cos();
            re += x * c;
            im += x * s;
        }
        re.hypot(im)
    };
    assert!(
        power(480.) > power(375.) * 2.,
        "target third harmonic must dominate source third"
    );
    run(&["benchmark", "--input", "source.wav", "--profile", "a.cdvp"]);
    std::fs::remove_dir_all(dir).unwrap();
}
