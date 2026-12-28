use cdat_profile::{Profile, Vertex};
type Point = [f32; 3];
fn invariant(f: Point) -> Point {
    let l = f.map(f32::ln);
    let m = l.iter().sum::<f32>() / 3.;
    l.map(|x| x - m)
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: Point, b: Point) -> f32 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn mix<const N: usize>(a: [f32; N], b: [f32; N], t: f32) -> [f32; N] {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}
#[derive(Default)]
pub struct Solver {
    previous: Option<Point>,
    motion: Point,
}
impl Solver {
    /// Predict target vertex without mutating temporal state.
    pub fn peek(&self, p: &Profile, source: Point) -> Vertex {
        let x = invariant(source);
        let prev = self.previous.unwrap_or(x);
        let forecast = sub(prev, self.motion.map(|v| -v));
        let mut best = f32::INFINITY;
        let mut result = p.vertices[0];
        for (i, a) in p.vertices.iter().enumerate() {
            let b = p.vertices.get(i + 1).unwrap_or(a);
            let z = invariant(a.formants);
            let d = sub(invariant(b.formants), z);
            let distance = dot(d, d);
            let t = if distance > 0.12 {
                0.
            } else {
                ((dot(sub(x, z), d)
                    + 0.15 * dot(sub(prev, z), d)
                    + 0.05 * dot(sub(forecast, z), d))
                    / (1.2 * distance + 1e-9))
                    .clamp(0., 1.)
            };
            let q = mix(z, invariant(b.formants), t);
            let sq = |v| dot(sub(q, v), sub(q, v));
            let loss = sq(x) + 0.15 * sq(prev) + 0.05 * sq(forecast);
            if loss < best {
                best = loss;
                result = Vertex {
                    formants: mix(a.formants, b.formants, t),
                    harmonics: mix(a.harmonics, b.harmonics, t),
                    confidence: (a.confidence + t * (b.confidence - a.confidence))
                        * (1. - sq(x) / 0.25).clamp(0., 1.),
                };
            }
        }
        result
    }

    /// Search the canonical F1 chain. The objective on each edge is quadratic.
    pub fn solve(&mut self, p: &Profile, source: Point) -> Vertex {
        let x = invariant(source);
        let prev = self.previous.unwrap_or(x);
        let forecast = sub(prev, self.motion.map(|v| -v));
        let mut best = f32::INFINITY;
        let mut result = p.vertices[0];
        for (i, a) in p.vertices.iter().enumerate() {
            let b = p.vertices.get(i + 1).unwrap_or(a);
            let z = invariant(a.formants);
            let d = sub(invariant(b.formants), z);
            let distance = dot(d, d);
            let t = if distance > 0.12 {
                0.
            } else {
                ((dot(sub(x, z), d)
                    + 0.15 * dot(sub(prev, z), d)
                    + 0.05 * dot(sub(forecast, z), d))
                    / (1.2 * distance + 1e-9))
                    .clamp(0., 1.)
            };
            let q = mix(z, invariant(b.formants), t);
            let sq = |v| dot(sub(q, v), sub(q, v));
            let loss = sq(x) + 0.15 * sq(prev) + 0.05 * sq(forecast);
            if loss < best {
                best = loss;
                result = Vertex {
                    formants: mix(a.formants, b.formants, t),
                    harmonics: mix(a.harmonics, b.harmonics, t),
                    confidence: (a.confidence + t * (b.confidence - a.confidence))
                        * (1. - sq(x) / 0.25).clamp(0., 1.),
                };
            }
        }
        if result.confidence > 0. {
            let q = invariant(result.formants);
            self.motion = sub(q, prev);
            self.previous = Some(q);
        }
        result
    }
}
#[test]
fn uniform_scale() {
    let d = sub(
        invariant([400., 1300., 2700.]),
        invariant([480., 1560., 3240.]),
    );
    assert!(dot(d, d) < 1e-10);
}
#[test]
fn segment_and_missing_coverage() {
    let vertex = |f| Vertex {
        formants: [f, 1500., 2500.],
        confidence: 1.,
        harmonics: [0.125; 8],
    };
    let p = Profile {
        upper_formants: None,
        spectrum: None,
        high_fraction: None,
        id: [1; 16],
        recordings: 1,
        frames: 2,
        pitch: [100., 130., 180.],
        rms: 0.1,
        noise: vec![],
        vertices: vec![vertex(400.), vertex(500.)],
    };
    let mut s = Solver::default();
    let v = s.solve(&p, [447.2136, 1500., 2500.]);
    assert!((v.formants[0] - 450.).abs() < 0.1);
    assert!(v.confidence > 0.99);
    assert_eq!(s.solve(&p, [1000., 1100., 1300.]).confidence, 0.);
}
