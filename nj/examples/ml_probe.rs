//! Cost of the protein ML distance (single thread, synthetic data, random 20-state model).
//!
//! ```text
//! cargo run --release -p nj --example ml_probe -- N L [reps]
//! ```
//!
//! Sequence `i` diverges from a base sequence by 2% up to `max`, so pair distances span the useful
//! range. Prints the time per distance matrix and per pair, next to the `Poisson` closed form.

use nj::{DistConfig, SequenceObject, SubstitutionModel, distance_matrix};
use std::time::Instant;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn f(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A random reversible 20-state model as PAML-layout text (`Custom` model).
fn random_matrix() -> String {
    let mut r = Rng(0xFEED_FACE_1234_5678);
    let mut text = String::new();
    for a in 1..20 {
        let row: Vec<String> = (0..a)
            .map(|_| format!("{:.6}", 0.05 + 2.0 * r.f() * r.f()))
            .collect();
        text += &row.join(" ");
        text.push('\n');
    }
    let pi: Vec<String> = (0..20).map(|_| format!("{:.6}", 0.3 + r.f())).collect();
    text + &pi.join(" ")
}

fn alignment(n: usize, l: usize, max_div: f64) -> Vec<SequenceObject> {
    let mut r = Rng(0x9E37_79B9_7F4A_7C15);
    let letters = b"ARNDCQEGHILKMFPSTWYV";
    let base: Vec<u8> = (0..l).map(|_| letters[(r.next() % 20) as usize]).collect();
    (0..n)
        .map(|i| {
            let div = 0.02 + (max_div - 0.02) * i as f64 / (n.max(2) - 1) as f64;
            let s: Vec<u8> = base
                .iter()
                .map(|&c| {
                    if r.f() < div {
                        letters[(r.next() % 20) as usize]
                    } else {
                        c
                    }
                })
                .collect();
            SequenceObject {
                identifier: format!("s{i}"),
                sequence: String::from_utf8(s).unwrap(),
            }
        })
        .collect()
}

/// Best of `reps` timings of `run`.
fn best<O>(reps: usize, mut run: impl FnMut() -> O) -> (f64, O) {
    let mut out = None;
    let t = (0..reps)
        .map(|_| {
            let t = Instant::now();
            out = Some(run());
            t.elapsed().as_secs_f64()
        })
        .fold(f64::MAX, f64::min);
    (t, out.unwrap())
}

fn main() {
    let a: Vec<usize> = std::env::args()
        .skip(1)
        .filter_map(|x| x.parse().ok())
        .collect();
    if a.len() < 2 {
        eprintln!("usage: ml_probe N L [reps]");
        std::process::exit(2);
    }
    let (n, l, reps) = (a[0], a[1], a.get(2).copied().unwrap_or(3));
    let pairs = (n * (n - 1) / 2) as f64;
    let matrix = random_matrix();
    for max_div in [0.3, 0.7] {
        let msa = alignment(n, l, max_div);
        let config = |model, matrix| DistConfig {
            msa: msa.clone(),
            substitution_model: model,
            matrix,
            num_threads: Some(1),
            ..Default::default()
        };
        let (t_ml, d) = best(reps, || {
            distance_matrix(config(SubstitutionModel::Custom, Some(matrix.clone()))).unwrap()
        });
        let (t_poisson, _) = best(reps, || {
            distance_matrix(config(SubstitutionModel::Poisson, None)).unwrap()
        });
        let inf = d.matrix.iter().flatten().filter(|x| !x.is_finite()).count() / 2;
        println!(
            "protein n={n} L={l} divergence<= {max_div:.1}: ML {:8.1} ms ({:5.2} us/pair) | Poisson {:6.1} ms | saturated pairs {inf}",
            t_ml * 1e3,
            t_ml / pairs * 1e6,
            t_poisson * 1e3
        );
    }
}
