# nj.rs

[![Release](https://github.com/holmrenser/nj.rs/actions/workflows/release.yml/badge.svg)](https://github.com/holmrenser/nj.rs/actions/workflows/release.yml)
[![Tests](https://github.com/holmrenser/nj.rs/actions/workflows/test.yml/badge.svg)](https://github.com/holmrenser/nj.rs/actions/workflows/test.yml)
[![Crates.io Version](https://img.shields.io/crates/v/nj?logo=rust&label=crates.io%3A%20nj)](https://crates.io/crates/nj)
[![PyPI - Version](https://img.shields.io/pypi/v/nj_py?logo=pypi&logoColor=blue&label=pypi%3A%20nj_py)](https://pypi.org/project/nj_py/)
[![NPM Version](https://img.shields.io/npm/v/%40holmrenser%2Fnj?style=flat&logo=npm&label=npm%3A%20%40holmrenser%2Fnj)](https://www.npmjs.com/package/@holmrenser/nj)

Fast neighbor-joining trees from multiple sequence alignments, as a Rust crate and CLI, a Python package and an npm package (WASM).

- **Fast.** SIMD kernels on stable Rust, bit-packed DNA pair counting and a cache-friendly NJ loop: a tree of 1000 DNA sequences of 1000 sites takes about 40 ms on one core.
- **Many models.** Classic closed-form distances, maximum-likelihood distances under GTR, HKY85, F84 and the empirical protein matrices (LG, WAG, JTT, Dayhoff), or your own rate matrix. Distances match PAML `baseml` and PHYLIP `protdist`.
- **Rate variation.** Gamma-distributed rates and invariant sites (`+I+Γ`) for every model.
- **Bootstrap support**, computed in parallel.
- **Robust input handling.** DNA or protein is detected automatically, gaps and `N`/`X` are skipped pair by pair, and saturated pairs are capped with a warning instead of failing.

## Models

| Model | Alphabet | Parameters |
|---|---|---|
| `PDiff` | DNA, protein | |
| `JukesCantor`, `Kimura2P`, `TajimaNei`, `Tamura` | DNA | |
| `Gtr` | DNA | `gtr_rates` (required), `base_frequencies` |
| `Hky`, `F84` | DNA | `kappa` (required), `base_frequencies` |
| `EmpiricalGtr` | DNA | |
| `Poisson`, `KimuraProtein` | protein | |
| `Lg`, `Wag`, `Jtt`, `JttDcmut`, `Dayhoff`, `DayhoffDcmut` | protein | |
| `Custom` | protein | `matrix` (required) |

All models except `PDiff` accept `gamma_shape` and `p_invar`. See [docs/models.md](docs/models.md) for what each model estimates, its parameters and citations.

## CLI

```bash
cargo install nj --features cli

nj alignment.fasta > tree.nwk
nj -m kimura2-p -b 1000 -g 0.5 alignment.fasta > tree.nwk
nj -m hky --kappa 4 alignment.fasta
cat proteins.fasta | nj -m lg -t 8
```

Run `nj --help` for all options. Pass `--distance-matrix` or `--average-distance` to get JSON output that includes them.

## Rust

```toml
[dependencies]
nj = "0.1"
```

```rust
use nj::{NJConfig, NJEvent, SubstitutionModel, parse_fasta};

fn main() -> Result<(), nj::NJError> {
    let msa = parse_fasta(">A\nACGTACGT\n>B\nACCTACGT\n>C\nTCGTACGT\n")?;
    let config = NJConfig {
        msa,
        substitution_model: SubstitutionModel::Kimura2P,
        n_bootstrap_samples: 100,
        gamma_shape: Some(0.5),
        ..Default::default()
    };
    let on_event = Box::new(|event| {
        if let NJEvent::BootstrapProgress { completed, total } = event {
            eprintln!("{completed}/{total}");
        }
    });
    let result = nj::nj(config, Some(on_event))?;
    println!("{}", result.newick);
    Ok(())
}
```

Distances only:

```rust
use nj::{DistConfig, SubstitutionModel, parse_fasta};

fn main() -> Result<(), nj::NJError> {
    let msa = parse_fasta(">A\nACGTACGT\n>B\nACCTACGT\n>C\nTCGTACGT\n")?;
    let config = DistConfig {
        msa,
        substitution_model: SubstitutionModel::JukesCantor,
        ..Default::default()
    };
    let dm = nj::distance_matrix(config.clone())?; // dm.names, dm.matrix (n×n)
    let mean = nj::average_distance(config)?;
    println!("{:?} {mean}", dm.names);
    Ok(())
}
```

Cargo features: `parallel` (Rayon) and `cli` (the binary, implies `parallel`).

## Python

```bash
pip install nj_py
```

```python
from nj_py import nj, distance_matrix

msa = [
    {"identifier": "A", "sequence": "ACGTACGT"},
    {"identifier": "B", "sequence": "ACCTACGT"},
    {"identifier": "C", "sequence": "TCGTACGT"},
]

result = nj(msa, substitution_model="Kimura2P", n_bootstrap_samples=100, gamma_shape=0.5)
print(result["newick"])

dm = distance_matrix(msa, substitution_model="JukesCantor")  # {"names": [...], "matrix": [[...]]}
```

Pass `on_event=callback` to receive progress events, e.g. `{"type": "BootstrapProgress", "completed": 5, "total": 100}`.

## JavaScript

```bash
npm install @holmrenser/nj
```

```js
import { nj, distance_matrix } from '@holmrenser/nj';

const msa = [
    { identifier: 'A', sequence: 'ACGTACGT' },
    { identifier: 'B', sequence: 'ACCTACGT' },
    { identifier: 'C', sequence: 'TCGTACGT' },
];

const { newick } = nj(
    { msa, n_bootstrap_samples: 100, substitution_model: 'Kimura2P' },
    (event) => {
        if (event.type === 'BootstrapProgress') console.log(event.completed, event.total);
    },
);

const { names, matrix } = distance_matrix({ msa, substitution_model: 'JukesCantor' });
```

The options are the same in every binding; TypeScript types are included.

## License

MIT
