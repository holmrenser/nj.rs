# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

### Build

```bash
# Build all targets (library, CLI, Python bindings, WASM)
make all

# Build only the Rust library and CLI
make nj
# Equivalent: cd nj && CARGO_TARGET_DIR=target cargo build --release && cargo build --release --features cli --bin nj

# Build Python bindings (requires maturin and uv)
make python

# Build WASM bindings
make wasm
```

### Tests

```bash
# Run all tests (Rust + WASM + Python)
make test

# Rust unit tests only
cargo test

# Run a single Rust test by name
cargo test test_nj_simple

# Python binding tests (requires maturin develop first)
make -C python test   # uv run pytest

# WASM binding tests (requires wasm build first)
make -C wasm test     # both node and web targets
```

### Versioning

```bash
# Bump the shared version (crate, pyproject.toml, package.json) together
make bump-patch   # or bump-minor / bump-major
```

## Architecture

This is a Cargo workspace with three members:

- **`nj/`** — Core library + CLI binary. The `cli` feature flag gates the `clap` dependency; the default build produces only the library.
- **`python/`** — PyO3 bindings; thin wrapper that calls `nj::nj()` and exposes it to Python as `nj_py`.
- **`wasm/`** — wasm-bindgen bindings; thin wrapper targeting JavaScript/TypeScript as `@holmrenser/nj`.

### Data flow (nj crate)

```
FASTA / SequenceObject list
        │
        ▼
  MSA<A>  (msa.rs)        — encoded, typed by alphabet A (DNA or Protein)
        │
        ▼
  Prepared  (prepared.rs) — DNA bit-planes for fast pair counts
        │  model.distance(&prepared, i, j, rates)
        ▼
  DistMat  (distance_matrix.rs) — packed lower triangle
        │
        ▼
  NJState::run()  (nj.rs) — compacted NJ, incremental row sums
        │
        ▼
  TreeNode  (tree.rs)     — .to_newick()
```

### Public API

`nj(NJConfig, Option<Box<dyn Fn(NJEvent)>>) -> Result<NJResult, NJError>`, `distance_matrix(DistConfig)` and `average_distance(DistConfig)` in `lib.rs` are the entry points for all three targets. The configs implement `Default`. All modules are private: the public API is exactly what `lib.rs` re-exports, and the public enums are `#[non_exhaustive]`. Items used only by unit tests are `#[cfg(test)]`. `lib.rs` holds only the entry points, re-exports and tests:

| Module | Purpose |
|---|---|
| `validate.rs` | Input and parameter validation, `detect_alphabet`, `ModelOptions` |
| `runner.rs` | `run_nj` / `run_distance_matrix` / `run_average_distance` and `dispatch_run!`, the one place that maps (alphabet, model, options) to a model value |
| `bootstrap.rs` | Replicates (sequential and Rayon), split counting keyed by `split_key` (the side without taxon 0, so rooting-independent), support annotation |

### Substitution models

- `models.rs`: `DistanceModel<A>` (a model as a value) is what the distance, NJ and bootstrap code use. Closed-form models are stateless `ModelCalculation<A>` types wrapped in `Static<M>`. `RateHet` applies gamma and invariant sites to each `−c·ln(arg)` term via `corrected_term`.
- `reversible.rs`: `ReversibleModel` (rate matrix, Jacobi eigensystem, cached coefficients; `from_paml`). `ml.rs`: `ml_distance`, a safeguarded Newton solver on the likelihood slope; saturated pairs return `INFINITY`, which `nj()` caps with `max_distance`.
- `empirical.rs`: `CustomProtein` and the built-in matrices via `protein_matrix!` (data in `nj/data/matrices/`).
- `gtr.rs`: `Gtr` (and the `hky`/`f84` presets) and the closed-form `EmpiricalGtr`.
- Adding a model: the type, a `SubstitutionModel` variant, its `dispatch_run!` arm, the Python `Literal` in `python/nj_py/__init__.py`, `docs/models.md` and the README table.
- Design: `docs/design/substitution-models.md`; user docs: `docs/models.md`.

### Performance invariants

- A symbol byte `>= N_STATES` (4 DNA, 20 protein) is missing; gaps and `N`/`X` are dropped per pair.
- DNA models are functions of the 4×4 `DnaCounts` table, from bit-plane popcounts (`distance_prepared`); `distance` on symbol slices is the reference path.
- `kernels.rs`: every SIMD kernel sits next to its scalar reference, is `#[simd]`-annotated and is tested at every level (`kernels::testing::levels()`); results must be bit-identical.
- `nj.rs`: `Q = (m−2)·d − (S_i + S_j)`, ties go to the smallest original `(i, j)`, row sums update in ascending original index; trees must be bit-identical to `nj_reference.rs`.

### CLI (`main.rs`)

Enabled with `--features cli`: parses FASTA, builds an `NJConfig`, prints Newick (or JSON with `--distance-matrix` / `--average-distance`).
