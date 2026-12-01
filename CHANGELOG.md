# Changelog

All notable changes to this project are documented here. The format is loosely
based on [Keep a Changelog](https://keepachangelog.com/), and the project follows
[Semantic Versioning](https://semver.org/). The three published artifacts —
the `nj` crate (crates.io), `nj_py` (PyPI), and `@holmrenser/nj` (npm) — share a
single version, bumped together via `make bump-{patch,minor,major}`.

## [Unreleased]

## [0.1.0] - 2026-12-01

### Added
- **Maximum-likelihood DNA distances:** `Gtr` (explicit `gtr_rates`), `Hky` and `F84` (explicit
  `kappa`), with base frequencies pooled from the alignment unless `base_frequencies` is given.
  They agree with PAML `baseml` to its printed precision.
- **`EmpiricalGtr`:** the closed-form GTR distance with all parameters estimated per pair; for
  long, low-divergence alignments.
- **Maximum-likelihood protein distances:** `Lg`, `Wag`, `Jtt`, `JttDcmut`, `Dayhoff`,
  `DayhoffDcmut`, and `Custom` for your own PAML-layout matrix (`matrix`, CLI `--matrix FILE`).
  `JttDcmut` and `DayhoffDcmut` agree with PHYLIP `protdist`. New error `NJError::InvalidModelOptions` for a missing,
  stray or invalid model option.
- `max_distance` (default 10; CLI `--max-distance`): the distance given to saturated pairs.
- `NJConfig`, `DistConfig` and `SubstitutionModel` implement `Default`, so Rust callers can
  write `..Default::default()`. `SubstitutionModel` and `Alphabet` are re-exported at the
  crate root.
- [`docs/models.md`](docs/models.md) describes every model.
- The Python package ships a `py.typed` marker, so type checkers use its annotations.

### Fixed
- Saturated pairs no longer produce `NaN`/`inf` branch lengths: they are capped at
  `max_distance` with a warning event, also in bootstrap replicates.
- The warning for all-gap sequences now also covers sequences of only `N`, `X` or ambiguity
  codes, whose distances are likewise all 0.
- TypeScript types: every config field except `msa` is optional (as at run time; JS callers can
  now also omit `n_bootstrap_samples` and `substitution_model`), and the optional `NJResult`
  fields are typed as absent rather than `null`.

### Changed
- **Smaller public API.** Everything is exported from the crate root (`nj`, `distance_matrix`,
  `average_distance`, `parse_fasta`, the config, result, event and error types,
  `SubstitutionModel`, `Alphabet`); the internal modules (`models`, `msa`, `tree`, …) are
  private. `SubstitutionModel`, `NJError`, `NJEvent`, `LogLevel` and `Alphabet` are
  `#[non_exhaustive]`, so new models and variants are not breaking changes.
- **`N` and `X` are missing data** in every model, like gaps. Before, `N` against a base counted
  as a mismatch, so alignments with `N` or `X` now give smaller distances.
- `nj()` returns the capped distance matrix and mean when asked for them (the values the tree
  was built from). `distance_matrix()` and `average_distance()` still return raw estimates.
- **Faster:** neighbor-joining about 60× (n = 1000: 1.3 s → 20 ms), DNA distances 10–40×
  (bit-plane pair counts), protein distances about 6×. The `Q` criterion is now
  `(m−2)·d − (S_i + S_j)`, which can change which of two pairs tied to within rounding joins first.
- SIMD kernels run on stable Rust (`fearless_simd`, instruction set chosen at run time). The
  `simd` feature is removed. Minimum supported Rust version: 1.89.

## [0.0.26] - 2026-11-20

### Fixed
- Bootstrap support values are now independent of tree rooting. Splits were
  previously keyed by the clade below each node, so the same split could be
  tallied under different keys when replicate trees were rooted differently, and
  the root's two children double-counted its split. Splits are now keyed by the
  side excluding the first taxon and counted once per replicate. Trivial splits
  (one side with a single taxon) no longer receive a support label.

### Changed
- Internal: `lib.rs` split into `bootstrap`, `validate` and `runner` modules, with
  no public API change. README and Python type hints/docstrings updated to cover
  all seven substitution models and rate-variation options.
- Releases now rotate the `[Unreleased]` changelog section automatically and use
  it as the GitHub release notes.

## [0.0.25] - 2026-06-04

### Added
- Among-site rate-variation corrections for the distance models: a gamma
  rate-heterogeneity shape parameter (`gamma_shape`, Jin & Nei 1990) and a
  proportion of invariant sites (`p_invar`). For distance methods both are exact
  closed-form corrections to each model's `−ln(...)` step, so no discrete rate
  categories are needed; they apply to every correctable model (`JukesCantor`,
  `Kimura2P`, `TajimaNei`, `Tamura`, `Poisson`, `KimuraProtein`) and compose as
  `+I+Γ`. The gamma correction converges back to the uncorrected model as the
  shape parameter grows; `PDiff` (raw p-distance) is unaffected. Exposed across
  the CLI (`-g/--gamma-shape`, `-i/--p-invar`), Python, and WASM bindings, with
  `NJError::InvalidGammaShape` / `NJError::InvalidPInvar` for out-of-range values.

## [0.0.24] - 2026-06-04

### Added
- Three substitution models: `TajimaNei` (Tajima-Nei 1984, DNA — corrects
  Jukes-Cantor for unequal base frequencies), `Tamura` (Tamura 1992, DNA —
  Kimura two-parameter with a GC-content correction), and `KimuraProtein`
  (Kimura 1983, protein — empirical correction to the Poisson distance). All are
  closed-form and reduce to the model they extend under the appropriate
  conditions (Tajima-Nei → Jukes-Cantor at equal frequencies, Tamura →
  Kimura-2P at GC = 0.5). Exposed across the CLI, Python, and WASM bindings.

## [0.0.23] - 2026-06-04

### Fixed
- Protein sequences are now encoded case-insensitively; lowercase residues were
  previously mapped to `X`, silently corrupting protein alignments.
- Newick output now single-quotes identifiers containing whitespace or reserved
  characters (`()[]{}',:;`), producing valid Newick for names with spaces, etc.
- Bootstrap replicate failures now propagate as errors instead of panicking a
  worker thread.

### Added
- New `simd` Cargo feature providing an explicit `core::simd` distance kernel
  (~5-7x faster distance computation). It requires a nightly toolchain
  (unstable `portable_simd`); published wheels enable it, while crate/source
  builds fall back to the autovectorized scalar path on stable.
- Duplicate sequence identifiers are rejected with `NJError::DuplicateIdentifier`
  (they previously corrupted bootstrap clade counting).
- A `Warning` log event is emitted for all-gap sequences (whose distances are 0).
- Language bindings surface error kind: Python raises `ValueError` for usage
  errors and `RuntimeError` for internal failures; WASM throws an `Error` whose
  `name` is the stable error code. Failing user callbacks are logged rather than
  silently dropped.
- Criterion benchmarks (`make bench`) and proptest property + golden-tree tests.
- `scripts/check-versions.sh` and a CI job that verify the three package
  versions stay in sync.
- `SequenceObject::is_empty()` companion to `len()`.

### Changed
- The `cli` feature now implies `parallel`, so the installed `nj` binary runs
  bootstrap and distance computation multi-threaded by default; the bare library
  stays Rayon-free unless `parallel` is requested. Cap workers with `-t/--num-threads`.
- Python wheels are built once per platform as a stable-ABI (`abi3-py310`) wheel
  covering CPython 3.10+, replacing the per-minor-version build matrix.

## [0.0.22] and earlier

See the Git tag history (`git tag`) and the GitHub releases page for prior
versions.
