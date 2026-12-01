# Substitution models

Every model turns a pair of aligned sequences into a distance in substitutions per site. Columns with a gap or an unknown character (`N`, `X`) in either sequence are skipped for that pair. Background on how the distances are estimated: [theory/distance-estimation.md](theory/distance-estimation.md).

## Closed-form models

| Model | Alphabet | Distance |
|---|---|---|
| `PDiff` | DNA, protein | proportion of differing sites `p` |
| `JukesCantor` | DNA | Jukes & Cantor (1969) |
| `Kimura2P` | DNA | Kimura (1980); transition/transversion ratio estimated per pair |
| `TajimaNei` | DNA | Tajima & Nei (1984); base composition estimated per pair |
| `Tamura` | DNA | Tamura (1992); GC content estimated per pair |
| `Poisson` | protein | `−ln(1 − p)` |
| `KimuraProtein` | protein | Kimura (1983), `−ln(1 − p − 0.2p²)` |

## Maximum-likelihood distances

These models fix a reversible rate matrix and find, for each pair, the distance `t` that maximises the likelihood of its aligned pairs.

- **`Gtr`** (DNA): general time-reversible model with explicit exchangeabilities `gtr_rates` in the order `AC, AG, AT, CG, CT, GT`. Only their ratios matter. There is no default, because any default would be arbitrary: fit the rates on a tree with IQ-TREE, RAxML or PAML and pass them in. `[1, κ, 1, 1, κ, 1]` is HKY85, and equal rates give F81.
- **`Hky`** (DNA): HKY85 with explicit `kappa`, the transition/transversion rate ratio. `kappa = 1` is F81.
- **`F84`** (DNA): Felsenstein's F84 with PAML's `kappa`. `kappa = 0` is F81.
- **`Lg`, `Wag`, `Jtt`, `JttDcmut`, `Dayhoff`, `DayhoffDcmut`** (protein): the named empirical matrices. Kosiol & Goldman recommend `JttDcmut` and `DayhoffDcmut` over the originals.
- **`Custom`** (protein): your own reversible matrix, passed as text in PAML layout in `matrix` (CLI: `--matrix FILE`). The layout is the lower triangle of the exchangeabilities by rows, then the 20 frequencies, in the order `ARNDCQEGHILKMFPSTWYV`. PAML `.dat` files work as they are.

`base_frequencies` (`A, C, G, T`) defaults to the frequencies pooled over the whole alignment for `Gtr`, `Hky` and `F84`. Each model option is required by its model and rejected by every other model.

Validation: `Hky`, `F84` and `Gtr` reproduce PAML `baseml` with fixed parameters to its printed precision. `JttDcmut` and `DayhoffDcmut` reproduce PHYLIP 3.697 `protdist` (JTT and PAM), with and without gamma rates.

Cost: DNA ML distances take about 0.1 s for 1000 sequences of 1000 sites. Protein ML distances take 3.5–6 µs per pair, so 1000 sequences take 2–3 s.

## Empirical GTR

**`EmpiricalGtr`** (DNA) takes no parameters. It is the closed-form distance of a GTR model whose rates and frequencies are all estimated from the pair itself (Lanave et al. 1984; Tavaré 1986; Rodríguez et al. 1990), and it agrees with PAML's REV model where that estimate exists. The estimate is noisy for short sequences, and beyond about one substitution per site a growing share of pairs has no estimate: about 26% at 100 sites, 2% at 300 sites and none at 1000 sites. Those pairs count as saturated. Use this model for long, low-divergence alignments, and `Gtr` with fitted rates otherwise.

## Rate variation

`gamma_shape` (`α > 0`) adds gamma-distributed rates across sites, and `p_invar` (in `[0, 1)`) adds a proportion of invariant sites. They combine as `+I+Γ`. `PDiff` ignores both.

## Saturated pairs

When two sequences are too diverged for a model, their distance is infinite. `nj` replaces it with `max_distance` (default 10 substitutions per site), emits a warning event and continues; the same applies in bootstrap replicates. A capped value means "at least this far". `distance_matrix` and `average_distance` return the raw estimates, including infinity.

## Citations

Please cite the matrix you use:

- **LG**: Le SQ, Gascuel O (2008) An improved general amino acid replacement matrix. *Mol Biol Evol* 25:1307–1320. [doi:10.1093/molbev/msn067](https://doi.org/10.1093/molbev/msn067)
- **WAG**: Whelan S, Goldman N (2001) A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach. *Mol Biol Evol* 18:691–699. [doi:10.1093/oxfordjournals.molbev.a003851](https://doi.org/10.1093/oxfordjournals.molbev.a003851)
- **JTT**: Jones DT, Taylor WR, Thornton JM (1992) The rapid generation of mutation data matrices from protein sequences. *Comput Appl Biosci* 8:275–282. [doi:10.1093/bioinformatics/8.3.275](https://doi.org/10.1093/bioinformatics/8.3.275)
- **Dayhoff**: Dayhoff MO, Schwartz RM, Orcutt BC (1978) A model of evolutionary change in proteins. In: *Atlas of Protein Sequence and Structure*, Vol. 5, pp. 345–352. National Biomedical Research Foundation, Washington DC
- **JTT-DCMut, DCMut-Dayhoff**: Kosiol C, Goldman N (2005) Different versions of the Dayhoff rate matrix. *Mol Biol Evol* 22:193–199. [doi:10.1093/molbev/msi005](https://doi.org/10.1093/molbev/msi005)

The matrix files, their sources and checksums are in [`nj/data/matrices/`](../nj/data/matrices/README.md).
