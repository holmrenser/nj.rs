//! Substitution models: pairwise evolutionary distances from aligned sequences.
//!
//! Columns with a gap or an unknown character (`N`, `X`) in either sequence are dropped
//! per pair. A saturated pair has distance [`f64::INFINITY`]; a pair with no comparable
//! columns has distance `0`.

use std::marker::PhantomData;

use serde::{Deserialize, Serialize};

use crate::alphabet::{AlphabetEncoding, DNA, DnaSymbol, Protein, ProteinSymbol};
use crate::counts::DnaCounts;
use crate::prepared::Prepared;

/// Among-site rate variation (`+I+Γ`), applied to each model's `−c·ln(arg)` terms.
///
/// * Gamma (shape `α`): `−c·ln(arg)` becomes `c·α·(arg^(−1/α) − 1)` (Jin & Nei 1990).
/// * Invariant sites: observed proportions are divided by `(1 − p_invar)` and the
///   distance is multiplied by `(1 − p_invar)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RateHet {
    /// Gamma distribution shape parameter `α` (> 0), or `None` for uniform rates.
    pub gamma_shape: Option<f64>,
    /// Proportion of invariant sites in `[0, 1)`; `0.0` disables the correction.
    pub p_invar: f64,
}

impl RateHet {
    /// Uniform rates, no invariant sites: the classic formulas.
    pub const NONE: RateHet = RateHet {
        gamma_shape: None,
        p_invar: 0.0,
    };
}

impl Default for RateHet {
    fn default() -> Self {
        RateHet::NONE
    }
}

/// `−coef·ln(arg)`, gamma-corrected if a shape is given. Requires `arg > 0`.
#[inline]
fn corrected_term(coef: f64, arg: f64, gamma_shape: Option<f64>) -> f64 {
    match gamma_shape {
        Some(alpha) => coef * alpha * (arg.powf(-1.0 / alpha) - 1.0),
        None => -coef * arg.ln(),
    }
}

/// A closed-form model without state.
pub trait ModelCalculation<A: AlphabetEncoding> {
    /// Computes the pairwise distance between two aligned sequences.
    fn distance(s1: &[A::Symbol], s2: &[A::Symbol], rates: RateHet) -> f64;

    /// Distance between sequences `i` and `j` of a prepared alignment. DNA models
    /// override it to read the pair counts from the bit-planes.
    fn distance_prepared(data: &Prepared<'_, A>, i: usize, j: usize, rates: RateHet) -> f64 {
        Self::distance(data.sequence(i), data.sequence(j), rates)
    }
}

/// A distance model as a value, so that models with run-time parameters (a rate matrix and
/// its eigensystem) fit. Stateless models are adapted with [`Static`].
pub trait DistanceModel<A: AlphabetEncoding>: Send + Sync {
    /// Distance between sequences `i` and `j` of `data`: finite and non-negative, `0.0`
    /// when nothing is comparable, `f64::INFINITY` when the pair is saturated.
    fn distance(&self, data: &Prepared<'_, A>, i: usize, j: usize, rates: RateHet) -> f64;
}

/// Adapter that makes a stateless [`ModelCalculation`] type usable as a [`DistanceModel`].
pub struct Static<M>(PhantomData<fn() -> M>);

impl<M> Static<M> {
    /// The adapter for model type `M`.
    pub const fn new() -> Self {
        Static(PhantomData)
    }
}

impl<M> Default for Static<M> {
    fn default() -> Self {
        Self::new()
    }
}

impl<A: AlphabetEncoding, M: ModelCalculation<A>> DistanceModel<A> for Static<M> {
    #[inline(always)]
    fn distance(&self, data: &Prepared<'_, A>, i: usize, j: usize, rates: RateHet) -> f64 {
        M::distance_prepared(data, i, j, rates)
    }
}

/// Distance between two aligned sequences under model `M`.
#[inline(always)]
#[cfg(test)]
pub fn pairwise_distance_with<M, A>(s1: &[A::Symbol], s2: &[A::Symbol], rates: RateHet) -> f64
where
    M: ModelCalculation<A>,
    A: AlphabetEncoding,
{
    M::distance(s1, s2, rates)
}

/// [`pairwise_distance_with`] without rate variation.
#[inline(always)]
#[cfg(test)]
pub fn pairwise_distance<M, A>(s1: &[A::Symbol], s2: &[A::Symbol]) -> f64
where
    M: ModelCalculation<A>,
    A: AlphabetEncoding,
{
    pairwise_distance_with::<M, A>(s1, s2, RateHet::NONE)
}

/// `(n_diff, n_comparable)` over the columns where both symbols are real states.
#[inline]
fn diff_and_comparable<A: AlphabetEncoding>(s1: &[A::Symbol], s2: &[A::Symbol]) -> (usize, usize) {
    crate::kernels::count_diff_comparable(A::as_bytes(s1), A::as_bytes(s2), A::N_STATES as u8)
}

/// p-distance, the proportion of differing sites: `d = p`. DNA and protein; ignores rate
/// variation.
pub struct PDiff;

impl PDiff {
    fn from_diff(n_diff: usize, n_comparable: usize) -> f64 {
        if n_comparable == 0 {
            return 0.0;
        }
        n_diff as f64 / n_comparable as f64
    }
}

impl ModelCalculation<DNA> for PDiff {
    fn distance(s1: &[DnaSymbol], s2: &[DnaSymbol], _rates: RateHet) -> f64 {
        let (n_diff, n_comparable) = diff_and_comparable::<DNA>(s1, s2);
        Self::from_diff(n_diff, n_comparable)
    }

    fn distance_prepared(data: &Prepared<'_, DNA>, i: usize, j: usize, _rates: RateHet) -> f64 {
        let c = data.dna_counts(i, j);
        Self::from_diff(c.n_diff(), c.n_comparable())
    }
}

impl ModelCalculation<Protein> for PDiff {
    fn distance(s1: &[ProteinSymbol], s2: &[ProteinSymbol], _rates: RateHet) -> f64 {
        let (n_diff, n_comparable) = diff_and_comparable::<Protein>(s1, s2);
        Self::from_diff(n_diff, n_comparable)
    }
}

/// Jukes–Cantor (1969), DNA: `d = −¾·ln(1 − 4p/3)`.
pub struct JukesCantor;

impl JukesCantor {
    fn from_diff(n_diff: usize, n_comparable: usize, rates: RateHet) -> f64 {
        if n_comparable == 0 {
            return 0.0;
        }
        let scale = 1.0 - rates.p_invar;
        let p = (n_diff as f64 / n_comparable as f64) / scale;
        let arg = 1.0 - (4.0 / 3.0) * p;
        if arg <= 0.0 {
            f64::INFINITY
        } else {
            scale * corrected_term(0.75, arg, rates.gamma_shape)
        }
    }
}

impl ModelCalculation<DNA> for JukesCantor {
    fn distance(s1: &[DnaSymbol], s2: &[DnaSymbol], rates: RateHet) -> f64 {
        let (n_diff, n_comparable) = diff_and_comparable::<DNA>(s1, s2);
        Self::from_diff(n_diff, n_comparable, rates)
    }

    fn distance_prepared(data: &Prepared<'_, DNA>, i: usize, j: usize, rates: RateHet) -> f64 {
        let c = data.dna_counts(i, j);
        Self::from_diff(c.n_diff(), c.n_comparable(), rates)
    }
}

/// Kimura two-parameter (1980), DNA: `d = −½·ln(1 − 2P − Q) − ¼·ln(1 − 2Q)`, with `P` and
/// `Q` the proportions of transitions and transversions.
pub struct Kimura2P;

impl Kimura2P {
    /// Distance from a pair-count table.
    pub fn from_counts(c: &DnaCounts, rates: RateHet) -> f64 {
        let n_comparable = c.n_comparable();
        if n_comparable == 0 {
            return 0.0;
        }
        let scale = 1.0 - rates.p_invar;
        let p = (c.transitions() as f64 / n_comparable as f64) / scale;
        let q = (c.transversions() as f64 / n_comparable as f64) / scale;
        let denom1 = 1.0 - 2.0 * p - q;
        let denom2 = 1.0 - 2.0 * q;
        if denom1 <= 0.0 || denom2 <= 0.0 {
            f64::INFINITY
        } else {
            scale
                * (corrected_term(0.5, denom1, rates.gamma_shape)
                    + corrected_term(0.25, denom2, rates.gamma_shape))
        }
    }
}

impl ModelCalculation<DNA> for Kimura2P {
    fn distance(s1: &[DnaSymbol], s2: &[DnaSymbol], rates: RateHet) -> f64 {
        Self::from_counts(&DnaCounts::from_symbols(s1, s2), rates)
    }

    fn distance_prepared(data: &Prepared<'_, DNA>, i: usize, j: usize, rates: RateHet) -> f64 {
        Self::from_counts(&data.dna_counts(i, j), rates)
    }
}

/// Poisson, protein: `d = −ln(1 − p)`.
pub struct Poisson;

impl ModelCalculation<Protein> for Poisson {
    fn distance(s1: &[ProteinSymbol], s2: &[ProteinSymbol], rates: RateHet) -> f64 {
        let (n_diff, n_comparable) = diff_and_comparable::<Protein>(s1, s2);
        if n_comparable == 0 {
            return 0.0;
        }
        let scale = 1.0 - rates.p_invar;
        let p = (n_diff as f64 / n_comparable as f64) / scale;
        let arg = 1.0 - p;
        if arg <= 0.0 {
            f64::INFINITY
        } else {
            scale * corrected_term(1.0, arg, rates.gamma_shape)
        }
    }
}

/// Kimura (1983), protein: `d = −ln(1 − p − 0.2·p²)`, an empirical fit to PAM distances.
pub struct KimuraProtein;

impl ModelCalculation<Protein> for KimuraProtein {
    fn distance(s1: &[ProteinSymbol], s2: &[ProteinSymbol], rates: RateHet) -> f64 {
        let (n_diff, n_comparable) = diff_and_comparable::<Protein>(s1, s2);
        if n_comparable == 0 {
            return 0.0;
        }
        let scale = 1.0 - rates.p_invar;
        let p = (n_diff as f64 / n_comparable as f64) / scale;
        let arg = 1.0 - p - 0.2 * p * p;
        if arg <= 0.0 {
            f64::INFINITY
        } else {
            scale * corrected_term(1.0, arg, rates.gamma_shape)
        }
    }
}

/// Tajima–Nei (1984), DNA: `d = −b·ln(1 − p/b)`, `b = ½(1 − Σgᵢ² + p²/h)`,
/// `h = Σ_{i<j} xᵢⱼ²/(2gᵢgⱼ)`, with base frequencies `gᵢ` and pair frequencies `xᵢⱼ` from
/// the two sequences.
pub struct TajimaNei;

impl TajimaNei {
    /// Distance from a pair-count table.
    pub fn from_counts(c: &DnaCounts, rates: RateHet) -> f64 {
        const K: usize = 4;
        let n_comparable = c.n_comparable();
        let n_diff = c.n_diff();
        if n_comparable == 0 {
            return 0.0;
        }
        let n = n_comparable as f64;
        let p = n_diff as f64 / n;
        if p == 0.0 {
            return 0.0;
        }
        let base_count = c.base_counts();
        let mut g = [0.0f64; K];
        let mut sum_g2 = 0.0;
        for k in 0..K {
            g[k] = base_count[k] as f64 / (2.0 * n);
            sum_g2 += g[k] * g[k];
        }
        // A pair touching a base that does not occur has x_ij = 0: skip it (0/0).
        let mut h = 0.0;
        for i in 0..K {
            for j in (i + 1)..K {
                let x_ij = c.unordered(i, j) as f64 / n;
                if x_ij > 0.0 && g[i] > 0.0 && g[j] > 0.0 {
                    h += (x_ij * x_ij) / (2.0 * g[i] * g[j]);
                }
            }
        }
        if h <= 0.0 {
            return f64::INFINITY;
        }
        // `p²/h`, hence `b`, is unchanged by the invariant-sites scaling.
        let b = 0.5 * (1.0 - sum_g2 + (p * p) / h);
        let scale = 1.0 - rates.p_invar;
        let arg = 1.0 - (p / scale) / b;
        if b <= 0.0 || arg <= 0.0 {
            f64::INFINITY
        } else {
            scale * corrected_term(b, arg, rates.gamma_shape)
        }
    }
}

impl ModelCalculation<DNA> for TajimaNei {
    fn distance(s1: &[DnaSymbol], s2: &[DnaSymbol], rates: RateHet) -> f64 {
        Self::from_counts(&DnaCounts::from_symbols(s1, s2), rates)
    }

    fn distance_prepared(data: &Prepared<'_, DNA>, i: usize, j: usize, rates: RateHet) -> f64 {
        Self::from_counts(&data.dna_counts(i, j), rates)
    }
}

/// Tamura (1992), DNA: `d = −h·ln(1 − P/h − Q) − ½(1 − h)·ln(1 − 2Q)`, `h = 2θ(1 − θ)`,
/// with `θ` the GC content of the two sequences. Equals [`Kimura2P`] at `θ = ½`.
pub struct Tamura;

impl Tamura {
    /// Distance from a pair-count table.
    pub fn from_counts(c: &DnaCounts, rates: RateHet) -> f64 {
        let n_comparable = c.n_comparable();
        let (ti, tv) = (c.transitions(), c.transversions());
        if n_comparable == 0 || ti + tv == 0 {
            return 0.0; // no comparable sites, or all comparable sites identical
        }
        let n = n_comparable as f64;
        let scale = 1.0 - rates.p_invar;
        let big_p = (ti as f64 / n) / scale;
        let big_q = (tv as f64 / n) / scale;
        // θ is a composition, not a divergence: not rescaled for invariant sites.
        let base_count = c.base_counts();
        let gc = base_count[1] + base_count[2]; // C and G over both sequences
        let theta = gc as f64 / (2.0 * n);
        let h = 2.0 * theta * (1.0 - theta);
        let arg1 = 1.0 - big_p / h - big_q;
        let arg2 = 1.0 - 2.0 * big_q;
        if h <= 0.0 || arg1 <= 0.0 || arg2 <= 0.0 {
            f64::INFINITY // distance undefined (saturation or degenerate GC)
        } else {
            scale
                * (corrected_term(h, arg1, rates.gamma_shape)
                    + corrected_term(0.5 * (1.0 - h), arg2, rates.gamma_shape))
        }
    }
}

impl ModelCalculation<DNA> for Tamura {
    fn distance(s1: &[DnaSymbol], s2: &[DnaSymbol], rates: RateHet) -> f64 {
        Self::from_counts(&DnaCounts::from_symbols(s1, s2), rates)
    }

    fn distance_prepared(data: &Prepared<'_, DNA>, i: usize, j: usize, rates: RateHet) -> f64 {
        Self::from_counts(&data.dna_counts(i, j), rates)
    }
}

/// The substitution models. A model that does not fit the alphabet is an error.
#[derive(Clone, Debug, Default, ts_rs::TS, Serialize, Deserialize)]
#[ts(export, export_to = "../../wasm/types/lib_types.ts")]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
#[non_exhaustive]
pub enum SubstitutionModel {
    /// p-distance: proportion of differing sites (DNA, protein).
    #[default]
    PDiff,
    /// Jukes–Cantor 1969 (DNA).
    JukesCantor,
    /// Kimura two-parameter 1980 (DNA).
    Kimura2P,
    /// Tajima–Nei 1984 (DNA).
    TajimaNei,
    /// Tamura 1992 (DNA).
    Tamura,
    /// Poisson (protein).
    Poisson,
    /// Kimura 1983 (protein).
    KimuraProtein,
    /// ML distance under GTR with explicit `gtr_rates` (DNA).
    Gtr,
    /// ML distance under HKY85 with explicit `kappa` (DNA).
    Hky,
    /// ML distance under F84 with explicit `kappa` (DNA).
    F84,
    /// Closed-form GTR distance estimated per pair (DNA; long, low-divergence alignments).
    EmpiricalGtr,
    /// ML distance under LG, Le & Gascuel 2008 (protein).
    Lg,
    /// ML distance under WAG, Whelan & Goldman 2001 (protein).
    Wag,
    /// ML distance under JTT, Jones, Taylor & Thornton 1992 (protein).
    Jtt,
    /// ML distance under JTT-DCMut, Kosiol & Goldman 2005 (protein).
    JttDcmut,
    /// ML distance under Dayhoff, Dayhoff, Schwartz & Orcutt 1978 (protein).
    Dayhoff,
    /// ML distance under DCMut-Dayhoff, Kosiol & Goldman 2005 (protein).
    DayhoffDcmut,
    /// ML distance under the rate matrix in `matrix`, PAML layout (protein).
    Custom,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::{DNA, Protein, dna, protein};

    // --- PDiff DNA ---

    #[test]
    fn test_pdiff_dna_two_differences() {
        assert_eq!(
            pairwise_distance::<PDiff, DNA>(&dna!("ACGTA"), &dna!("AGGTC")),
            0.4
        );
    }

    #[test]
    fn test_pdiff_dna_identical() {
        let s = dna!("ACGT");
        assert_eq!(pairwise_distance::<PDiff, DNA>(&s, &s), 0.0);
    }

    #[test]
    fn test_pdiff_dna_gapped_positions_excluded_from_denominator() {
        // pos 0: A vs T — difference; pos 1: Gap vs C — not comparable (excluded);
        // pos 2: G vs G — same. n_comparable=2, diffs=1, so 1/2.
        assert!(
            (pairwise_distance::<PDiff, DNA>(&dna!("A-G"), &dna!("TCG")) - 1.0 / 2.0).abs() < 1e-12
        );
    }

    // --- PDiff Protein ---

    #[test]
    fn test_pdiff_protein_one_difference() {
        assert_eq!(
            pairwise_distance::<PDiff, Protein>(&protein!("ACDE"), &protein!("ACDF")),
            0.25
        );
    }

    #[test]
    fn test_pdiff_protein_identical() {
        let s = protein!("ARN");
        assert_eq!(pairwise_distance::<PDiff, Protein>(&s, &s), 0.0);
    }

    #[test]
    fn test_pdiff_protein_gaps_not_counted_as_differences() {
        assert_eq!(
            pairwise_distance::<PDiff, Protein>(&protein!("A-D"), &protein!("ARD")),
            0.0
        );
    }

    // --- JukesCantor ---

    #[test]
    fn test_jukes_cantor_dna() {
        let p = 0.4_f64;
        let expected = -0.75 * (1.0 - (4.0 / 3.0) * p).ln();
        assert!(
            (pairwise_distance::<JukesCantor, DNA>(&dna!("ACGTA"), &dna!("AGGTC")) - expected)
                .abs()
                < 1e-6
        );
    }

    #[test]
    fn test_jukes_cantor_identical() {
        let s = dna!("ACGT");
        assert_eq!(pairwise_distance::<JukesCantor, DNA>(&s, &s), 0.0);
    }

    #[test]
    fn test_jukes_cantor_saturated_returns_infinity() {
        // p >= 0.75 means the formula is undefined
        assert_eq!(
            pairwise_distance::<JukesCantor, DNA>(&dna!("AAAA"), &dna!("CGTC")),
            f64::INFINITY
        );
    }

    // --- Kimura2P ---

    #[test]
    fn test_kimura2p_identical() {
        let s = dna!("ACGT");
        assert_eq!(pairwise_distance::<Kimura2P, DNA>(&s, &s), 0.0);
    }

    #[test]
    fn test_kimura2p_pure_transitions() {
        // A↔G and C↔T are transitions; p = 1.0, q = 0.0 → denom1 = -1 ≤ 0 → infinity
        assert_eq!(
            pairwise_distance::<Kimura2P, DNA>(&dna!("ACAC"), &dna!("GTGT")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_kimura2p_pure_transversions() {
        // A↔C, A↔T, G↔C, G↔T are transversions; p = 0, q = 1.0 → denom2 = -1 ≤ 0 → infinity
        assert_eq!(
            pairwise_distance::<Kimura2P, DNA>(&dna!("AAGG"), &dna!("CTCT")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_kimura2p_mixed() {
        // 1 transition (A→G) and 1 transversion (A→C) out of 4 positions
        let p = 0.25_f64;
        let q = 0.25_f64;
        let expected = -0.5 * (1.0 - 2.0 * p - q).ln() - 0.25 * (1.0 - 2.0 * q).ln();
        assert!(
            (pairwise_distance::<Kimura2P, DNA>(&dna!("AATT"), &dna!("GCTT")) - expected).abs()
                < 1e-12
        );
    }

    #[test]
    fn test_kimura2p_saturated_transversions_returns_infinity() {
        // q = 1.0 → denom2 = 1 - 2*1 = -1 ≤ 0 → infinity
        assert_eq!(
            pairwise_distance::<Kimura2P, DNA>(&dna!("AG"), &dna!("CT")),
            f64::INFINITY
        );
    }

    // --- Poisson (Protein) ---

    #[test]
    fn test_poisson_identical() {
        let s = protein!("ARND");
        assert_eq!(pairwise_distance::<Poisson, Protein>(&s, &s), 0.0);
    }

    #[test]
    fn test_poisson_one_difference() {
        // p = 0.25 → d = -ln(0.75)
        let expected = -(1.0_f64 - 0.25).ln();
        assert!(
            (pairwise_distance::<Poisson, Protein>(&protein!("ARND"), &protein!("ARNE"))
                - expected)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn test_poisson_fully_different_returns_infinity() {
        // p = 1.0 → infinity
        assert_eq!(
            pairwise_distance::<Poisson, Protein>(&protein!("AR"), &protein!("DE")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_poisson_gaps_not_counted_as_differences() {
        // only 0 real differences out of 3 positions → p = 0 → d = 0
        assert_eq!(
            pairwise_distance::<Poisson, Protein>(&protein!("A-N"), &protein!("ARN")),
            0.0
        );
    }

    // --- KimuraProtein ---

    #[test]
    fn test_kimura_protein_identical() {
        let s = protein!("ARND");
        assert_eq!(pairwise_distance::<KimuraProtein, Protein>(&s, &s), 0.0);
    }

    #[test]
    fn test_kimura_protein_one_difference() {
        // p = 0.25 → d = -ln(1 - 0.25 - 0.2·0.25²)
        let p = 0.25_f64;
        let expected = -(1.0 - p - 0.2 * p * p).ln();
        assert!(
            (pairwise_distance::<KimuraProtein, Protein>(&protein!("ARND"), &protein!("ARNE"))
                - expected)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn test_kimura_protein_exceeds_poisson() {
        // The 0.2·p² term makes Kimura's correction larger than Poisson's for p>0.
        let (a, b) = (protein!("ARNDC"), protein!("ARKEG")); // 3 diffs of 5 → p = 0.6
        let kimura = pairwise_distance::<KimuraProtein, Protein>(&a, &b);
        let poisson = pairwise_distance::<Poisson, Protein>(&a, &b);
        assert!(kimura > poisson, "kimura={kimura}, poisson={poisson}");
    }

    #[test]
    fn test_kimura_protein_saturated_returns_infinity() {
        // p = 1.0 → arg = 1 - 1 - 0.2 = -0.2 ≤ 0 → infinity
        assert_eq!(
            pairwise_distance::<KimuraProtein, Protein>(&protein!("AR"), &protein!("DE")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_kimura_protein_gaps_not_counted_as_differences() {
        assert_eq!(
            pairwise_distance::<KimuraProtein, Protein>(&protein!("A-N"), &protein!("ARN")),
            0.0
        );
    }

    // --- TajimaNei ---

    #[test]
    fn test_tajima_nei_identical() {
        let s = dna!("ACGT");
        assert_eq!(pairwise_distance::<TajimaNei, DNA>(&s, &s), 0.0);
    }

    #[test]
    fn test_tajima_nei_hand_computed() {
        // ACGT vs AGGT: 1 diff (C↔G) of 4. Base counts A=2,C=1,G=3,T=2 over the
        // 8 observed bases → Σgᵢ² = 0.28125; the single C/G pair gives
        // h = 0.25²/(2·0.125·0.375) = 2/3, so p²/h = 0.09375 and
        // b = ½(1 - 0.28125 + 0.09375) = 0.40625.
        let p = 0.25_f64;
        let b = 0.40625_f64;
        let expected = -b * (1.0 - p / b).ln();
        assert!(
            (pairwise_distance::<TajimaNei, DNA>(&dna!("ACGT"), &dna!("AGGT")) - expected).abs()
                < 1e-12
        );
    }

    #[test]
    fn test_tajima_nei_equals_jukes_cantor_when_uniform() {
        // Tajima-Nei reduces exactly to Jukes-Cantor when base frequencies are
        // equal AND every base-pair difference is equally frequent. The 6 leading
        // columns realise each of the 6 distinct unordered base pairs exactly once
        //   {A,C} {A,G} {A,T} {C,G} {C,T} {G,T}
        // which on its own gives every base count 3; the 12 trailing identical
        // columns (3 each of A/C/G/T) keep gᵢ = 0.25 while lowering p to 1/3 so
        // Jukes-Cantor stays below saturation.
        let s1 = dna!("AGTCTGAAACCCGGGTTT");
        let s2 = dna!("CAAGCTAAACCCGGGTTT");
        let tn = pairwise_distance::<TajimaNei, DNA>(&s1, &s2);
        let jc = pairwise_distance::<JukesCantor, DNA>(&s1, &s2);
        assert!(
            (tn - jc).abs() < 1e-9,
            "Tajima-Nei ({tn}) should match Jukes-Cantor ({jc}) under uniform composition"
        );
    }

    #[test]
    fn test_tajima_nei_saturated_returns_infinity() {
        // AA vs CC: p = 1, g_A = g_C = 0.5, h = 2 → b = 0.5 → 1 - p/b = -1 → infinity
        assert_eq!(
            pairwise_distance::<TajimaNei, DNA>(&dna!("AA"), &dna!("CC")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_tajima_nei_gaps_excluded() {
        // pos1 gapped (excluded); remaining sites identical → p = 0 → d = 0
        assert_eq!(
            pairwise_distance::<TajimaNei, DNA>(&dna!("A-GT"), &dna!("ACGT")),
            0.0
        );
    }

    // --- Tamura ---

    #[test]
    fn test_tamura_identical() {
        let s = dna!("ACGT");
        assert_eq!(pairwise_distance::<Tamura, DNA>(&s, &s), 0.0);
    }

    #[test]
    fn test_tamura_equals_kimura2p_at_gc_half() {
        // Pooled GC content is exactly 0.5 (each sequence has 4 of 8 bases G/C),
        // at which θ = 0.5, h = 0.5, and Tamura's formula collapses to Kimura-2P.
        // One transition (A↔G) and one transversion (C↔A); GC stays balanced.
        let s1 = dna!("ACGTACGT");
        let s2 = dna!("GAGTACGT");
        let tamura = pairwise_distance::<Tamura, DNA>(&s1, &s2);
        let k2p = pairwise_distance::<Kimura2P, DNA>(&s1, &s2);
        assert!(
            (tamura - k2p).abs() < 1e-12,
            "tamura={tamura} should equal k2p={k2p} at GC=0.5"
        );
    }

    #[test]
    fn test_tamura_gc_correction_differs_from_kimura2p() {
        // θ ≠ 0.5: AATT vs GCTT has 1 transition, 1 transversion, GC = 0.25 → h = 0.375.
        let big_p = 0.25_f64;
        let big_q = 0.25_f64;
        let h = 0.375_f64;
        let expected =
            -h * (1.0 - big_p / h - big_q).ln() - 0.5 * (1.0 - h) * (1.0 - 2.0 * big_q).ln();
        let tamura = pairwise_distance::<Tamura, DNA>(&dna!("AATT"), &dna!("GCTT"));
        assert!((tamura - expected).abs() < 1e-12, "tamura={tamura}");
        // And it must genuinely differ from Kimura-2P when GC ≠ 0.5.
        let k2p = pairwise_distance::<Kimura2P, DNA>(&dna!("AATT"), &dna!("GCTT"));
        assert!((tamura - k2p).abs() > 1e-6, "tamura={tamura}, k2p={k2p}");
    }

    #[test]
    fn test_tamura_saturated_returns_infinity() {
        // Pure transitions → P = 1, arg1 = 1 - 1/h - 0 < 0 → infinity
        assert_eq!(
            pairwise_distance::<Tamura, DNA>(&dna!("ACAC"), &dna!("GTGT")),
            f64::INFINITY
        );
    }

    #[test]
    fn test_tamura_gaps_excluded() {
        assert_eq!(
            pairwise_distance::<Tamura, DNA>(&dna!("A-GT"), &dna!("ACGT")),
            0.0
        );
    }

    // --- Rate heterogeneity (+Γ) and invariant sites (+I) ---

    fn gamma(alpha: f64) -> RateHet {
        RateHet {
            gamma_shape: Some(alpha),
            p_invar: 0.0,
        }
    }

    fn pinv(p: f64) -> RateHet {
        RateHet {
            gamma_shape: None,
            p_invar: p,
        }
    }

    #[test]
    fn test_rate_het_none_matches_uncorrected() {
        // RateHet::NONE must reproduce the classic model exactly, including a
        // p_invar of 0.0 written out explicitly.
        let (s1, s2) = (dna!("ACGTA"), dna!("AGGTC"));
        let classic = pairwise_distance::<JukesCantor, DNA>(&s1, &s2);
        assert_eq!(JukesCantor::distance(&s1, &s2, RateHet::NONE), classic);
        assert_eq!(JukesCantor::distance(&s1, &s2, pinv(0.0)), classic);
    }

    #[test]
    fn test_jukes_cantor_gamma_reference_value() {
        // d_Γ = (3α/4)·[(1 − 4p/3)^(−1/α) − 1] (Jin & Nei 1990). p = 2/5.
        let p = 0.4_f64;
        let alpha = 0.5_f64;
        let expected = 0.75 * alpha * ((1.0 - (4.0 / 3.0) * p).powf(-1.0 / alpha) - 1.0);
        let got = JukesCantor::distance(&dna!("ACGTA"), &dna!("AGGTC"), gamma(alpha));
        assert!(
            (got - expected).abs() < 1e-12,
            "got={got}, expected={expected}"
        );
        // Gamma rate variation inflates the distance relative to the uniform-rate model.
        let plain = pairwise_distance::<JukesCantor, DNA>(&dna!("ACGTA"), &dna!("AGGTC"));
        assert!(got > plain, "gamma={got} should exceed plain JC={plain}");
    }

    #[test]
    fn test_gamma_large_alpha_approaches_uncorrected() {
        // As α → ∞ the gamma correction converges back to −c·ln(arg).
        let (s1, s2) = (dna!("ACGTA"), dna!("AGGTC"));
        let plain = pairwise_distance::<JukesCantor, DNA>(&s1, &s2);
        let big_alpha = JukesCantor::distance(&s1, &s2, gamma(1e6));
        assert!(
            (plain - big_alpha).abs() < 1e-3,
            "plain={plain}, big_alpha={big_alpha}"
        );
    }

    #[test]
    fn test_jukes_cantor_invariant_reference_value() {
        // d_I = (1 − p_inv)·[−¾·ln(1 − (4/3)·(p/(1 − p_inv)))]. p = 2/5, p_inv = 0.2.
        let p = 0.4_f64;
        let p_inv = 0.2_f64;
        let scale = 1.0 - p_inv;
        let expected = scale * (-0.75 * (1.0 - (4.0 / 3.0) * (p / scale)).ln());
        let got = JukesCantor::distance(&dna!("ACGTA"), &dna!("AGGTC"), pinv(p_inv));
        assert!(
            (got - expected).abs() < 1e-12,
            "got={got}, expected={expected}"
        );
    }

    #[test]
    fn test_kimura2p_gamma_matches_jin_nei() {
        // AATT vs GCTT: 1 transition, 1 transversion → P = Q = 0.25.
        // Jin & Nei (1990): d_Γ = (α/2)[(1−2P−Q)^(−1/α) + ½(1−2Q)^(−1/α) − 3/2].
        let (big_p, big_q, alpha) = (0.25_f64, 0.25_f64, 0.7_f64);
        let arg1 = 1.0 - 2.0 * big_p - big_q;
        let arg2 = 1.0 - 2.0 * big_q;
        let expected =
            0.5 * alpha * (arg1.powf(-1.0 / alpha) + 0.5 * arg2.powf(-1.0 / alpha) - 1.5);
        let got = Kimura2P::distance(&dna!("AATT"), &dna!("GCTT"), gamma(alpha));
        assert!(
            (got - expected).abs() < 1e-12,
            "got={got}, expected={expected}"
        );
    }

    #[test]
    fn test_poisson_invariant_and_gamma_compose() {
        // Poisson +I+Γ: d = (1−p_inv)·α·[(1 − p/(1−p_inv))^(−1/α) − 1]. p = 1/4.
        let p = 0.25_f64;
        let (alpha, p_inv) = (0.6_f64, 0.1_f64);
        let scale = 1.0 - p_inv;
        let expected = scale * alpha * ((1.0 - p / scale).powf(-1.0 / alpha) - 1.0);
        let rates = RateHet {
            gamma_shape: Some(alpha),
            p_invar: p_inv,
        };
        let got = Poisson::distance(&protein!("ARND"), &protein!("ARNE"), rates);
        assert!(
            (got - expected).abs() < 1e-12,
            "got={got}, expected={expected}"
        );
    }

    #[test]
    fn test_corrections_preserve_saturation() {
        // Saturated p stays infinite regardless of the gamma shape.
        assert_eq!(
            JukesCantor::distance(&dna!("AAAA"), &dna!("CGTC"), gamma(0.5)),
            f64::INFINITY
        );
        // Invariant-sites rescaling can push an otherwise-finite p past saturation
        // (p = 0.4, p_inv = 0.5 → effective p = 0.8 ≥ 0.75).
        assert_eq!(
            JukesCantor::distance(&dna!("ACGTA"), &dna!("AGGTC"), pinv(0.5)),
            f64::INFINITY
        );
    }

    #[test]
    fn test_pdiff_ignores_rate_variation() {
        let (s1, s2) = (dna!("ACGTA"), dna!("AGGTC"));
        let classic = <PDiff as ModelCalculation<DNA>>::distance(&s1, &s2, RateHet::NONE);
        let with_rates = <PDiff as ModelCalculation<DNA>>::distance(
            &s1,
            &s2,
            RateHet {
                gamma_shape: Some(0.5),
                p_invar: 0.3,
            },
        );
        assert_eq!(classic, with_rates);
    }

    // --- unknown characters (N / X) are missing data, like gaps ---

    #[test]
    fn test_unknown_dna_characters_change_no_distance() {
        // Extra columns where either side is N or a gap (including N/N, which is not a
        // match) must not alter any model's distance.
        let (a, b) = (dna!("ACGTACGTACGT"), dna!("ACGAACGTCCGA"));
        let (an, bn) = (dna!("ACGTACGTACGTNN-A"), dna!("ACGAACGTCCGAAN-N"));
        macro_rules! check {
            ($($m:ty),*) => {$(
                let plain = pairwise_distance::<$m, DNA>(&a, &b);
                let padded = pairwise_distance::<$m, DNA>(&an, &bn);
                assert_eq!(plain.to_bits(), padded.to_bits(), stringify!($m));
            )*};
        }
        check!(PDiff, JukesCantor, Kimura2P, TajimaNei, Tamura);
    }

    #[test]
    fn test_unknown_protein_characters_change_no_distance() {
        let (a, b) = (protein!("ARNDCQEGHILK"), protein!("ARNDCQEGHIAK"));
        let (ax, bx) = (protein!("ARNDCQEGHILKXX-A"), protein!("ARNDCQEGHIAKAX-X"));
        macro_rules! check {
            ($($m:ty),*) => {$(
                let plain = pairwise_distance::<$m, Protein>(&a, &b);
                let padded = pairwise_distance::<$m, Protein>(&ax, &bx);
                assert_eq!(plain.to_bits(), padded.to_bits(), stringify!($m));
            )*};
        }
        check!(PDiff, Poisson, KimuraProtein);
    }

    #[test]
    fn test_unknown_is_neither_match_nor_mismatch() {
        // One N against a base used to count as a difference.
        assert_eq!(
            pairwise_distance::<PDiff, DNA>(&dna!("ACGTACGTAC"), &dna!("ACGTNCGTAC")),
            0.0
        );
        assert_eq!(
            pairwise_distance::<PDiff, Protein>(&protein!("ARNDCQEGHI"), &protein!("ARNDXQEGHI")),
            0.0
        );
    }

    #[test]
    fn test_pair_counts_agree_with_the_byte_kernel() {
        // The two ways of counting differences (byte kernel, 4×4 table) must agree.
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for len in [0usize, 1, 5, 31, 32, 33, 100, 257] {
            let s1: Vec<DnaSymbol> = (0..len)
                .map(|_| DNA::encode(b"ACGTN-"[(next() % 6) as usize]))
                .collect();
            let s2: Vec<DnaSymbol> = (0..len)
                .map(|_| DNA::encode(b"ACGTN-"[(next() % 6) as usize]))
                .collect();
            let c = DnaCounts::from_symbols(&s1, &s2);
            assert_eq!(
                (c.n_diff(), c.n_comparable()),
                diff_and_comparable::<DNA>(&s1, &s2),
                "len {len}"
            );
        }
    }
}
