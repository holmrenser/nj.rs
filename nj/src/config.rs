//! Configuration and result types shared by the library and the Python and WASM bindings.

pub use crate::alphabet::Alphabet;
pub use crate::distance_matrix::DistanceResult;
pub use crate::models::SubstitutionModel;
use serde::{Deserialize, Serialize};

/// Default for [`NJConfig::max_distance`], in substitutions per site.
pub const DEFAULT_MAX_DISTANCE: f64 = 10.0;

/// One aligned sequence.
#[derive(Clone, Debug, ts_rs::TS, Serialize, Deserialize)]
#[ts(export, export_to = "../../wasm/types/lib_types.ts")]
pub struct SequenceObject {
    /// Sequence name, e.g. the FASTA header without `>`.
    pub identifier: String,
    /// Aligned sequence; `-` is a gap.
    pub sequence: String,
}

impl SequenceObject {
    /// Length of the sequence in bytes.
    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    /// Returns `true` if the sequence is empty.
    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }
}

/// Configuration for [`crate::distance_matrix()`] and [`crate::average_distance`].
///
/// The fields have the same meaning as in [`NJConfig`].
#[derive(Serialize, Deserialize, ts_rs::TS, Clone, Debug, Default)]
#[ts(export, export_to = "../../wasm/types/lib_types.ts", optional_fields)]
pub struct DistConfig {
    /// The aligned sequences, all of the same length.
    pub msa: Vec<SequenceObject>,
    /// Model used for pairwise distances (default `PDiff`).
    #[serde(default)]
    #[ts(as = "Option<SubstitutionModel>", optional)]
    pub substitution_model: SubstitutionModel,
    /// Force the alphabet instead of detecting it.
    #[serde(default)]
    pub alphabet: Option<Alphabet>,
    /// Worker thread cap (with the `parallel` feature); `None` uses all cores.
    #[serde(default)]
    pub num_threads: Option<usize>,
    /// Gamma shape `α > 0`; `None` for uniform rates.
    #[serde(default)]
    pub gamma_shape: Option<f64>,
    /// Proportion of invariant sites in `[0, 1)`.
    #[serde(default)]
    pub p_invar: Option<f64>,
    /// Rate matrix for [`SubstitutionModel::Custom`] as PAML-layout text.
    #[serde(default)]
    pub matrix: Option<String>,
    /// Exchangeabilities `AC, AG, AT, CG, CT, GT` for [`SubstitutionModel::Gtr`].
    #[serde(default)]
    pub gtr_rates: Option<Vec<f64>>,
    /// Base frequencies `A, C, G, T` for `Gtr`, `Hky` and `F84`; pooled from the alignment when `None`.
    #[serde(default)]
    pub base_frequencies: Option<Vec<f64>>,
    /// `kappa` for [`SubstitutionModel::Hky`] and [`SubstitutionModel::F84`].
    #[serde(default)]
    pub kappa: Option<f64>,
}

/// Configuration for [`crate::nj()`].
///
/// Only `msa` is required; use `..Default::default()` for the rest. The alphabet is
/// auto-detected unless `alphabet` is set, and a model that does not fit the alphabet is
/// an error.
#[derive(Serialize, Deserialize, ts_rs::TS, Clone, Debug, Default)]
#[ts(export, export_to = "../../wasm/types/lib_types.ts", optional_fields)]
pub struct NJConfig {
    /// The aligned sequences, all of the same length.
    pub msa: Vec<SequenceObject>,
    /// Bootstrap replicates; `0` (the default) disables bootstrapping.
    #[serde(default)]
    #[ts(as = "Option<usize>", optional)]
    pub n_bootstrap_samples: usize,
    /// Model used for pairwise distances (default `PDiff`).
    #[serde(default)]
    #[ts(as = "Option<SubstitutionModel>", optional)]
    pub substitution_model: SubstitutionModel,
    /// Force the alphabet instead of detecting it.
    #[serde(default)]
    pub alphabet: Option<Alphabet>,
    /// Worker thread cap (with the `parallel` feature); `None` uses all cores.
    #[serde(default)]
    pub num_threads: Option<usize>,
    /// Also return the distance matrix in [`NJResult::distance_matrix`].
    #[serde(default)]
    #[ts(as = "Option<bool>", optional)]
    pub return_distance_matrix: bool,
    /// Also return the mean pairwise distance in [`NJResult::average_distance`].
    #[serde(default)]
    #[ts(as = "Option<bool>", optional)]
    pub return_average_distance: bool,
    /// Gamma shape `α > 0`; `None` for uniform rates. Ignored by `PDiff`.
    #[serde(default)]
    pub gamma_shape: Option<f64>,
    /// Proportion of invariant sites in `[0, 1)`. Ignored by `PDiff`.
    #[serde(default)]
    pub p_invar: Option<f64>,
    /// Rate matrix for [`SubstitutionModel::Custom`] (required there, rejected elsewhere), as
    /// PAML-layout text: the lower triangle of the exchangeabilities by rows, then the
    /// frequencies, in the order `ARNDCQEGHILKMFPSTWYV`.
    #[serde(default)]
    pub matrix: Option<String>,
    /// Exchangeabilities `AC, AG, AT, CG, CT, GT` for [`SubstitutionModel::Gtr`] (required
    /// there, rejected elsewhere). Only ratios matter.
    #[serde(default)]
    pub gtr_rates: Option<Vec<f64>>,
    /// Base frequencies `A, C, G, T` for `Gtr`, `Hky` and `F84`; pooled from the alignment
    /// when `None`.
    #[serde(default)]
    pub base_frequencies: Option<Vec<f64>>,
    /// `kappa >= 0` for [`SubstitutionModel::Hky`] (transition/transversion rate ratio) and
    /// [`SubstitutionModel::F84`] (PAML's `kappa`); required there, rejected elsewhere.
    #[serde(default)]
    pub kappa: Option<f64>,
    /// Distance given to saturated pairs, whose estimate is infinite; `None` uses
    /// [`DEFAULT_MAX_DISTANCE`]. A warning event reports how many pairs were capped.
    #[serde(default)]
    pub max_distance: Option<f64>,
}

/// Result of [`crate::nj()`].
#[derive(Serialize, Deserialize, ts_rs::TS, Clone, Debug, PartialEq)]
#[ts(export, export_to = "../../wasm/types/lib_types.ts", optional_fields)]
pub struct NJResult {
    /// The tree in Newick format, with bootstrap support on internal nodes if requested.
    pub newick: String,
    /// Present when [`NJConfig::return_distance_matrix`] is set (saturated pairs capped).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub distance_matrix: Option<DistanceResult>,
    /// Present when [`NJConfig::return_average_distance`] is set.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub average_distance: Option<f64>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn configs_need_only_msa() {
        let nj: NJConfig = serde_json::from_str(r#"{"msa": []}"#).unwrap();
        assert_eq!(nj.n_bootstrap_samples, 0);
        assert!(matches!(nj.substitution_model, SubstitutionModel::PDiff));
        let dist: DistConfig = serde_json::from_str(r#"{"msa": []}"#).unwrap();
        assert!(matches!(dist.substitution_model, SubstitutionModel::PDiff));
    }
}
