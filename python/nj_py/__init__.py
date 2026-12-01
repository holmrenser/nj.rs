from __future__ import annotations

from typing import Callable, Literal, NotRequired, Required, TypedDict

from nj_py._nj_py import average_distance as _average_distance
from nj_py._nj_py import distance_matrix as _distance_matrix
from nj_py._nj_py import nj as _nj

SubstitutionModel = Literal[
    "PDiff",
    "JukesCantor",
    "Kimura2P",
    "TajimaNei",
    "Tamura",
    "Gtr",
    "Hky",
    "F84",
    "EmpiricalGtr",
    "Poisson",
    "KimuraProtein",
    "Lg",
    "Wag",
    "Jtt",
    "JttDcmut",
    "Dayhoff",
    "DayhoffDcmut",
    "Custom",
]
Alphabet = Literal["DNA", "Protein"]
LogLevel = Literal["Info", "Warning"]


class SequenceObject(TypedDict):
    identifier: str
    sequence: str


class DistanceResult(TypedDict):
    names: list[str]
    matrix: list[list[float]]


class NJResult(TypedDict):
    newick: Required[str]
    distance_matrix: NotRequired[DistanceResult]
    average_distance: NotRequired[float]


class MsaValidatedEvent(TypedDict):
    type: Literal["MsaValidated"]
    n_sequences: int
    n_sites: int


class AlphabetDetectedEvent(TypedDict):
    type: Literal["AlphabetDetected"]
    alphabet: Alphabet


class ComputingDistancesEvent(TypedDict):
    type: Literal["ComputingDistances"]


class RunningNJEvent(TypedDict):
    type: Literal["RunningNJ"]


class BootstrapStartedEvent(TypedDict):
    type: Literal["BootstrapStarted"]
    total: int


class BootstrapProgressEvent(TypedDict):
    type: Literal["BootstrapProgress"]
    completed: int
    total: int


class AnnotatingBootstrapEvent(TypedDict):
    type: Literal["AnnotatingBootstrap"]


class LogEvent(TypedDict):
    type: Literal["Log"]
    level: LogLevel
    message: str


NJEvent = (
    MsaValidatedEvent
    | AlphabetDetectedEvent
    | ComputingDistancesEvent
    | RunningNJEvent
    | BootstrapStartedEvent
    | BootstrapProgressEvent
    | AnnotatingBootstrapEvent
    | LogEvent
)


def nj(
    msa: list[SequenceObject],
    *,
    substitution_model: SubstitutionModel = "PDiff",
    n_bootstrap_samples: int = 0,
    return_distance_matrix: bool = False,
    return_average_distance: bool = False,
    gamma_shape: float | None = None,
    p_invar: float | None = None,
    matrix: str | None = None,
    gtr_rates: list[float] | None = None,
    base_frequencies: list[float] | None = None,
    kappa: float | None = None,
    max_distance: float | None = None,
    on_event: Callable[[NJEvent], None] | None = None,
) -> NJResult:
    """Build a neighbor-joining tree.

    Args:
        msa: Aligned sequences, ``{"identifier": ..., "sequence": ...}`` dicts of equal length.
        substitution_model: Distance model; it must fit the detected alphabet. See
            https://github.com/holmrenser/nj.rs/blob/main/docs/models.md
        n_bootstrap_samples: Bootstrap replicates; ``0`` disables bootstrapping.
        return_distance_matrix: Also return the distance matrix.
        return_average_distance: Also return the mean pairwise distance.
        gamma_shape: Gamma rate-variation shape ``alpha > 0``; ``None`` for uniform rates.
        p_invar: Proportion of invariant sites in ``[0, 1)``.
        matrix: PAML-layout rate matrix, required for ``"Custom"``.
        gtr_rates: Exchangeabilities ``AC, AG, AT, CG, CT, GT``, required for ``"Gtr"``.
        base_frequencies: ``A, C, G, T`` for ``"Gtr"``, ``"Hky"`` and ``"F84"``; pooled from
            the alignment by default.
        kappa: Required for ``"Hky"`` (transition/transversion rate ratio) and ``"F84"``.
        max_distance: Distance given to saturated pairs (default ``10.0``); a ``"Log"``
            warning event reports how many were capped.
        on_event: Called with event dicts such as
            ``{"type": "BootstrapProgress", "completed": 5, "total": 100}``.

    Returns:
        ``{"newick": ...}``, plus ``"distance_matrix"`` and ``"average_distance"`` if requested.

    Raises:
        ValueError: On invalid input, parameters or model/alphabet combination.
    """
    return _nj(
        {
            "msa": msa,
            "substitution_model": substitution_model,
            "n_bootstrap_samples": n_bootstrap_samples,
            "return_distance_matrix": return_distance_matrix,
            "return_average_distance": return_average_distance,
            "gamma_shape": gamma_shape,
            "p_invar": p_invar,
            "matrix": matrix,
            "gtr_rates": gtr_rates,
            "base_frequencies": base_frequencies,
            "kappa": kappa,
            "max_distance": max_distance,
        },
        on_event,
    )


def distance_matrix(
    msa: list[SequenceObject],
    *,
    substitution_model: SubstitutionModel = "PDiff",
    gamma_shape: float | None = None,
    p_invar: float | None = None,
    matrix: str | None = None,
    gtr_rates: list[float] | None = None,
    base_frequencies: list[float] | None = None,
    kappa: float | None = None,
) -> DistanceResult:
    """Compute the pairwise distance matrix (saturated pairs are ``inf``).

    Arguments as for :func:`nj`.

    Returns:
        ``{"names": [...], "matrix": [[...]]}``, symmetric with a zero diagonal.

    Raises:
        ValueError: On invalid input, parameters or model/alphabet combination.
    """
    return _distance_matrix(
        {
            "msa": msa,
            "substitution_model": substitution_model,
            "gamma_shape": gamma_shape,
            "p_invar": p_invar,
            "matrix": matrix,
            "gtr_rates": gtr_rates,
            "base_frequencies": base_frequencies,
            "kappa": kappa,
        }
    )


def average_distance(
    msa: list[SequenceObject],
    *,
    substitution_model: SubstitutionModel = "PDiff",
    gamma_shape: float | None = None,
    p_invar: float | None = None,
    matrix: str | None = None,
    gtr_rates: list[float] | None = None,
    base_frequencies: list[float] | None = None,
    kappa: float | None = None,
) -> float:
    """Compute the mean pairwise distance (``0.0`` for fewer than two sequences).

    Arguments as for :func:`nj`.

    Raises:
        ValueError: On invalid input, parameters or model/alphabet combination.
    """
    return _average_distance(
        {
            "msa": msa,
            "substitution_model": substitution_model,
            "gamma_shape": gamma_shape,
            "p_invar": p_invar,
            "matrix": matrix,
            "gtr_rates": gtr_rates,
            "base_frequencies": base_frequencies,
            "kappa": kappa,
        }
    )


__all__ = [
    "nj",
    "distance_matrix",
    "average_distance",
    "SubstitutionModel",
    "Alphabet",
    "LogLevel",
    "SequenceObject",
    "DistanceResult",
    "NJResult",
    "NJEvent",
    "MsaValidatedEvent",
    "AlphabetDetectedEvent",
    "ComputingDistancesEvent",
    "RunningNJEvent",
    "BootstrapStartedEvent",
    "BootstrapProgressEvent",
    "AnnotatingBootstrapEvent",
    "LogEvent",
]
