"""Partial Least Squares utilities (PLS-DA, VIP computation).

This module provides:
- `plsda_doubleCV`: double cross-validation over number of components
  for PLS-DA classification using AUROC as criterion, optionally residualizing
  the predictors on nuisance covariates inside every training set, and
  optionally selecting a sparsity budget (:mod:`motco.stats.sparse_pls`)
  jointly with the rank.
- `NuisanceDesign`, `fit_nuisance_coefficients`, `residualize`: the per-fold
  covariate residualizer used by that option.
- `calculate_vips`: compute Variable Importance in Projection (VIP) scores
  from a fitted `sklearn.cross_decomposition.PLSRegression` model.
"""

import copy
import logging
import multiprocessing
from dataclasses import dataclass
from functools import partial
from itertools import repeat
from typing import NotRequired, Sequence, TypedDict, Union, overload

import numpy as np
import pandas as pd
from scipy.linalg import pinv
from sklearn.cross_decomposition import PLSRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.preprocessing import OneHotEncoder
from tqdm import tqdm

from .sparse_pls import SparsityDesign

logger = logging.getLogger(__name__)


class PLSDAResult(TypedDict):
    table: pd.DataFrame
    models: list[PLSRegression]
    nuisance_min_training_df: NotRequired[int]


@dataclass(frozen=True)
class NuisanceDesign:
    """Row-aligned nuisance design for covariate residualization.

    ``conditioning`` (``n × k``) holds the design the covariate coefficients
    are estimated conditional on (for example drop-first stage indicators),
    without an intercept; ``covariates`` (``n × q``) holds the covariate
    columns whose fitted part is removed. The residualization regresses each
    predictor on ``[1, conditioning, covariates]`` and subtracts only the
    covariate part, so signal collinear with the covariates but explained by
    the conditioning design is kept (Frisch–Waugh–Lovell). ``kind`` optionally
    names the conditioning design for callers that record it.
    """

    conditioning: np.ndarray
    covariates: np.ndarray
    conditioning_names: tuple[str, ...]
    covariate_names: tuple[str, ...]
    kind: str | None = None

    def __post_init__(self) -> None:
        conditioning = np.asarray(self.conditioning, dtype=float)
        covariates = np.asarray(self.covariates, dtype=float)
        if conditioning.ndim != 2 or covariates.ndim != 2:
            raise ValueError("NuisanceDesign conditioning and covariates must be 2-D matrices.")
        if conditioning.shape[0] != covariates.shape[0]:
            raise ValueError(
                f"NuisanceDesign conditioning has {conditioning.shape[0]} rows but covariates have "
                f"{covariates.shape[0]}."
            )
        if covariates.shape[1] == 0:
            raise ValueError("NuisanceDesign needs at least one covariate column.")
        if conditioning.shape[1] != len(self.conditioning_names) or covariates.shape[1] != len(
            self.covariate_names
        ):
            raise ValueError("NuisanceDesign column names do not match its matrices.")
        object.__setattr__(self, "conditioning", conditioning)
        object.__setattr__(self, "covariates", covariates)
        object.__setattr__(self, "conditioning_names", tuple(self.conditioning_names))
        object.__setattr__(self, "covariate_names", tuple(self.covariate_names))

    @property
    def n_samples(self) -> int:
        return int(self.covariates.shape[0])

    @property
    def column_names(self) -> tuple[str, ...]:
        """Design column names beyond the intercept: conditioning, then covariates."""

        return self.conditioning_names + self.covariate_names

    def matrix(self) -> np.ndarray:
        """The full residualization design ``[1, conditioning, covariates]``."""

        return np.column_stack([np.ones(self.n_samples), self.conditioning, self.covariates])

    def cells(self) -> np.ndarray:
        """One label per row naming its conditioning cell (its distinct conditioning row).

        Under stage indicators these are the stages; under group × stage
        indicators, the group × stage cells. Used to stratify cross-validation
        folds so that every training set contains every conditioning cell.
        """

        return np.array(["|".join(f"{value:g}" for value in row) for row in self.conditioning], dtype=object)

    def rows(self, index: Union[np.ndarray, Sequence[int]]) -> "NuisanceDesign":
        """The design restricted to ``index`` (positional rows)."""

        index = np.asarray(index)
        return NuisanceDesign(
            self.conditioning[index], self.covariates[index], self.conditioning_names, self.covariate_names, self.kind
        )


def fit_nuisance_coefficients(
    X: Union[np.ndarray, pd.DataFrame],
    design: NuisanceDesign,
) -> tuple[np.ndarray, int]:
    """Estimate the covariate coefficients of ``X`` conditional on the design.

    Regresses every column of ``X`` on ``[1, conditioning, covariates]`` by
    least squares and returns the covariate block of the coefficients
    (``q × p``) and the residual degrees of freedom ``n − 1 − k − q``.

    Raises
    ------
    ValueError
        If ``X`` and the design differ in rows, or the design does not have
        full column rank; the message names the design columns.
    """

    X_arr = np.asarray(X, dtype=float)
    if X_arr.shape[0] != design.n_samples:
        raise ValueError(f"X has {X_arr.shape[0]} rows but the nuisance design has {design.n_samples}.")
    M = design.matrix()
    rank = int(np.linalg.matrix_rank(M))
    if rank < M.shape[1]:
        raise ValueError(
            f"The residualization design [intercept, {', '.join(design.column_names)}] is not of full rank "
            f"(rank {rank} of {M.shape[1]} columns on {M.shape[0]} samples); a covariate is collinear with "
            "the conditioning design or with another covariate, or a factor level is absent."
        )
    coefficients = np.linalg.lstsq(M, X_arr, rcond=None)[0]
    k = design.conditioning.shape[1]
    return coefficients[1 + k :, :], int(M.shape[0] - M.shape[1])


@overload
def residualize(X: pd.DataFrame, covariates: np.ndarray, coefficients: np.ndarray) -> pd.DataFrame: ...


@overload
def residualize(X: np.ndarray, covariates: np.ndarray, coefficients: np.ndarray) -> np.ndarray: ...


def residualize(
    X: Union[np.ndarray, pd.DataFrame],
    covariates: np.ndarray,
    coefficients: np.ndarray,
) -> Union[np.ndarray, pd.DataFrame]:
    """Subtract the fitted covariate part: ``X − covariates @ coefficients``.

    Only the covariate columns are read, so held-out rows can be residualized
    with training coefficients without their labels. A DataFrame keeps its
    index and columns.
    """

    shift = np.asarray(covariates, dtype=float) @ np.asarray(coefficients, dtype=float)
    if isinstance(X, pd.DataFrame):
        return X - pd.DataFrame(shift, index=X.index, columns=X.columns)
    return np.asarray(X, dtype=float) - shift


def nuisance_partial_r2(X: Union[np.ndarray, pd.DataFrame], design: NuisanceDesign) -> np.ndarray:
    """Per-feature partial R² of the covariates given the intercept and conditioning.

    ``1 − RSS([1, D, C]) / RSS([1, D])`` for every column of ``X``: the share
    of the variance left after the conditioning design that the covariates
    explain, i.e. what the residualization removes. A column with no variance
    left after the conditioning design gets 0.
    """

    X_arr = np.asarray(X, dtype=float)
    full = design.matrix()
    reduced = full[:, : 1 + design.conditioning.shape[1]]
    rss_full = _residual_sum_of_squares(full, X_arr)
    rss_reduced = _residual_sum_of_squares(reduced, X_arr)
    with np.errstate(divide="ignore", invalid="ignore"):
        r2 = np.where(rss_reduced > 0.0, 1.0 - rss_full / rss_reduced, 0.0)
    return np.clip(r2, 0.0, 1.0)


def _residual_sum_of_squares(M: np.ndarray, X: np.ndarray) -> np.ndarray:
    coefficients = np.linalg.lstsq(M, X, rcond=None)[0]
    residuals = X - M @ coefficients
    return np.einsum("ij,ij->j", residuals, residuals)


def _fit_and_residualize(
    X_train: pd.DataFrame,
    X_held_out: pd.DataFrame,
    design: NuisanceDesign,
    train: np.ndarray,
    held_out: np.ndarray,
    where: str,
) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """Residualize a training set and its held-out rows with the training coefficients."""

    train_design = design.rows(train)
    try:
        coefficients, residual_df = fit_nuisance_coefficients(X_train, train_design)
    except ValueError as exc:
        raise ValueError(f"Nuisance residualization failed in {where}: {exc}") from exc
    return (
        residualize(X_train, train_design.covariates, coefficients),
        residualize(X_held_out, design.covariates[held_out], coefficients),
        residual_df,
    )


def plsda_doubleCV(
    X: pd.DataFrame,
    y: Union[pd.DataFrame, pd.Series],
    cv1_splits: int = 7,
    cv2_splits: int = 8,
    n_repeats: int = 30,
    max_components: int = 50,
    random_state: int = 1203,
    n_jobs: int = 1,
    progress: bool = True,
    *,
    scale: bool = True,
    nuisance: NuisanceDesign | None = None,
    strata: Union[np.ndarray, pd.Series, Sequence[str], None] = None,
    min_components: int = 1,
    sparsity: SparsityDesign | None = None,
) -> PLSDAResult:
    """
    Run canonical double-nested cross-validation for PLS-DA.

    For each outer fold, the inner CV averages AUROC across its V folds and
    selects the n_LV with the highest mean. The outer fold's selected n_LV is
    then evaluated on its held-out test set. Per repeat, the K outer-fold test
    AUROCs are aggregated by mean (and sample std), and the per-fold n_LV
    choices are aggregated by mode (parsimony tie-break). One final model is
    refit per repeat on the full input using the modal n_LV.

    Without a sparsity design each inner fold is fitted once, at the largest
    candidate rank, and every candidate rank is scored from that fit's leading
    components (:func:`_leading_components`). NIPALS extracts components in
    sequence, so the first ``k`` components of a fit at a higher rank are the
    rank-``k`` fit's bit for bit, and each candidate's held-out predictions,
    AUROC and selection are those of a separate fit exactly. With a sparsity
    design each inner fold is fitted once per keep fraction of the ladder, at
    the largest candidate rank, and every candidate rank at that fraction is
    scored from that fit's leading components. The sparse power iteration of
    component ``k`` reads only the matrices deflated by components ``1 … k −
    1``, with the same budget at every component, so the rule is exact there
    too: each (rank, keep fraction) candidate's predictions, AUROC and
    selection are those of its own fit, and the candidate order and tie rules
    are unchanged. A largest candidate rank an inner training fold cannot fit
    raises, as it did when that candidate was fitted on its own. The
    inner-loop fits, whose models are scored and discarded, receive their
    fold's predictors and responses as the float arrays the estimator converts
    the fold's frames to; the outer-fold scores and the per-repeat refits are
    fitted as before.

    Parameters
    ----------
    X: pd.DataFrame
        The predictor variables.
    y: Union[pd.DataFrame, pd.Series]
        The outcome variable.
    cv1_splits: int
        Number of folds in the CV1 (inner) loop. Default: 7.
    cv2_splits: int
        Number of folds in the CV2 (outer) loop. Default: 8.
    n_repeats: int
        Number of repeats of the K-fold outer CV. Default: 30.
    max_components: int
        Maximum number of LV to test (candidates are
        ``min_components..max_components-1``). Default: 50.
    random_state: int
        For reproducibility. Default: 1203.
    n_jobs: int
        Number of parallel workers for the inner CV loop, which distributes
        the keep fractions of an inner fold (one fit each) under a sparsity
        design. Use -1 for all available CPUs. Without a sparsity design an
        inner fold is one fit and no pool is started. The parallel results
        equal the serial ones. Default: 1 (serial).
    progress: bool
        Whether to display a tqdm progress bar over outer folds. Default: True.
    scale: bool
        Keyword-only. Whether every PLS fit (inner, outer and the per-repeat
        refits) rescales the predictors to unit variance. ``False`` fits in the
        metric ``X`` is already in. Default: True.
    nuisance: NuisanceDesign | None
        Keyword-only. When given (row-aligned to ``X``), every training set —
        each outer rest set and each inner training set — estimates the
        covariate coefficients of ``X`` on ``[1, conditioning, covariates]``
        from its own rows (:func:`fit_nuisance_coefficients`), residualizes its
        own rows, and residualizes the held-out rows with the same coefficients
        and the held-out covariate columns alone, so held-out labels never
        enter the residualization. The per-repeat refits use coefficients
        estimated on all rows. Every training design must have full column
        rank; otherwise a ``ValueError`` names the repeat and fold. Default:
        None (no residualization).
    strata: array-like | None
        Keyword-only. Row-aligned labels the outer and inner folds are
        stratified on instead of ``y`` (for example the conditioning cells of
        ``nuisance``, so that every training set contains every cell). Folds
        depend only on the partition the labels define, so labels that
        partition the rows like ``y`` reproduce the default folds. Default:
        None (stratify on ``y``).
    min_components: int
        Keyword-only. The smallest number of latent variables the inner CV
        considers, so the candidates are ``min_components..max_components-1``
        and every outer-fold selection, every modal ``LV`` and every refit
        model has at least this many components. Must satisfy
        ``1 <= min_components < max_components``; otherwise a ``ValueError``
        names both values before any fold is fitted. Default: 1 (the
        unfloored rule; the trajectory latent space applies its own floor,
        see :func:`motco.simulations.evaluation.fit_pls_latent_space`).
    sparsity: SparsityDesign | None
        Keyword-only. When given, every fit is a
        :class:`~motco.stats.sparse_pls.SparsePLSDA` and the inner CV scores
        every pair of a candidate rank and a keep fraction of the design's
        ladder, ordered rank ascending then fraction descending, so the
        first-occurrence ``argmax`` breaks an exact tie of mean inner AUROC
        toward the smaller rank and, within it, toward the fuller budget. The
        outer fold is evaluated at the selected pair; each repeat aggregates
        the rank by mode (smaller on ties) and the fraction by mode (fuller on
        ties) and refits a sparse model at that pair. The design's feature
        groups must cover the columns of ``X`` (a joint design without groups
        is completed with one group); otherwise a ``ValueError`` is raised
        before any fold is fitted. A ladder of ``[1.0]`` reproduces the run
        without sparsity exactly (the full budget is ``PLSRegression``).
        Default: None (ordinary PLS-DA; byte-identical output, no new column).

    Returns
    -------
    dict
        With two keys:

        - ``"table"``: pd.DataFrame with one row per repeat and four columns —
          ``"rep"`` (int), ``"LV"`` (int, modal across K outer folds with
          parsimony tie-break), ``"AUROC"`` (float, mean across K outer folds),
          ``"AUROC_std"`` (float, sample std across K outer folds; NaN if K < 2).
        - ``"models"``: list of length ``n_repeats``. Each entry is a
          PLSRegression refit on the full input (X, one-hot(y)) with the
          corresponding row's modal n_LV.

        With ``sparsity`` given, the table gains a ``"keep_fraction"`` column
        after ``"LV"`` (float, the repeat's modal fraction) and every model is
        a ``SparsePLSDA`` at the row's rank and fraction.

        With ``nuisance`` given, a third key ``"nuisance_min_training_df"``
        holds the smallest residual degrees of freedom of any training-set
        residualization fit.
    """
    _X_arr = np.asarray(X, dtype=float)
    _y_arr = np.asarray(y)
    _n_x = _X_arr.shape[0]
    _n_y = _y_arr.shape[0]
    if _n_x != _n_y:
        raise ValueError(
            f"X has {_n_x} rows but y has {_n_y} rows — number of rows must match."
        )
    _n_classes = len(np.unique(_y_arr))
    if _n_classes < 2:
        raise ValueError(
            f"y has {_n_classes} unique class(es); at least 2 are required."
        )
    if max_components > _X_arr.shape[1]:
        raise ValueError(
            f"max_components={max_components} exceeds the number of features in X "
            f"({_X_arr.shape[1]}); reduce max_components."
        )
    try:
        floor_ok = int(min_components) == min_components and 1 <= min_components < max_components
    except (TypeError, ValueError):
        floor_ok = False
    if not floor_ok:
        raise ValueError(
            f"min_components={min_components!r} must be an integer with "
            f"1 <= min_components < max_components={max_components}; the candidates are "
            "min_components..max_components-1."
        )
    min_components = int(min_components)
    design: SparsityDesign | None = None
    if sparsity is not None:
        if not isinstance(sparsity, SparsityDesign):
            raise ValueError(f"sparsity must be a SparsityDesign or None, got {type(sparsity).__name__}.")
        design = sparsity.resolve(_X_arr.shape[1])
    if not np.all(np.isfinite(_X_arr)):
        raise ValueError("X contains NaN or Inf values.")
    if nuisance is not None and nuisance.n_samples != _n_x:
        raise ValueError(f"X has {_n_x} rows but the nuisance design has {nuisance.n_samples}.")
    folds_on: Union[pd.DataFrame, pd.Series] = y
    if strata is not None:
        folds_on = pd.Series(np.asarray(strata))
        if folds_on.shape[0] != _n_x:
            raise ValueError(f"X has {_n_x} rows but strata has {folds_on.shape[0]}.")
    encoder = OneHotEncoder(sparse_output=False)
    yd_arr = encoder.fit_transform(np.array(y).reshape(-1, 1))
    yd = pd.DataFrame(yd_arr)
    cv2 = RepeatedStratifiedKFold(
        n_splits=cv2_splits, n_repeats=n_repeats, random_state=random_state
    )
    cv1 = StratifiedKFold(n_splits=cv1_splits)

    # Candidates are (rank, keep fraction) pairs, rank ascending then fraction
    # fullest first; without sparsity the fraction is None (ordinary PLS).
    fractions: tuple[float | None, ...] = (None,) if design is None else design.keep_fractions
    ranks = list(range(min_components, max_components))
    candidates: list[tuple[int, float | None]] = [(n_lv, fraction) for n_lv in ranks for fraction in fractions]
    n_candidates = len(candidates)

    rep_means: list[float] = []
    rep_stds: list[float] = []
    rep_lvs: list[int] = []
    rep_fractions: list[float] = []

    outer_aurocs: list[float] = []
    outer_n_lv: list[int] = []
    outer_fractions: list[float] = []
    fold_in_repeat = 0
    training_dfs: list[int] = []
    auroc = partial(_candidate_auroc, scale=scale, sparsity=design)

    cv2_iter = tqdm(
        cv2.split(X, folds_on),
        total=cv2_splits * n_repeats,
        desc="PLS-DA CV2",
        unit="fold",
        disable=not progress,
    )
    for rest, test in cv2_iter:
        X_rest = X.iloc[rest, :]
        X_test = X.iloc[test, :]
        folds_on_rest = folds_on.iloc[rest]
        yd_rest = yd.iloc[rest, :]
        yd_test = yd.iloc[test, :]
        outer_where = f"repeat {len(rep_lvs) + 1}, outer fold {fold_in_repeat + 1}"
        X_rest_fit, X_test_fit = X_rest, X_test
        if nuisance is not None:
            X_rest_fit, X_test_fit, rest_df = _fit_and_residualize(
                X_rest, X_test, nuisance, rest, test, outer_where
            )
            training_dfs.append(rest_df)

        # Inner CV: average AUROC across V folds for each candidate n_LV.
        inner_aurocs = np.zeros((cv1_splits, n_candidates))
        for v_idx, (train, validation) in enumerate(cv1.split(X_rest, folds_on_rest)):
            X_train = X_rest.iloc[train, :]
            yd_train = yd_rest.iloc[train, :]
            X_val = X_rest.iloc[validation, :]
            yd_val = yd_rest.iloc[validation, :]
            if nuisance is not None:
                # Coefficients from the inner training rows of the raw predictors.
                X_train, X_val, train_df = _fit_and_residualize(
                    X_train,
                    X_val,
                    nuisance,
                    rest[train],
                    rest[validation],
                    f"{outer_where}, inner fold {v_idx + 1}",
                )
                training_dfs.append(train_df)
            # The inner-loop models are scored and discarded: hand them the
            # arrays the estimator would convert the frames to, so the
            # per-column frame validation is not repeated on every fit.
            fold = (
                _fold_array(X_train),
                _fold_array(yd_train),
                _fold_array(X_val),
                _fold_array(yd_val),
            )
            if design is None:
                inner_aurocs[v_idx, :] = _single_fit_aurocs(ranks, *fold, scale=scale)
            else:
                inner_aurocs[v_idx, :] = _sparse_fold_aurocs(
                    fold, ranks=ranks, sparsity=design, scale=scale, n_jobs=n_jobs
                )

        mean_per_candidate = inner_aurocs.mean(axis=0)
        # np.argmax returns the first occurrence on ties → parsimony (the
        # smaller rank, then the fuller budget). Select by value so the floor
        # is a property of the candidate set.
        candidate_star = candidates[int(np.argmax(mean_per_candidate))]

        outer_score = float(
            auroc(candidate_star, X_rest_fit, yd_rest, X_test_fit, yd_test)
        )
        outer_aurocs.append(outer_score)
        outer_n_lv.append(candidate_star[0])
        if candidate_star[1] is not None:
            outer_fractions.append(candidate_star[1])

        fold_in_repeat += 1
        if fold_in_repeat == cv2_splits:
            mean_auroc = float(np.mean(outer_aurocs))
            std_auroc = (
                float(np.std(outer_aurocs, ddof=1))
                if len(outer_aurocs) > 1
                else float("nan")
            )
            mode_lv = _modal_int_with_parsimony(outer_n_lv)
            rep_means.append(mean_auroc)
            rep_stds.append(std_auroc)
            rep_lvs.append(mode_lv)
            if design is not None:
                rep_fractions.append(_modal_fraction_fullest(outer_fractions))
            outer_aurocs = []
            outer_n_lv = []
            outer_fractions = []
            fold_in_repeat = 0

    model_table = pd.DataFrame(
        {
            "rep": list(range(1, n_repeats + 1)),
            "LV": rep_lvs,
            "AUROC": rep_means,
            "AUROC_std": rep_stds,
        }
    )
    model_table["rep"] = model_table["rep"].astype(int)
    model_table["LV"] = model_table["LV"].astype(int)
    model_table["AUROC"] = model_table["AUROC"].astype(float)
    model_table["AUROC_std"] = model_table["AUROC_std"].astype(float)
    if design is not None:
        model_table.insert(2, "keep_fraction", np.asarray(rep_fractions, dtype=float))

    X_full = _X_arr
    if nuisance is not None:
        try:
            full_coefficients, _ = fit_nuisance_coefficients(_X_arr, nuisance)
        except ValueError as exc:
            raise ValueError(f"Nuisance residualization failed on the full input: {exc}") from exc
        X_full = residualize(_X_arr, nuisance.covariates, full_coefficients)

    best_models: list[PLSRegression] = []
    rep_pairs = zip(rep_lvs, rep_fractions) if design is not None else zip(rep_lvs, repeat(None))
    for lv, fraction in rep_pairs:
        model = _plsda_estimator(lv, scale=scale, sparsity=design, keep_fraction=fraction).fit(X_full, yd_arr)
        best_models.append(model)

    if nuisance is not None:
        return {"models": best_models, "table": model_table, "nuisance_min_training_df": min(training_dfs)}
    return {"models": best_models, "table": model_table}


def _modal_fraction_fullest(values: list[float]) -> float:
    """Return the most frequent keep fraction; ties broken by the fuller budget (larger value)."""
    if not values:
        raise ValueError("values must be non-empty")
    counts: dict[float, int] = {}
    for v in values:
        counts[v] = counts.get(v, 0) + 1
    max_count = max(counts.values())
    return max(v for v, c in counts.items() if c == max_count)


def _plsda_estimator(
    n_components: int,
    *,
    scale: bool,
    sparsity: SparsityDesign | None = None,
    keep_fraction: float | None = None,
) -> PLSRegression:
    """An unfitted PLS-DA estimator: ``PLSRegression`` or, with a sparsity design, ``SparsePLSDA``."""
    if sparsity is None:
        return PLSRegression(n_components=n_components, scale=scale, max_iter=1000)
    if keep_fraction is None:
        raise ValueError("A sparse PLS-DA estimator needs a keep fraction.")
    return sparsity.estimator(n_components, keep_fraction, scale=scale)


def _candidate_auroc(
    candidate: tuple[int, float | None],
    X_train: pd.DataFrame,
    Y_train: Union[pd.Series, pd.DataFrame],
    X_test: pd.DataFrame,
    Y_test: Union[pd.Series, pd.DataFrame],
    *,
    scale: bool,
    sparsity: SparsityDesign | None,
) -> float:
    """Held-out AUROC of one (rank, keep fraction) candidate; picklable for the parallel inner loop."""
    n_components, keep_fraction = candidate
    return _plsda_auroc(  # type: ignore[return-value]
        n_components, X_train, Y_train, X_test, Y_test, scale=scale, sparsity=sparsity, keep_fraction=keep_fraction
    )


def _fold_array(frame: Union[pd.DataFrame, np.ndarray]) -> np.ndarray:
    """The float array an inner-loop fit receives in place of its fold's frame.

    ``np.asarray(frame, dtype=float64)`` is the conversion
    ``PLSRegression.fit`` applies to a frame itself, so the estimator sees the
    same values in the same memory layout; only its per-column validation of
    the frame's dtypes is skipped.
    """
    return np.asarray(frame, dtype=np.float64)


def _single_fit_aurocs(
    ranks: Sequence[int],
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_test: np.ndarray,
    Y_test: np.ndarray,
    *,
    scale: bool,
    sparsity: SparsityDesign | None = None,
    keep_fraction: float | None = None,
) -> list[float]:
    """Held-out AUROC of every candidate rank from one fit at the largest.

    Each rank's predictions come from :func:`_leading_components` of the one
    fit and equal those of a separate fit at that rank exactly; with a
    sparsity design the fit is a ``SparsePLSDA`` at ``keep_fraction``.
    """
    model = _plsda_estimator(max(ranks), scale=scale, sparsity=sparsity, keep_fraction=keep_fraction).fit(
        X_train, Y_train
    )
    return [roc_auc_score(Y_test, _leading_components(model, rank).predict(X_test)) for rank in ranks]


def _fraction_aurocs(
    keep_fraction: float,
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_test: np.ndarray,
    Y_test: np.ndarray,
    *,
    ranks: Sequence[int],
    scale: bool,
    sparsity: SparsityDesign | None,
) -> list[float]:
    """Held-out AUROC of every candidate rank at one keep fraction; picklable for the parallel inner loop."""
    return _single_fit_aurocs(
        ranks, X_train, Y_train, X_test, Y_test, scale=scale, sparsity=sparsity, keep_fraction=keep_fraction
    )


def _sparse_fold_aurocs(
    fold: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    *,
    ranks: Sequence[int],
    sparsity: SparsityDesign,
    scale: bool,
    n_jobs: int,
) -> list[float]:
    """Held-out AUROC of every (rank, keep fraction) candidate of one inner fold, in candidate order.

    The fold ``(X_train, Y_train, X_test, Y_test)`` is fitted once per keep
    fraction of the ladder at the largest rank (:func:`_fraction_aurocs`),
    over a pool of workers when ``n_jobs`` is not 1, and the scores are laid
    out rank-major and fraction-minor (fullest first), the order the tie
    rules of :func:`plsda_doubleCV` read.
    """
    fractions = sparsity.keep_fractions
    score = partial(_fraction_aurocs, ranks=ranks, scale=scale, sparsity=sparsity)
    args = zip(fractions, *(repeat(part) for part in fold))
    per_fraction: list[list[float]]
    if n_jobs == 1:
        per_fraction = [score(*a) for a in args]
    else:
        n_workers = (multiprocessing.cpu_count() or 1) if n_jobs == -1 else max(1, n_jobs)
        with multiprocessing.Pool(processes=n_workers) as pool:
            per_fraction = pool.starmap(score, args)
    return [per_fraction[f_idx][r_idx] for r_idx in range(len(ranks)) for f_idx in range(len(fractions))]


#: Fitted attributes of ``PLSRegression`` holding one column per component.
_COMPONENT_ATTRIBUTES: tuple[str, ...] = (
    "x_weights_",
    "y_weights_",
    "_x_scores",
    "_y_scores",
    "x_loadings_",
    "y_loadings_",
)


def _leading_components(model: PLSRegression, n_components: int) -> PLSRegression:
    """The rank-``n_components`` model held in the leading components of a fitted higher-rank one.

    NIPALS extracts components in sequence and a component never depends on
    the requested rank, so a fit at rank ``k`` is, bit for bit, the first
    ``k`` columns of a fit at any higher rank (the centring and scaling
    vectors do not depend on the rank either). The leading columns are copied
    into arrays of the shape and memory layout a rank-``k`` fit allocates, and
    the rotations, coefficients and intercept are rebuilt from them with the
    post-fit expressions of ``PLSRegression.fit`` (scikit-learn 1.8, the
    expressions ``SparsePLSDA`` also mirrors), so ``predict`` and ``transform``
    give the separate fit's values exactly. A fit whose response residual
    became constant before rank ``k`` holds zero columns there, as the
    separate fit does. A ``SparsePLSDA`` (whose thresholded power iteration of
    component ``k`` reads only what components ``1 … k − 1`` deflated, with the
    same budget at every component) is cut the same way, and its ``keep_`` and
    ``support_`` are those of the rank-``k`` fit. The estimator's fitted
    centring and scaling vectors are private attributes;
    ``tests/test_plsda_single_fit.py`` and the identity fixture of
    ``plsda_doubleCV`` fail if a release changes them.
    """
    if n_components == model.n_components:
        return model
    if not 1 <= n_components < model.n_components:
        raise ValueError(f"n_components={n_components} must be between 1 and the fitted rank {model.n_components}.")
    leading = copy.copy(model)
    leading.n_components = n_components
    for name in _COMPONENT_ATTRIBUTES:
        setattr(leading, name, np.ascontiguousarray(getattr(model, name)[:, :n_components]))
    leading.n_iter_ = list(model.n_iter_[:n_components])
    leading.x_rotations_ = np.dot(
        leading.x_weights_,
        pinv(np.dot(leading.x_loadings_.T, leading.x_weights_), check_finite=False),
    )
    leading.y_rotations_ = np.dot(
        leading.y_weights_,
        pinv(np.dot(leading.y_loadings_.T, leading.y_weights_), check_finite=False),
    )
    leading.coef_ = np.dot(leading.x_rotations_, leading.y_loadings_.T)
    leading.coef_ = (leading.coef_ * leading._y_std).T / leading._x_std
    leading.intercept_ = leading._y_mean
    leading._n_features_out = leading.x_rotations_.shape[1]
    leading.x_scores_ = leading._x_scores
    leading.y_scores_ = leading._y_scores
    if hasattr(model, "keep_"):
        leading.keep_ = np.ascontiguousarray(model.keep_[:n_components])
    if hasattr(model, "support_"):
        leading.support_ = leading.x_weights_ != 0.0
    return leading


def _modal_int_with_parsimony(values: list[int]) -> int:
    """Return the most frequent integer; ties broken by smaller value."""
    if not values:
        raise ValueError("values must be non-empty")
    counts: dict[int, int] = {}
    for v in values:
        counts[v] = counts.get(v, 0) + 1
    max_count = max(counts.values())
    return min(v for v, c in counts.items() if c == max_count)


def _plsda_auroc(
    n_components: int,
    X_train: pd.DataFrame,
    Y_train: Union[pd.Series, pd.DataFrame],
    X_test: pd.DataFrame,
    Y_test: Union[pd.Series, pd.DataFrame],
    return_full: bool = False,
    *,
    scale: bool = True,
    sparsity: SparsityDesign | None = None,
    keep_fraction: float | None = None,
) -> Union[float, dict[str, Union[PLSRegression, float]]]:
    """
    Estimate a partial least squares regression and return the AUROC value
    and the model, or just the AUROC value.

    Parameters
    ----------
    n_components: int
        Number of components to use.
    X_train: pd.DataFrame
        The predictors to use for training.
    Y_train: Union[pd.Series, pd.DataFrame]
        The outcome to use for training.
    X_test: pd.DataFrame,
        The predictors to use for testing.
    Y_test: Union[pd.Series, pd.DataFrame]
        The outcomes to use for testing.
    return_full: bool
        Whether to return the model and the auroc score.
        If False, returns only the auroc score. Default: False.
    scale: bool
        Keyword-only. Whether the PLS fit rescales the predictors to unit
        variance. Default: True.
    sparsity, keep_fraction:
        Keyword-only. With a sparsity design, the model is a ``SparsePLSDA``
        at ``keep_fraction`` of the design's ladder. Default: None (ordinary
        PLS-DA).

    Returns
    -------
    auroc: Union[float,
                 dict[str,
                      Union[PLSRegression,
                            float]]]
        Return the auroc score, and optionally the regression model.
    """
    pls = _plsda_estimator(n_components, scale=scale, sparsity=sparsity, keep_fraction=keep_fraction).fit(
        X=X_train, y=Y_train
    )
    y_pred = pls.predict(X_test)
    score = roc_auc_score(Y_test, y_pred)
    if return_full:
        auroc = {"model": pls, "score": score}
    else:
        auroc = score
    return auroc


def fit_plsda_model(
    X: Union[np.ndarray, "pd.DataFrame"],
    y: Union["pd.Series", np.ndarray],
    n_components: int,
    *,
    scale: bool = True,
    sparsity: SparsityDesign | None = None,
    keep_fraction: float | None = None,
) -> PLSRegression:
    """Fit a PLS-DA model on the full dataset and return the fitted estimator.

    No cross-validation: the model is fit once on all rows with a fixed number
    of components. Use this when you need the projector itself (e.g. to call
    ``.transform()`` on new vectors), rather than just the training scores.

    Parameters
    ----------
    X:
        Feature matrix of shape (n_samples, n_features).
    y:
        Class labels of shape (n_samples,). String or numeric; one-hot encoded
        internally to match the behaviour of ``plsda_doubleCV``.
    n_components:
        Number of latent variables.
    scale:
        Whether ``PLSRegression`` rescales each feature to unit variance before
        fitting (the default). Pass ``False`` to fit in the metric ``X`` is
        already in.
    sparsity, keep_fraction:
        Keyword-only. With a sparsity design (resolved against the columns of
        ``X``), the model is a :class:`~motco.stats.sparse_pls.SparsePLSDA` at
        ``keep_fraction``. Default: None (ordinary PLS-DA).

    Returns
    -------
    PLSRegression
        Fitted estimator whose ``.transform()`` projects feature vectors onto
        the ``n_components`` latent axes.
    """
    X_arr = np.asarray(X, dtype=float)
    encoder = OneHotEncoder(sparse_output=False)
    y_enc = encoder.fit_transform(np.asarray(y).reshape(-1, 1))
    design = None if sparsity is None else sparsity.resolve(X_arr.shape[1])
    return _plsda_estimator(n_components, scale=scale, sparsity=design, keep_fraction=keep_fraction).fit(X_arr, y_enc)


def fit_plsda_transform(
    X: Union[np.ndarray, "pd.DataFrame"],
    y: Union["pd.Series", np.ndarray],
    n_components: int,
) -> np.ndarray:
    """Fit a PLS model on the full dataset and return the X score matrix.

    Parameters
    ----------
    X:
        Feature matrix of shape (n_samples, n_features).
    y:
        Class labels of shape (n_samples,). String or numeric; one-hot encoded
        internally to match the behaviour of ``plsda_doubleCV``.
    n_components:
        Number of latent variables.

    Returns
    -------
    scores : np.ndarray of shape (n_samples, n_components)
    """
    return np.asarray(fit_plsda_model(X, y, n_components).x_scores_)


def calculate_vips(
    model,
    components: Union[None, list[int]] = None,
) -> np.ndarray:
    """
    Estimates Variable Importance in Projection (VIP)
    in Partial Least Squares (PLS)

    Parameters
    ----------
    model: PLSRegression
        model generated from the PLSRegression function
    components: Union[None, list[int]]
        if not None, a list of integers indicating the components to compute
        the VIPs from. If None, all components are taken into account.
        Default None.

    Returns
    -------
    vips: np.array
        variable importance in projection for each variable
    """
    if components is not None:
        t = model.x_scores_[:, components]
        w = model.x_weights_[:, components]
        q = model.y_loadings_[:, components]
        p, h = w.shape
    else:
        w = model.x_weights_
        t = model.x_scores_
        q = model.y_loadings_
        p, h = w.shape

    vips = np.zeros((p,))
    s = np.diag(np.matmul(np.matmul(np.matmul(t.T, t), q.T), q)).reshape(h, -1)
    total_s = np.sum(s)
    for i in range(p):
        weight = np.array([(w[i, j] / np.linalg.norm(w[:, j])) ** 2 for j in range(h)])
        vips[i] = np.sqrt(p * np.matmul(s.T, weight)[0] / total_s)
    return vips
