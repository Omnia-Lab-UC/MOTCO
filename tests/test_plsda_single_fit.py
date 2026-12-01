"""One fit per inner fold and array inputs in ``plsda_doubleCV`` (feature-count-axis, design D6a/D6b).

The dense inner loop fits each fold once at the largest candidate rank and
scores every candidate from that fit's leading components, on the arrays the
estimator would convert the fold's frames to. Every output must equal the
route it replaces: one fit per candidate on the fold's frames, which the
``reference_route`` fixture restores by patching the two helpers back.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest
from sklearn.cross_decomposition import PLSRegression
from sklearn.utils import check_array

from motco.stats import pls
from motco.stats.pls import NuisanceDesign, plsda_doubleCV, residualize
from motco.stats.sparse_pls import SparsePLSDA, SparsityDesign

# ── The leading components of one fit are the separate fits ────────────────


def _one_hot(labels: np.ndarray) -> np.ndarray:
    levels = np.unique(labels)
    return (labels[:, None] == levels[None, :]).astype(float)


def _fold(n_train: int, n_test: int, p: int, n_classes: int, seed: int) -> tuple[np.ndarray, ...]:
    rng = np.random.default_rng(seed)
    labels = np.arange(n_train + n_test) % n_classes
    shift = labels[:, None] * np.linspace(0.0, 1.0, p)[None, :]
    X = rng.standard_normal((n_train + n_test, p)) + shift
    Y = _one_hot(labels)
    # Fortran order, as a fold frame converts.
    X = np.asfortranarray(X)
    return X[:n_train], Y[:n_train], X[n_train:], Y[n_train:]


def _assert_leading_equal_separate(X_train, Y_train, X_test, *, largest: int, scale: bool) -> None:
    full = PLSRegression(n_components=largest, scale=scale, max_iter=1000).fit(X_train, Y_train)
    for rank in range(1, largest + 1):
        separate = PLSRegression(n_components=rank, scale=scale, max_iter=1000).fit(X_train, Y_train)
        leading = pls._leading_components(full, rank)
        assert np.array_equal(leading.predict(X_test), separate.predict(X_test)), rank
        assert np.array_equal(leading.transform(X_test), separate.transform(X_test)), rank
        for name in ("x_rotations_", "y_rotations_", "coef_", "intercept_", "x_scores_", "y_loadings_"):
            assert np.array_equal(getattr(leading, name), getattr(separate, name)), (rank, name)
        assert leading.n_components == rank


@pytest.mark.parametrize("scale", [True, False])
@pytest.mark.parametrize("n_classes", [2, 3, 4])
@pytest.mark.parametrize("n_train, p", [(60, 12), (24, 80)], ids=["more_samples", "more_features"])
def test_leading_components_equal_a_separate_fit(scale: bool, n_classes: int, n_train: int, p: int) -> None:
    X_train, Y_train, X_test, _ = _fold(n_train, 15, p, n_classes, seed=n_classes * 101 + p)
    _assert_leading_equal_separate(X_train, Y_train, X_test, largest=10, scale=scale)


@pytest.mark.parametrize("scale", [True, False])
def test_leading_components_equal_a_separate_fit_after_a_constant_response_residual(scale: bool) -> None:
    rng = np.random.default_rng(0)
    X = rng.standard_normal((6, 10))
    Y = _one_hot(np.repeat([0, 1], 3))
    X_test = rng.standard_normal((4, 10))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        full = PLSRegression(n_components=6, scale=scale, max_iter=1000).fit(X, Y)
    assert any("y residual is constant at iteration 5" in str(w.message) for w in caught)
    assert len(full.n_iter_) == 5
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        _assert_leading_equal_separate(X, Y, X_test, largest=6, scale=scale)


def test_leading_components_rejects_a_rank_above_the_fit() -> None:
    X_train, Y_train, _, _ = _fold(30, 5, 8, 2, seed=1)
    model = PLSRegression(n_components=3).fit(X_train, Y_train)
    assert pls._leading_components(model, 3) is model
    with pytest.raises(ValueError, match="fitted rank 3"):
        pls._leading_components(model, 4)


# ── Arrays in the inner loop ───────────────────────────────────────────────


def _frames(seed: int = 3, n: int = 36, p: int = 9) -> tuple[pd.DataFrame, pd.Series]:
    rng = np.random.default_rng(seed)
    labels = np.repeat(["Low", "Mid", "High"], n // 3)
    shift = np.repeat([0.0, 0.8, 1.6], n // 3)[:, None]
    X = pd.DataFrame(rng.standard_normal((n, p)) + shift * np.linspace(0, 1, p), columns=[f"f{i}" for i in range(p)])
    return X, pd.Series(labels)


def _nuisance(n: int = 36, seed: int = 5) -> NuisanceDesign:
    rng = np.random.default_rng(seed)
    stages = np.repeat([0, 1, 2], n // 3)
    conditioning = np.column_stack([(stages == level).astype(float) for level in (1, 2)])
    covariate = stages + rng.normal(scale=0.8, size=n)
    return NuisanceDesign(conditioning, covariate[:, None], ("stage[1]", "stage[2]"), ("z",))


def _conversion(data) -> np.ndarray:
    """The array ``PLSRegression.fit`` works on after validating its input."""
    return check_array(data, dtype=np.float64, copy=True, force_writeable=True, ensure_min_samples=2)


@pytest.mark.parametrize("source", ["iloc", "residualized"])
def test_fold_array_has_the_values_and_layout_of_the_frame_conversion(source: str) -> None:
    X, _ = _frames()
    rows = np.array([0, 3, 4, 8, 11, 15, 20, 21, 30, 35])
    frame = X.iloc[rows, :]
    if source == "residualized":
        design = _nuisance()
        coefficients, _ = pls.fit_nuisance_coefficients(frame, design.rows(rows))
        frame = residualize(frame, design.covariates[rows], coefficients)
    from_frame = _conversion(frame)
    from_array = _conversion(pls._fold_array(frame))
    assert np.array_equal(from_array, from_frame)
    assert from_array.dtype == from_frame.dtype
    assert from_array.flags.c_contiguous == from_frame.flags.c_contiguous
    assert from_array.flags.f_contiguous == from_frame.flags.f_contiguous


class _Recorder:
    """Patches ``fit`` and ``predict`` of an estimator class to record their inputs."""

    def __init__(self, monkeypatch: pytest.MonkeyPatch, cls: type) -> None:
        self.fits: list[tuple[type, tuple[int, ...], int]] = []
        self.predictions: list[type] = []
        original_fit, original_predict = cls.fit, cls.predict
        recorder = self

        def fit(self, X, y):
            # SparsePLSDA at the full budget calls PLSRegression.fit: record the outermost call only.
            if getattr(self, "_recording", False):
                return original_fit(self, X, y)
            recorder.fits.append((type(X), np.shape(X), self.n_components))
            self._recording = True
            try:
                return original_fit(self, X, y)
            finally:
                self._recording = False

        def predict(self, X, copy=True):
            recorder.predictions.append(type(X))
            return original_predict(self, X, copy=copy)

        monkeypatch.setattr(cls, "fit", fit)
        monkeypatch.setattr(cls, "predict", predict)


REPEATS, OUTER, INNER, LARGEST = 2, 3, 2, 4


def _run(X: pd.DataFrame, y: pd.Series, **options) -> dict:
    return plsda_doubleCV(
        X,
        y,
        cv1_splits=INNER,
        cv2_splits=OUTER,
        n_repeats=REPEATS,
        max_components=LARGEST + 1,
        random_state=11,
        progress=False,
        **options,
    )


def test_dense_inner_loop_fits_each_fold_once_on_arrays(monkeypatch: pytest.MonkeyPatch) -> None:
    X, y = _frames()
    recorder = _Recorder(monkeypatch, PLSRegression)
    _run(X, y)
    inner = [fit for fit in recorder.fits if fit[1][0] < len(X) and fit[0] is np.ndarray]
    outer = [fit for fit in recorder.fits if fit[0] is pd.DataFrame]
    refits = [fit for fit in recorder.fits if fit[1][0] == len(X)]
    assert len(inner) == REPEATS * OUTER * INNER
    assert {fit[2] for fit in inner} == {LARGEST}
    assert len(outer) == REPEATS * OUTER
    assert len(refits) == REPEATS
    assert len(recorder.fits) == len(inner) + len(outer) + len(refits)
    # Every inner prediction is on an array (one per candidate); the outer scores keep their frames.
    assert recorder.predictions.count(np.ndarray) == REPEATS * OUTER * INNER * LARGEST
    assert recorder.predictions.count(pd.DataFrame) == REPEATS * OUTER


def test_sparse_inner_loop_fits_every_candidate_on_arrays(monkeypatch: pytest.MonkeyPatch) -> None:
    X, y = _frames()
    recorder = _Recorder(monkeypatch, SparsePLSDA)
    ladder = (1.0, 0.5)
    _run(X, y, sparsity=SparsityDesign("joint", keep_fractions=ladder))
    inner = [fit for fit in recorder.fits if fit[1][0] < len(X) and fit[0] is np.ndarray]
    assert len(inner) == REPEATS * OUTER * INNER * LARGEST * len(ladder)
    assert sum(fit[0] is pd.DataFrame for fit in recorder.fits) == REPEATS * OUTER
    assert recorder.predictions.count(np.ndarray) == len(inner)


def test_dense_path_starts_no_pool(monkeypatch: pytest.MonkeyPatch) -> None:
    def no_pool(*args, **kwargs):
        raise AssertionError("the dense inner loop must not start a pool")

    monkeypatch.setattr(pls.multiprocessing, "Pool", no_pool)
    X, y = _frames()
    _run(X, y, n_jobs=2)


# ── Outputs equal the route they replace ───────────────────────────────────


@pytest.fixture
def reference_route(monkeypatch: pytest.MonkeyPatch):
    """Restore the replaced route: frames in the inner loop and one fit per candidate."""

    def per_candidate(ranks, X_train, Y_train, X_test, Y_test, *, scale):
        return [pls._plsda_auroc(rank, X_train, Y_train, X_test, Y_test, scale=scale) for rank in ranks]

    def run(X: pd.DataFrame, y: pd.Series, **options) -> dict:
        with monkeypatch.context() as patch:
            patch.setattr(pls, "_fold_array", lambda frame: frame)
            patch.setattr(pls, "_single_fit_aurocs", per_candidate)
            return _run(X, y, **options)

    return run


def _assert_same_result(actual: dict, expected: dict) -> None:
    pd.testing.assert_frame_equal(actual["table"], expected["table"], check_exact=True)
    assert sorted(actual) == sorted(expected)
    for key in set(actual) - {"table", "models"}:
        assert actual[key] == expected[key], key
    assert len(actual["models"]) == len(expected["models"])
    for got, want in zip(actual["models"], expected["models"], strict=True):
        assert type(got) is type(want)
        assert got.n_components == want.n_components
        for name in ("x_scores_", "x_rotations_", "x_weights_", "x_loadings_", "y_loadings_", "coef_", "intercept_"):
            assert np.array_equal(getattr(got, name), getattr(want, name)), name
        assert hasattr(got, "feature_names_in_") == hasattr(want, "feature_names_in_")
        if hasattr(want, "feature_names_in_"):
            assert np.array_equal(got.feature_names_in_, want.feature_names_in_)


def _options(name: str) -> dict:
    if name == "scale_false":
        return {"scale": False}
    if name == "nuisance":
        return {"nuisance": _nuisance(), "strata": np.repeat(["s0", "s1", "s2"], 12)}
    if name == "strata":
        return {"strata": np.tile(["a", "b", "c"], 12)}
    if name == "min_components":
        return {"min_components": 2}
    if name == "sparse_full_budget":
        return {"sparsity": SparsityDesign("joint", keep_fractions=(1.0,))}
    return {}


@pytest.mark.parametrize(
    "name", ["defaults", "scale_false", "nuisance", "strata", "min_components", "sparse_full_budget"]
)
def test_outputs_equal_the_per_candidate_route(name: str, reference_route) -> None:
    X, y = _frames()
    _assert_same_result(_run(X, y, **_options(name)), reference_route(X, y, **_options(name)))


def test_sparse_full_budget_equals_the_dense_single_fit() -> None:
    X, y = _frames()
    dense = _run(X, y)
    sparse = _run(X, y, sparsity=SparsityDesign("joint", keep_fractions=(1.0,)))
    pd.testing.assert_frame_equal(sparse["table"].drop(columns="keep_fraction"), dense["table"], check_exact=True)
    for got, want in zip(sparse["models"], dense["models"], strict=True):
        assert np.array_equal(got.x_rotations_, want.x_rotations_)


def test_a_largest_rank_an_inner_fold_cannot_fit_raises() -> None:
    rng = np.random.default_rng(7)
    X = pd.DataFrame(rng.standard_normal((12, 12)), columns=[f"f{i}" for i in range(12)])
    y = pd.Series(np.repeat(["A", "B"], 6))
    # Inner training folds hold 4 rows, so rank 7 cannot be fitted.
    with pytest.raises(ValueError, match="upper bound"):
        plsda_doubleCV(X, y, cv1_splits=2, cv2_splits=3, n_repeats=1, max_components=8, progress=False)
