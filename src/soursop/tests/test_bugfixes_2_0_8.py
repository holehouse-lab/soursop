"""
Regression tests for the reweighting fixes in SOURSOP 2.0.8.

``predict`` on a BME / iBME / BMECustom / COPER / iCOPER result returned
``nan`` whenever a frame with zero weight held a non-finite value, even though
the fits themselves accept non-finite values on frames with zero prior weight.

(The other 2.0.8 fixes are tested alongside the features they belong to, in
``test_incomplete_xtc.py`` and ``test_ped.py``.)
"""

import numpy as np
import pytest

from soursop.ssbme import BME, BMECustom, ExperimentalObservable, iBME
from soursop.sscoper import COPER, iCOPER

N_FRAMES = 300
N_ZERO_PRIOR_FRAMES = 7
# experimental values and uncertainties for the two synthetic observables
EXPERIMENT = np.array([23.0, 60.0])
UNCERTAINTY = np.array([1.0, 2.0])


@pytest.fixture(scope="module")
def ensemble():
    """Synthetic ensemble whose zero-prior frames carry NaN values.

    Returns
    -------
    tuple
        ``(calculated, calculated_with_nan, prior)``: the finite per-frame
        values ``(N_FRAMES, 2)``, a copy with NaN on the frames whose prior
        weight is zero, and the (unnormalised) prior.
    """
    rng = np.random.default_rng(0)
    calculated = rng.normal([24.0, 65.0], [3.0, 6.0], size=(N_FRAMES, 2))
    prior = np.ones(N_FRAMES)
    prior[:N_ZERO_PRIOR_FRAMES] = 0.0
    calculated_with_nan = calculated.copy()
    calculated_with_nan[:N_ZERO_PRIOR_FRAMES] = np.nan
    return calculated, calculated_with_nan, prior


def _observables():
    return [
        ExperimentalObservable(value, sigma)
        for value, sigma in zip(EXPERIMENT, UNCERTAINTY)
    ]


def _fit(name, calculated, prior):
    """Fit one of the reweighters and return its result object."""
    if name == "BME":
        return BME(_observables(), calculated, prior).fit(
            theta=2.0, auto_theta=False, verbose=False
        )
    if name == "BMECustom":
        return BMECustom(
            EXPERIMENT, calculated, uncertainty=UNCERTAINTY, initial_weights=prior
        ).fit(theta=1.0, verbose=False)
    if name == "COPER":
        return COPER(_observables(), calculated, prior).fit(
            chi2_limit=1.0, verbose=False
        )
    raise ValueError(name)


@pytest.mark.parametrize("name", ["BME", "BMECustom", "COPER"])
def test_predict_ignores_nan_on_zero_weight_frames(ensemble, name):
    calculated, calculated_with_nan, prior = ensemble
    result = _fit(name, calculated_with_nan, prior)
    assert result.success
    assert np.all(result.weights[:N_ZERO_PRIOR_FRAMES] == 0)

    predicted = result.predict(calculated_with_nan)
    assert np.all(np.isfinite(predicted))
    # the same weights applied to the finite copy of the data
    np.testing.assert_allclose(predicted, result.weights @ calculated, rtol=1e-12)

    # a 1D observable takes the same path
    predicted_1d = result.predict(calculated_with_nan[:, 0])
    np.testing.assert_allclose(predicted_1d, [predicted[0]], rtol=1e-12)


@pytest.mark.parametrize("name", ["BME", "BMECustom", "COPER"])
def test_fit_is_unaffected_by_values_on_zero_prior_frames(ensemble, name):
    calculated, calculated_with_nan, prior = ensemble
    with_nan = _fit(name, calculated_with_nan, prior)
    finite = _fit(name, calculated, prior)
    np.testing.assert_allclose(with_nan.weights, finite.weights, rtol=1e-8, atol=1e-12)


def test_iterative_reweighters_predict_with_nan_on_zero_prior_frames(ensemble):
    # four observables on a common scale, so the scale/offset fit is
    # over-determined
    rng = np.random.default_rng(1)
    calculated = rng.normal([10.0, 20.0, 30.0, 40.0], 2.0, size=(N_FRAMES, 4))
    observables = [
        ExperimentalObservable(value, 1.0) for value in (21.0, 40.5, 61.0, 80.5)
    ]
    _, _, prior = ensemble
    calculated_with_nan = calculated.copy()
    calculated_with_nan[:N_ZERO_PRIOR_FRAMES] = np.nan

    for result in (
        iBME(observables, calculated_with_nan, prior).fit(theta=1.0, verbose=False),
        iCOPER(observables, calculated_with_nan, prior).fit(
            chi2_limit=1.0, verbose=False
        ),
    ):
        predicted = result.predict(calculated_with_nan)
        assert np.all(np.isfinite(predicted))
        np.testing.assert_allclose(predicted, result.weights @ calculated, rtol=1e-12)


@pytest.mark.parametrize("name", ["BME", "BMECustom", "COPER"])
def test_predict_unchanged_when_every_frame_has_weight(ensemble, name):
    calculated, _, _ = ensemble
    result = _fit(name, calculated, None)
    assert np.all(result.weights > 0)
    expected = np.sum(result.weights[:, np.newaxis] * calculated, axis=0)
    np.testing.assert_array_equal(result.predict(calculated), expected)


@pytest.mark.parametrize("name", ["BME", "BMECustom", "COPER"])
def test_nan_on_a_weighted_frame_still_propagates(ensemble, name):
    # only zero-weight frames are skipped: a NaN that carries weight must
    # still show up in the prediction rather than being dropped silently
    calculated, _, _ = ensemble
    result = _fit(name, calculated, None)
    other = calculated.copy()
    other[10, 0] = np.nan
    predicted = result.predict(other)
    assert np.isnan(predicted[0]) and np.isfinite(predicted[1])
