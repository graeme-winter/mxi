"""mxeq crossing: the error model's calibration by resolution and crossing
time (Graeme's beam-noise hypothesis, 28 November), on planted data."""

import numpy as np

from mxeq import crossing


def _planted(beam_noise: bool, seed: int = 5):
    """Reflections measured six times each, every observation with its own
    crossing time T; the true variance counting plus (b I)^2, b falling as
    T^-1/2 where beam_noise, else constant -- the sigmas given always the
    constant-b model's."""
    rng = np.random.default_rng(seed)
    n_refl, n_obs = 6000, 6
    true = rng.exponential(2000.0, n_refl) + 200.0
    d = np.repeat(rng.uniform(1.5, 20.0, n_refl), n_obs)
    keys = np.repeat(np.arange(n_refl), n_obs)
    x_true = np.repeat(true, n_obs)
    t = rng.uniform(1.0, 4.0, x_true.size)
    b0 = 0.08
    b_true = b0 * np.sqrt(1.0 / t) if beam_noise else np.full(t.size, b0 * 0.6)
    var_true = x_true + (b_true * x_true) ** 2
    x = x_true + rng.normal(0.0, np.sqrt(var_true))
    # The model's sigma: one b for all, the mean of the true one.
    b_model = float(np.sqrt(np.mean(b_true**2)))
    s = np.sqrt(x_true + (b_model * x_true) ** 2)
    return keys, x, s, d, t


def test_right_sigmas_give_a_spread_of_one():
    keys, x, s, d, t = _planted(beam_noise=False)
    r = crossing.analyse_arrays(keys, x, s, d, t, shells=2, bins=4, strong=10.0)
    sdf = [c.sdf for c in r.cells]
    assert all(0.93 < v < 1.07 for v in sdf), sdf
    assert abs(r.slope_strong) < 0.08, r.slope_strong


def test_beam_noise_averaging_out_gives_a_negative_slope():
    keys, x, s, d, t = _planted(beam_noise=True)
    r = crossing.analyse_arrays(keys, x, s, d, t, shells=2, bins=4, strong=10.0)
    # One b for all: too large for the slow crossings, too small for the fast.
    assert r.slope_strong < -0.2, r.slope_strong
    first = [c for c in r.cells if c.shell == 0]
    assert first[0].sdf_strong > 1.05 and first[-1].sdf_strong < 0.95, [
        c.sdf_strong for c in first
    ]


def test_a_reflection_measured_once_has_no_deviation():
    keys = np.array([0, 1, 1])
    x = np.array([10.0, 20.0, 22.0])
    s = np.array([1.0, 1.0, 1.0])
    delta = crossing.deviations(keys, x, s)
    assert np.isnan(delta[0])
    # Two of one reflection: each against the other, sigma sqrt(2).
    assert np.allclose(delta[1:], [-2.0 / np.sqrt(2.0), 2.0 / np.sqrt(2.0)])


def test_a_bias_near_the_axis_is_reported_as_a_bias_not_only_scatter():
    # Graeme's case 3 and insulin (29 November): near the axis the strong sit
    # above their equivalents -- a correction's error, not noise.
    rng = np.random.default_rng(5)
    n_unique, per = 400, 8
    truth = rng.uniform(5000, 20000, n_unique)
    keys = np.repeat(np.arange(n_unique), per)
    t = np.tile(np.linspace(1.0, 3.0, per), n_unique)
    x = truth[keys] * (1.0 + np.where(t > 2.5, 0.05, 0.0))
    s = 0.01 * x
    x = x + rng.normal(0.0, 1.0, x.size) * s
    frac = crossing.fractional_deviations(keys, x, s)
    near, far = t > 2.5, t < 2.0
    # Two of each eight carry the bias, and lift the others' mean too: the
    # unbiased read about -1.4 per cent, the biased about +4.3 -- the
    # contrast, about 5.7, is what shows.
    contrast = np.median(frac[near]) - np.median(frac[far])
    assert 0.045 < contrast < 0.07
    assert np.median(frac[far]) < 0 < np.median(frac[near])
    r = crossing.analyse_arrays(keys, x, s, np.full(x.size, 3.0), t, None, 1, 4, 10.0)
    assert r.cells[-1].bias_strong - r.cells[0].bias_strong > 0.04
