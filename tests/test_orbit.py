"""Test 1: the orbit and frequency predictions against analytic solutions.

These test one specific part of the code (chunksift.orbit) in isolation.
If PRESTO's Python package and Ransom's par files are available (on
nimrod), the predictions are also compared with presto.binary_psr.
"""

import glob
import math
import os

import numpy as np
import pytest

from chunksift import orbit
from chunksift.parfile import read_parfile

DAY = 86400.0


def _par(**kw):
    p = {"F0": 300.0, "F1": 0.0, "F2": 0.0, "PEPOCH": 55000.0, "DM": 238.0,
         "BINARY": "DD", "PB": 0.5, "A1": 1.5, "ECC": 0.0, "OM": 30.0,
         "T0": 55000.1, "OMDOT": 0.0, "PBDOT": 0.0}
    p.update(kw)
    return p


@pytest.mark.parametrize("e", [0.0, 0.1, 0.5, 0.9, 0.99])
def test_kepler_solver_residual(e):
    M = np.linspace(-10, 10, 5001)
    E = orbit.solve_kepler(M, e)
    resid = (E - e * np.sin(E)) - np.mod(M, 2 * np.pi)
    assert np.max(np.abs(resid)) < 1e-12


def test_circular_delay_is_a_sine():
    p = _par()
    t = p["T0"] + np.linspace(0, 3, 1000)
    M = 2 * np.pi * (t - p["T0"]) / p["PB"]
    expected = p["A1"] * np.sin(M + math.radians(p["OM"]))
    assert np.allclose(orbit.roemer_delay(p, t), expected, atol=1e-12)


@pytest.mark.parametrize("e", [0.0, 0.3, 0.7])
def test_velocity_is_derivative_of_delay(e):
    p = _par(ECC=e)
    t = p["T0"] + np.linspace(0, 1, 400)
    # h = 1 s balances the h^2 truncation error against the ~1 us
    # resolution of float MJDs; together they limit agreement to ~1e-7.
    h = 1.0
    num = (orbit.roemer_delay(p, t + h / DAY) - orbit.roemer_delay(p, t - h / DAY)) / (2 * h)
    v = orbit.los_velocity(p, t)
    assert np.max(np.abs(v - num)) < 1e-6 * np.max(np.abs(v))


def test_circular_fdot_matches_analytic():
    p = _par()
    t = p["T0"] + np.linspace(0, 1, 200)
    n = 2 * np.pi / (p["PB"] * DAY)
    phi = 2 * np.pi * (t - p["T0"]) / p["PB"] + math.radians(p["OM"])
    beta = p["A1"] * n * np.cos(phi)
    # f = F0 / (1 + beta)  ->  fdot = F0 * x n^2 sin(phi) / (1 + beta)^2
    fdot = p["F0"] * p["A1"] * n ** 2 * np.sin(phi) / (1 + beta) ** 2
    assert np.allclose(orbit.observed_frequency(p, t), p["F0"] / (1 + beta), rtol=1e-12)
    assert np.allclose(orbit.observed_fdot(p, t), fdot, rtol=1e-5, atol=1e-12)


def test_frequency_range_circular():
    p = _par()
    n = 2 * np.pi / (p["PB"] * DAY)
    fmin, fmax = orbit.frequency_range(p, p["T0"], n=20000)
    assert fmin == pytest.approx(p["F0"] / (1 + p["A1"] * n), rel=1e-7)
    assert fmax == pytest.approx(p["F0"] / (1 - p["A1"] * n), rel=1e-7)


def test_ell1_equals_dd(tmp_path):
    """An ELL1 par file must give the same orbit as the equivalent DD one."""
    e, om, pb, t0 = 1e-4, 75.0, 0.4, 55000.3
    tasc = t0 - pb * om / 360.0
    eps1, eps2 = e * math.sin(math.radians(om)), e * math.cos(math.radians(om))
    ell1 = tmp_path / "ell1.par"
    ell1.write_text(f"PSRJ J0000+0000\nF0 300.0 1\nPEPOCH 55000\nDM 238\n"
                    f"BINARY ELL1\nPB {pb}\nA1 1.2\nTASC {tasc!r}\n"
                    f"EPS1 {eps1!r}\nEPS2 {eps2!r}\n")
    par = read_parfile(str(ell1))
    dd = _par(PB=pb, A1=1.2, ECC=e, OM=om, T0=t0)
    t = t0 + np.linspace(0, 2, 300)
    assert np.allclose(orbit.roemer_delay(par, t), orbit.roemer_delay(dd, t), atol=1e-12)


def test_btx_fb0_equals_pb():
    """BTX gives the orbit as FB0 (Hz); it must equal the PB form."""
    pb = 0.25
    a = _par(PB=pb)
    b = _par()
    del b["PB"]
    b["FB0"] = 1.0 / (pb * DAY)
    t = a["T0"] + np.linspace(0, 1, 100)
    assert np.allclose(orbit.observed_frequency(a, t), orbit.observed_frequency(b, t), rtol=1e-13)


# ---------------------------------------------------------------------------
# Comparison with PRESTO (runs only where PRESTO and the par files exist)
# ---------------------------------------------------------------------------

PAR_DIR = os.environ.get("CHUNKSIFT_PARDIR", "/users/sransom/timing/Ter5")


@pytest.mark.skipif(not glob.glob(os.path.join(PAR_DIR, "*.par")),
                    reason="Terzan 5 par files not available here")
def test_against_presto_binary_psr():
    bp = pytest.importorskip("presto.binary_psr")
    compared = 0
    for path in sorted(glob.glob(os.path.join(PAR_DIR, "*.par"))):
        par = read_parfile(path)
        if "BINARY" not in par:
            continue
        try:
            psr = bp.binary_psr(path)
            pb = par["PB"] if "PB" in par else 1 / par["FB0"] / DAY
            t = par["T0"] + np.linspace(0, pb, 50)
            p_presto = np.asarray(psr.doppler_period(t), dtype=float)
        except Exception:          # model PRESTO does not handle
            continue
        # Compare only the orbital Doppler factor (1 + beta).
        ratio_presto = p_presto / p_presto.mean()
        ours = 1.0 + orbit.los_velocity(par, t)
        ratio_ours = ours / ours.mean()
        amp = np.max(np.abs(ratio_ours - 1.0))
        # Agree to 1% of the Doppler amplitude (sign errors would fail badly).
        assert np.allclose(ratio_presto, ratio_ours, atol=0.01 * amp + 1e-12), \
            os.path.basename(path)
        compared += 1
    if compared == 0:
        pytest.skip("presto.binary_psr could not read any of the par files")
