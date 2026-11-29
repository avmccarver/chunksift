"""Predicting a pulsar's observed spin frequency and its derivative.

For a binary pulsar the observed (barycentric) spin frequency is Doppler
shifted by the pulsar's line-of-sight velocity in its orbit:

    f_obs(t) = f_spin(t) / (1 + beta(t)),     beta = d(Roemer delay)/dt

The Roemer delay of a Keplerian orbit is (Blandford & Teukolsky 1976)

    Delta = x [ (cos E - e) sin(omega) + sqrt(1 - e^2) sin(E) cos(omega) ]

where x = a1 sin(i)/c (lt-s), e the eccentricity, omega the longitude of
periastron and E the eccentric anomaly, found from the mean anomaly M by
solving Kepler's equation M = E - e sin E (Newton-Raphson root finding).

Relativistic and Shapiro terms change the Doppler shift by far less than
the search resolution over a few-hour chunk, so all of the par-file binary
models (BT, BTX, DD, DDGR, ELL1, ELL1H) are treated with this Keplerian
orbit; the ELL1-type parameters are converted to (e, omega, T0) when the
par file is read.
"""

from __future__ import annotations

import numpy as np

SECPERDAY = 86400.0
DAYSPERYEAR = 365.25


def solve_kepler(M, e, tol: float = 1e-14, maxiter: int = 50):
    """Solve M = E - e sin(E) for E (radians), elementwise, by Newton's method.

    Converges quadratically; the starting guess E0 = M + e sin(M) (or pi
    for very eccentric orbits) keeps it stable for 0 <= e < 1.
    """
    M = np.asarray(M, dtype=float)
    if not 0.0 <= e < 1.0:
        raise ValueError(f"eccentricity must be in [0, 1), got {e}")
    M = np.mod(M, 2.0 * np.pi)
    E = M + e * np.sin(M) if e < 0.8 else np.full_like(M, np.pi)
    for _ in range(maxiter):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E = E - dE
        if np.all(np.abs(dE) < tol):
            break
    else:
        raise RuntimeError("Kepler's equation did not converge")
    return E


def is_binary(par: dict) -> bool:
    return "BINARY" in par


def _orbital_phase(par: dict, t_mjd):
    """Orbital phase in cycles since T0, and the orbital frequency (Hz)."""
    dt = (np.asarray(t_mjd, dtype=float) - par["T0"]) * SECPERDAY
    if "FB0" in par:
        fb0, fb1, fb2 = par["FB0"], par.get("FB1", 0.0), par.get("FB2", 0.0)
        phase = fb0 * dt + fb1 * dt ** 2 / 2.0 + fb2 * dt ** 3 / 6.0
        forb = fb0 + fb1 * dt + fb2 * dt ** 2 / 2.0
    else:
        pb = par["PB"] * SECPERDAY
        pbdot = par.get("PBDOT", 0.0)
        u = dt / pb
        phase = u - 0.5 * pbdot * u ** 2
        forb = (1.0 - pbdot * u) / pb
    return phase, forb


def _elements(par: dict, t_mjd):
    """x (lt-s), e, omega (rad), E (rad) and dE/dt (rad/s) at t_mjd."""
    t = np.asarray(t_mjd, dtype=float)
    phase, forb = _orbital_phase(par, t)
    e = par.get("ECC", 0.0)
    M = 2.0 * np.pi * phase
    E = solve_kepler(M, e)
    years = (t - par["T0"]) / DAYSPERYEAR
    omega = np.radians(par.get("OM", 0.0) + par.get("OMDOT", 0.0) * years)
    xdot = par.get("XDOT", par.get("A1DOT", 0.0))
    if abs(xdot) > 1e-7:          # TEMPO convention, units of 1e-12
        xdot *= 1e-12
    x = par["A1"] + xdot * (t - par["T0"]) * SECPERDAY
    Edot = 2.0 * np.pi * forb / (1.0 - e * np.cos(E))
    return x, e, omega, E, Edot


def roemer_delay(par: dict, t_mjd):
    """Roemer delay (s) across the orbit at barycentric MJD t_mjd."""
    if not is_binary(par):
        return np.zeros_like(np.asarray(t_mjd, dtype=float))
    x, e, om, E, _ = _elements(par, t_mjd)
    return x * ((np.cos(E) - e) * np.sin(om) + np.sqrt(1 - e * e) * np.sin(E) * np.cos(om))


def los_velocity(par: dict, t_mjd):
    """Line-of-sight velocity in units of c (positive = moving away)."""
    if not is_binary(par):
        return np.zeros_like(np.asarray(t_mjd, dtype=float))
    x, e, om, E, Edot = _elements(par, t_mjd)
    return x * Edot * (-np.sin(E) * np.sin(om) + np.sqrt(1 - e * e) * np.cos(E) * np.cos(om))


def spin_frequency(par: dict, t_mjd):
    """Intrinsic (pulsar-frame) spin frequency from F0, F1, F2 at PEPOCH."""
    dt = (np.asarray(t_mjd, dtype=float) - par["PEPOCH"]) * SECPERDAY
    return par["F0"] + par.get("F1", 0.0) * dt + par.get("F2", 0.0) * dt ** 2 / 2.0


def observed_frequency(par: dict, t_mjd):
    """Barycentric spin frequency including the orbital Doppler shift (Hz)."""
    return spin_frequency(par, t_mjd) / (1.0 + los_velocity(par, t_mjd))


def observed_fdot(par: dict, t_mjd, h: float | None = None):
    """d f_obs / dt (Hz/s) by a central difference with step h seconds."""
    t = np.asarray(t_mjd, dtype=float)
    if h is None:
        h = 10.0
        if is_binary(par):
            pb_s = (1.0 / par["FB0"]) if "FB0" in par else par["PB"] * SECPERDAY
            h = min(h, pb_s / 2000.0)
    dt_day = h / SECPERDAY
    return (observed_frequency(par, t + dt_day) - observed_frequency(par, t - dt_day)) / (2 * h)


def frequency_range(par: dict, t_mjd: float, n: int = 2000):
    """Minimum and maximum observed spin frequency over one orbit near t_mjd.

    This is the same kind of range binary_info.py prints, and is used as a
    cross-check of the exact predictions.
    """
    if not is_binary(par):
        f = float(spin_frequency(par, t_mjd))
        return f, f
    pb_days = (1.0 / par["FB0"] / SECPERDAY) if "FB0" in par else par["PB"]
    t = t_mjd + np.linspace(0.0, pb_days, n, endpoint=False)
    f = observed_frequency(par, t)
    return float(f.min()), float(f.max())
