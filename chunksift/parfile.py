"""Reading TEMPO/TEMPO2 par files (only the parameters chunksift needs)."""

from __future__ import annotations

import glob
import os
import re

# Parameters read as numbers. Everything else is kept as a string.
_NUMERIC = {"F0", "F1", "F2", "F3", "P0", "P1", "PEPOCH", "DM", "PB", "PBDOT",
            "A1", "E", "ECC", "OM", "OMDOT", "T0", "TASC", "EPS1", "EPS2",
            "FB0", "FB1", "FB2", "FB3", "XDOT", "A1DOT"}


def _to_float(s: str) -> float:
    """Par files may use Fortran exponents: 1.23D-15."""
    return float(s.replace("D", "E").replace("d", "e"))


def read_parfile(path: str) -> dict:
    """Return {PARAM: value} for a par file.

    Derived values are filled in so the rest of the code can rely on:
    F0, F1, F2, PEPOCH, DM, and for binaries BINARY, PB (days) or FB0 (Hz),
    A1 (lt-s), ECC, OM (deg), OMDOT (deg/yr), PBDOT (s/s) and T0 (MJD).
    """
    par: dict = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].startswith(("#", "C ")):
                continue
            key = parts[0].upper()
            if len(parts) < 2:
                continue
            if key in _NUMERIC:
                try:
                    par[key] = _to_float(parts[1])
                except ValueError:
                    continue
            else:
                par.setdefault(key, parts[1])
    # Spin: allow P0/P1 instead of F0/F1.
    if "F0" not in par and "P0" in par:
        par["F0"] = 1.0 / par["P0"]
        par["F1"] = -par.get("P1", 0.0) / par["P0"] ** 2
    if "F0" not in par:
        raise ValueError(f"{path}: no F0 (or P0) in par file")
    par.setdefault("F1", 0.0)
    par.setdefault("F2", 0.0)
    par.setdefault("DM", 0.0)
    if "PEPOCH" not in par:
        raise ValueError(f"{path}: no PEPOCH in par file")
    if "BINARY" in par:
        _normalise_binary(par, path)
    return par


def _normalise_binary(par: dict, path: str) -> None:
    model = par["BINARY"].upper()
    if "ECC" not in par and "E" in par:
        par["ECC"] = par["E"]
    if model.startswith("ELL1"):
        # Laplace-Lagrange parameters -> e, omega, T0 (Lange et al. 2001).
        e1, e2 = par.get("EPS1", 0.0), par.get("EPS2", 0.0)
        import math
        par["ECC"] = math.hypot(e1, e2)
        par["OM"] = math.degrees(math.atan2(e1, e2)) % 360.0
        pb_days = par["PB"] if "PB" in par else 1.0 / par["FB0"] / 86400.0
        par["T0"] = par["TASC"] + pb_days * par["OM"] / 360.0
    par.setdefault("ECC", 0.0)
    par.setdefault("OM", 0.0)
    par.setdefault("OMDOT", 0.0)
    pbdot = par.get("PBDOT", 0.0)
    # TEMPO convention: a PBDOT larger than 1e-7 is in units of 1e-12.
    if abs(pbdot) > 1e-7:
        pbdot *= 1e-12
    par["PBDOT"] = pbdot
    if "PB" not in par and "FB0" not in par:
        raise ValueError(f"{path}: binary model {model} with no PB or FB0")
    if "A1" not in par or "T0" not in par:
        raise ValueError(f"{path}: binary model {model} needs A1 and T0 (or TASC)")


def pulsar_name(path: str, par: dict) -> str:
    """Name from the file name (keeps case: 'A' vs 'aa'), else PSRJ/PSR."""
    stem = os.path.splitext(os.path.basename(path))[0]
    if re.match(r"^\d{4}[+-]\d{4}", stem):
        return "J" + stem
    return par.get("PSRJ", par.get("PSR", stem))


def find_parfiles(par_dir: str, par_glob: str = "*.par") -> list[str]:
    return sorted(glob.glob(os.path.join(par_dir, par_glob)))
