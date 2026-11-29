"""Reading the TOML input file and filling in defaults."""

from __future__ import annotations

import ast
import copy
import re

# Every setting the code understands, with its default value.
DEFAULTS = {
    "input": {
        # Glob for the accelsearch text candidate files (not the .cand files).
        "cand_glob": "*_ACCEL_200",
        # Regex with named groups backend, mjd, dm, chunk.
        "chunk_regex": (r"(?P<backend>[A-Za-z]+)_(?P<mjd>\d+)_\w+?_DM(?P<dm>[\d.]+)"
                        r"_(?P<size>\d+)M_(?P<chunk>\d+)_ACCEL_\d+$"),
    },
    "known": {
        # Directory holding one par file per known pulsar.
        "par_dir": "/users/sransom/timing/Ter5",
        "par_glob": "*.par",
        # accelsearch settings used for the search (decide what is detectable).
        "zmax": 200,
        "flo": 1.0,          # Hz
        "fhi": 10000.0,      # Hz
        # Matching tolerances.
        "dm_tol": 2.0,       # pc cm^-3
        "r_tol": 2.0,        # Fourier bins
        "z_tol": 4.0,        # Fourier bins
        # Harmonic ratios [num, den] tested: candidate f = (num/den) * f_pulsar.
        "harmonics": [[1, 1], [1, 2], [2, 1], [3, 1], [4, 1], [3, 2],
                      [5, 1], [6, 1], [7, 1], [8, 1], [1, 3]],
        # Does accelsearch's r refer to the middle or the start of the chunk?
        "r_reference": "mid",
        # Pulsars whose profiles make a missing fundamental plausible.
        "harmonic_exceptions": [],
        # Also zap candidates that accelsearch marks as a sidelobe or
        # harmonic ("SL? of Cand N", "H n of Cand N") of a zapped candidate.
        "zap_related": True,
        # PRESTO .birds file used to zap frequencies before the search
        # ("" = none). Pulsars whose frequency was zapped get the status
        # zapped_in_search instead of missed.
        "birds_file": "",
    },
    "output": {
        "outdir": "chunksift_out",
        "write_unmatched": True,
    },
}


def _fallback_toml(text: str) -> dict:
    """Minimal TOML reader for Python < 3.11 without the tomli package.

    Handles [sections], key = value, comments, strings, numbers, booleans
    and (nested) lists, which is all the chunksift input files use.
    """
    data: dict = {}
    section = data
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^\[([^\]]+)\]\s*(#.*)?$", line)
        if m:
            section = data.setdefault(m.group(1).strip(), {})
            continue
        key, _, value = line.partition("=")
        value = value.strip()
        # Strip a trailing comment that is not inside a string.
        out, quote = "", None
        for ch in value:
            if quote:
                out += ch
                if ch == quote:
                    quote = None
            elif ch in "\"'":
                quote = ch
                out += ch
            elif ch == "#":
                break
            else:
                out += ch
        value = out.strip()
        if value in ("true", "false"):
            parsed = value == "true"
        elif value.startswith("'") and value.endswith("'"):
            parsed = value[1:-1]          # TOML literal string: no escapes
        else:
            parsed = ast.literal_eval(value)
        section[key.strip()] = parsed
    return data


def _read_toml(path: str) -> dict:
    try:
        import tomllib                     # Python >= 3.11
        with open(path, "rb") as fh:
            return tomllib.load(fh)
    except ModuleNotFoundError:
        pass
    try:
        import tomli
        with open(path, "rb") as fh:
            return tomli.load(fh)
    except ModuleNotFoundError:
        with open(path) as fh:
            return _fallback_toml(fh.read())


def load_config(path: str | None = None, overrides: dict | None = None) -> dict:
    """Return the full configuration: defaults, then the file, then overrides.

    overrides is {"section": {"key": value}} (used by the command line).
    """
    cfg = copy.deepcopy(DEFAULTS)
    user = _read_toml(path) if path else {}
    for layer in (user, overrides or {}):
        for sect, values in layer.items():
            if sect not in cfg:
                raise KeyError(f"Unknown section [{sect}] in config")
            for key, val in values.items():
                if key not in cfg[sect]:
                    raise KeyError(f"Unknown setting {sect}.{key} in config")
                cfg[sect][key] = val
    k = cfg["known"]
    if k["r_reference"] not in ("mid", "start"):
        raise ValueError("known.r_reference must be 'mid' or 'start'")
    k["harmonics"] = [tuple(int(x) for x in h) for h in k["harmonics"]]
    return cfg
