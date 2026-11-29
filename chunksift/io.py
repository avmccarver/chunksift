"""Finding and reading PRESTO files (.inf, ACCEL text files), writing CSVs.

The readers are written in plain Python so the code does not depend on
the exact PRESTO version installed, and so the tests run anywhere.
"""

from __future__ import annotations

import csv
import glob
import os
import re
import warnings

from .candidates import Chunk, ChunkCandidate

# --------------------------------------------------------------------------
# .inf files
# --------------------------------------------------------------------------

_INF_KEYS = {
    "Epoch of observation": "epoch",
    "Barycentered?": "bary",
    "Data barycentered?": "bary",
    "Number of bins in the time series": "N",
    "Width of each time series bin": "dt",
    "Dispersion measure": "dm",
    "Telescope used": "telescope",
    "Instrument used": "instrument",
}


def read_inf(path: str) -> dict:
    """Read the values chunksift needs from a PRESTO .inf file."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if "=" not in line:
                continue
            label, _, value = line.partition("=")
            label, value = label.strip(), value.strip()
            for key, name in _INF_KEYS.items():
                if label.startswith(key):
                    out[name] = value
                    break
    missing = {"epoch", "N", "dt"} - out.keys()
    if missing:
        raise ValueError(f"{path}: missing {sorted(missing)} in .inf file")
    out["epoch"] = float(out["epoch"])
    out["N"] = int(float(out["N"]))
    out["dt"] = float(out["dt"])
    out["bary"] = out.get("bary", "0").startswith("1")
    if "dm" in out:
        out["dm"] = float(out["dm"])
    return out


# --------------------------------------------------------------------------
# accelsearch text candidate files (*_ACCEL_<zmax>[_JERK_<wmax>])
# --------------------------------------------------------------------------

# One numeric field as accelsearch prints it, e.g. "2.343525(9)",
# "-2(2)x10^-9", "17299871.00(13" (closing bracket lost to column overflow).
_NUM = re.compile(
    r"\s*(?P<val>[-+]?(?:\d+\.?\d*|\.\d+))"
    r"(?:\((?P<err>[\d.]+)\)?)?"
    r"(?:x10\^(?P<exp>[-+]?\d+))?"
)
_PARENT = re.compile(r"of Cand\s+(\d+)")


def _parse_fields(line: str, nfields: int):
    """Split the first nfields numeric fields off a candidate line.

    Returns (values, rest_of_line). Works even when two columns run into
    each other, because each field is matched by pattern, not by position.
    """
    vals, pos = [], 0
    for _ in range(nfields):
        m = _NUM.match(line, pos)
        if not m:
            raise ValueError(f"cannot parse field {len(vals) + 1}: {line!r}")
        v = float(m.group("val"))
        if m.group("exp"):
            v *= 10.0 ** int(m.group("exp"))
        vals.append(v)
        pos = m.end()
    return vals, line[pos:].strip()


def read_accel_file(path: str, chunk: Chunk | None = None) -> list[ChunkCandidate]:
    """Read the summary candidate table of an accelsearch text file.

    The file has a header, a dashed line, one line per candidate, a blank
    line and then a second (per-harmonic) table, which is ignored.
    """
    cands: list[ChunkCandidate] = []
    jerk = False
    in_table = False
    with open(path) as fh:
        for line in fh:
            if not in_table:
                if "FFT 'w'" in line:
                    jerk = True
                if line.startswith("----"):
                    in_table = True
                continue
            if not line.strip() or not line.lstrip()[0].isdigit():
                break                      # end of the summary table
            nfields = 13 if jerk else 11
            vals, notes = _parse_fields(line, nfields)
            if jerk:
                (num, sig, spow, cpow, nh, p, f, r, fd, z, w, _jerk, acc) = vals
            else:
                (num, sig, spow, cpow, nh, p, f, r, fd, z, acc) = vals
                w = 0.0
            m = _PARENT.search(notes)
            cands.append(ChunkCandidate(
                cand=int(num), sigma=sig, summed_power=spow, coherent_power=cpow,
                numharm=int(nh), period_ms=p, f=f, r=r, fdot=fd, z=z, accel=acc,
                notes=notes, w=w, chunk=chunk,
                parent=int(m.group(1)) if m else None))
    return cands


# --------------------------------------------------------------------------
# Finding the chunks
# --------------------------------------------------------------------------

def inf_for_accel(accel_path: str) -> str:
    """guppi_..._352M_00_ACCEL_200 -> guppi_..._352M_00.inf"""
    return re.sub(r"_ACCEL_\d+(_JERK_\d+)?$", "", accel_path) + ".inf"


def find_chunks(cfg: dict) -> list[Chunk]:
    """Find every candidate file matching the config and describe its chunk.

    The observation day comes from the filename's MJD, checked against the
    .inf epoch; if they disagree by more than 2 days (e.g. an odd filename
    like guppi_550572), the .inf epoch is used and a warning is issued.
    """
    pattern = cfg["input"]["cand_glob"]
    regex = re.compile(cfg["input"]["chunk_regex"])
    files = sorted(f for f in glob.glob(pattern) if not f.endswith(".cand"))
    chunks = []
    for path in files:
        m = regex.search(os.path.basename(path))
        if not m:
            warnings.warn(f"skipping {path}: name does not match chunk_regex")
            continue
        inf_path = inf_for_accel(path)
        if not os.path.exists(inf_path):
            warnings.warn(f"skipping {path}: no .inf file {inf_path}")
            continue
        inf = read_inf(inf_path)
        gd = m.groupdict()
        day = int(gd["mjd"])
        if abs(day - inf["epoch"]) > 2.0:
            warnings.warn(f"{os.path.basename(path)}: filename MJD {day} does not "
                          f"match .inf epoch {inf['epoch']:.3f}; using the .inf epoch")
            day = int(inf["epoch"])
        dm = float(gd["dm"]) if gd.get("dm") else inf.get("dm", 0.0)
        chunks.append(Chunk(backend=gd.get("backend", ""), day=day,
                            chunk=int(gd.get("chunk") or 0), dm=dm,
                            epoch=inf["epoch"], N=inf["N"], dt=inf["dt"],
                            bary=inf["bary"], accel_file=path, inf_file=inf_path))
    return chunks


def load_candidates(chunks: list[Chunk], require_bary: bool = True) -> list[ChunkCandidate]:
    """Read the candidates of every chunk."""
    cands: list[ChunkCandidate] = []
    for ch in chunks:
        if require_bary and not ch.bary:
            raise ValueError(f"{ch.inf_file} is not barycentred; the known-pulsar "
                             "predictions assume barycentred time series")
        cands.extend(read_accel_file(ch.accel_file, ch))
    return cands


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------

def write_csv(path: str, rows: list[dict], columns: list[str] | None = None) -> None:
    """Write a list of dicts as a CSV file (columns from the first row)."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    if columns is None:
        columns = list(rows[0].keys()) if rows else []
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: _fmt(v) for k, v in row.items()})


def _fmt(v):
    if isinstance(v, float):
        return f"{v:.12g}"
    return v


def read_csv(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def candidate_row(c: ChunkCandidate) -> dict:
    ch = c.chunk
    return {"day": ch.day, "backend": ch.backend, "chunk": ch.chunk, "dm": ch.dm,
            "cand": c.cand, "sigma": c.sigma, "numharm": c.numharm, "f": c.f,
            "r": c.r, "z": c.z, "fdot": c.fdot, "notes": c.notes,
            "file": os.path.basename(ch.accel_file)}
