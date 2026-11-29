"""Part A: identify, count and zap the known pulsars.

For every known pulsar and every searched chunk, the pulsar's timing
solution predicts the Fourier frequency and drift accelsearch should
report:

    r_pred = f_obs(t_ref) * T,     z_pred = fdot_obs(t_mid) * T^2

A candidate matches harmonic ratio q = num/den of a pulsar when

    |DM - DM_psr| <= dm_tol,  |r - q r_pred| <= r_tol,  |z - q z_pred| <= z_tol

Both r and z scale with q, so a candidate at the right frequency but with
the wrong drift for that harmonic is not a match. Matching is done per
chunk with a sorted array of candidate r values and binary search, so
the cost is O(n log n) in the number of candidates rather than
O(n x n_targets).
"""

from __future__ import annotations

import os
import time
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from . import io, orbit
from .birds import read_birds
from .candidates import Chunk, ChunkCandidate
from .parfile import find_parfiles, pulsar_name, read_parfile


@dataclass
class KnownPulsar:
    name: str
    parfile: str
    par: dict
    DM: float
    binary: str            # binary model, "" if isolated
    exception: bool        # profile makes a missing fundamental plausible


@dataclass
class Prediction:
    f: float               # Hz at the reference time
    fdot: float            # Hz/s at mid-chunk
    r: float               # predicted Fourier bin (fundamental)
    z: float               # predicted drift in bins (fundamental)
    f_min: float           # cross-check: orbit's frequency range
    f_max: float


@dataclass
class KnownMatch:
    pulsar: str
    cand: ChunkCandidate
    num: int
    den: int
    r_pred: float          # for this harmonic (already multiplied by q)
    z_pred: float
    score: float           # distance in units of the tolerances
    expected: bool         # could accelsearch have found this harmonic?
    suspicious: bool = False
    related_to: str = ""   # set for sidelobe/harmonic children that are zapped

    @property
    def harmonic(self) -> str:
        return f"{self.num}/{self.den}" if self.den != 1 else str(self.num)

    @property
    def q(self) -> float:
        return self.num / self.den


# --------------------------------------------------------------------------
# Loading pulsars and making predictions
# --------------------------------------------------------------------------

def load_known(par_dir: str, par_glob: str = "*.par",
               exceptions=()) -> list[KnownPulsar]:
    """Read every par file in par_dir as a known pulsar."""
    pulsars = []
    for path in find_parfiles(par_dir, par_glob):
        par = read_parfile(path)
        name = pulsar_name(path, par)
        pulsars.append(KnownPulsar(
            name=name, parfile=path, par=par, DM=par["DM"],
            binary=par.get("BINARY", ""),
            exception=name in exceptions or os.path.basename(path) in exceptions))
    if not pulsars:
        raise FileNotFoundError(f"no par files matching {par_glob} in {par_dir}")
    return pulsars


def predict(psr: KnownPulsar, chunk: Chunk, r_reference: str = "mid") -> Prediction:
    """Predicted f, fdot, r and z of the pulsar's fundamental in one chunk."""
    T = chunk.T
    t_ref = chunk.t_mid if r_reference == "mid" else chunk.epoch
    f = float(orbit.observed_frequency(psr.par, t_ref))
    fdot = float(orbit.observed_fdot(psr.par, chunk.t_mid))
    fmin, fmax = orbit.frequency_range(psr.par, chunk.t_mid)
    return Prediction(f=f, fdot=fdot, r=f * T, z=fdot * T * T, f_min=fmin, f_max=fmax)


def harmonic_expected(pred: Prediction, q: float, cfg_known: dict) -> bool:
    """Could accelsearch have found harmonic q? (drift within zmax, f in band)"""
    return (abs(q * pred.z) <= cfg_known["zmax"]
            and cfg_known["flo"] <= q * pred.f <= cfg_known["fhi"])


# --------------------------------------------------------------------------
# Matching
# --------------------------------------------------------------------------

def _group_by_file(cands):
    groups = defaultdict(list)
    for c in cands:
        groups[c.chunk.accel_file].append(c)
    return groups


def match_known(cands: list[ChunkCandidate], pulsars: list[KnownPulsar],
                cfg: dict, predictions: dict | None = None) -> list[KnownMatch]:
    """Match every candidate to at most one (pulsar, harmonic).

    predictions, if given, is filled with {(pulsar, epoch, N, dt): Prediction}
    so the same chunk is not predicted once per DM trial.
    """
    k = cfg["known"]
    if predictions is None:
        predictions = {}
    best: dict = {}                      # candidate key -> KnownMatch
    for path, group in _group_by_file(cands).items():
        chunk = group[0].chunk
        r = np.array([c.r for c in group])
        order = np.argsort(r)
        r_sorted = r[order]
        for psr in pulsars:
            if abs(chunk.dm - psr.DM) > k["dm_tol"]:
                continue
            pkey = (psr.name, chunk.epoch, chunk.N, chunk.dt)
            if pkey not in predictions:
                predictions[pkey] = predict(psr, chunk, k["r_reference"])
            pred = predictions[pkey]
            for num, den in k["harmonics"]:
                q = num / den
                rt, zt = q * pred.r, q * pred.z
                lo = np.searchsorted(r_sorted, rt - k["r_tol"], side="left")
                hi = np.searchsorted(r_sorted, rt + k["r_tol"], side="right")
                for idx in order[lo:hi]:
                    c = group[idx]
                    if abs(c.z - zt) > k["z_tol"]:
                        continue
                    score = float(np.hypot((c.r - rt) / k["r_tol"], (c.z - zt) / k["z_tol"]))
                    m = KnownMatch(pulsar=psr.name, cand=c, num=num, den=den,
                                   r_pred=rt, z_pred=zt, score=score,
                                   expected=harmonic_expected(pred, q, k))
                    old = best.get(c.key())
                    # Keep the closest match; on a tie prefer the simpler ratio.
                    if old is None or (score, num + den) < (old.score, old.num + old.den):
                        best[c.key()] = m
    return list(best.values())


def check_harmonics(matches: list[KnownMatch], pulsars: list[KnownPulsar]) -> None:
    """Flag harmonic detections that make no sense on their own.

    For each pulsar and chunk of an observation (any DM trial), if every
    match is at a harmonic ratio q > 1 -- the fundamental (or a
    subharmonic) was never found -- all of those matches are flagged as
    suspicious ("why the 4th harmonic but not the 1st?"). If the
    fundamental or a subharmonic was found, the higher harmonics are
    consistent and not flagged. Pulsars marked as exceptions are never
    flagged. Sets KnownMatch.suspicious in place.
    """
    exc = {p.name for p in pulsars if p.exception}
    groups = defaultdict(list)
    for m in matches:
        if m.related_to:
            continue
        groups[(m.pulsar, m.cand.chunk.obs_id)].append(m)
    for (name, _), ms in groups.items():
        no_fundamental = min(m.q for m in ms) > 1.0
        for m in ms:
            m.suspicious = no_fundamental and name not in exc


def add_related(cands: list[ChunkCandidate], matches: list[KnownMatch]) -> list[KnownMatch]:
    """Zap candidates accelsearch itself marked as a sidelobe or harmonic
    ("SL? of Cand N", "H n of Cand N") of a zapped candidate."""
    by_file = defaultdict(dict)
    for c in cands:
        by_file[c.chunk.accel_file][c.cand] = c
    matched = {m.cand.key(): m for m in matches}
    new: list[KnownMatch] = []
    changed = True
    while changed:                      # follow chains: SL of SL of a match
        changed = False
        for c in cands:
            if c.parent is None or c.key() in matched:
                continue
            parent = by_file[c.chunk.accel_file].get(c.parent)
            if parent is None or parent.key() not in matched:
                continue
            pm = matched[parent.key()]
            m = KnownMatch(pulsar=pm.pulsar, cand=c, num=pm.num, den=pm.den,
                           r_pred=pm.r_pred, z_pred=pm.z_pred, score=float("nan"),
                           expected=pm.expected,
                           related_to=f"cand {parent.cand}")
            matched[c.key()] = m
            new.append(m)
            changed = True
    return new


# --------------------------------------------------------------------------
# Summaries
# --------------------------------------------------------------------------

def detection_table(matches, chunks, pulsars, cfg, predictions, birds=None):
    """One row per pulsar and observation day.

    status: detected | suspicious_only | not_covered | zapped_in_search |
            missed | not_expected

    zapped_in_search: the pulsar's predicted frequency was removed by the
    birds file before accelsearch ran, in every chunk of that day.
    """
    k = cfg["known"]
    days = sorted({c.day for c in chunks})
    chunks_by_day = defaultdict(list)
    for c in chunks:
        chunks_by_day[c.day].append(c)
    direct = [m for m in matches if not m.related_to]
    by_pd = defaultdict(list)
    for m in direct:
        by_pd[(m.pulsar, m.cand.chunk.day)].append(m)
    rows = []
    for psr in pulsars:
        for day in days:
            dchunks = [c for c in chunks_by_day[day] if abs(c.dm - psr.DM) <= k["dm_tol"]]
            covered = bool(dchunks)
            expected = False
            zapped_all = covered and birds is not None
            for c in dchunks:
                pred = predictions.get((psr.name, c.epoch, c.N, c.dt))
                if pred is None:
                    pred = predict(psr, c, k["r_reference"])
                    predictions[(psr.name, c.epoch, c.N, c.dt)] = pred
                zapped = birds is not None and birds.zapped(pred.f)
                if not zapped:
                    zapped_all = False
                    if harmonic_expected(pred, 1.0, k):
                        expected = True
            ms = by_pd.get((psr.name, day), [])
            good = [m for m in ms if not m.suspicious]
            if good:
                status = "detected"
            elif ms:
                status = "suspicious_only"
            elif not covered:
                status = "not_covered"
            elif zapped_all:
                status = "zapped_in_search"
            elif expected:
                status = "missed"
            else:
                status = "not_expected"
            top = max(good or ms, key=lambda m: m.cand.sigma) if ms else None
            rows.append({
                "pulsar": psr.name, "day": day, "status": status,
                "expected": expected, "covered": covered,
                "n_matches": len(ms),
                "n_chunks_detected": len({m.cand.chunk.obs_id for m in good}),
                "best_sigma": top.cand.sigma if top else "",
                "best_dm": top.cand.chunk.dm if top else "",
                "best_harmonic": top.harmonic if top else "",
                "harmonics_seen": " ".join(sorted({m.harmonic for m in ms},
                                                  key=Fraction)),
            })
    return rows


def pulsar_totals(det_rows, pulsars):
    tot = []
    for psr in pulsars:
        rs = [r for r in det_rows if r["pulsar"] == psr.name]
        n_det = sum(r["status"] == "detected" for r in rs)
        n_exp = sum(r["expected"] for r in rs)
        tot.append({"pulsar": psr.name, "binary": psr.binary or "isolated",
                    "DM": psr.DM, "F0": psr.par["F0"],
                    "days_detected": n_det, "days_expected": n_exp,
                    "days_suspicious_only": sum(r["status"] == "suspicious_only" for r in rs),
                    "days_missed": sum(r["status"] == "missed" for r in rs),
                    "days_zapped_in_search": sum(r["status"] == "zapped_in_search" for r in rs),
                    "recovery": (n_det / n_exp) if n_exp else ""})
    return tot


def prediction_rows(predictions, pulsars, chunks, birds=None):
    """Predicted values per pulsar and chunk (one row per unique chunk)."""
    seen = {}
    for c in chunks:
        seen.setdefault((c.epoch, c.N, c.dt), c)
    dms = {p.name: p.DM for p in pulsars}
    rows = []
    for (name, epoch, N, dt), p in sorted(predictions.items()):
        c = seen.get((epoch, N, dt))
        if c is None:
            continue
        rows.append({"pulsar": name, "obs_id": c.obs_id, "day": c.day,
                     "chunk": c.chunk, "t_mid": c.t_mid, "T": c.T, "DM": dms[name],
                     "f_pred": p.f, "fdot_pred": p.fdot, "r_pred": p.r, "z_pred": p.z,
                     "f_min_orbit": p.f_min, "f_max_orbit": p.f_max,
                     "in_orbit_range": p.f_min - 1e-9 <= p.f <= p.f_max + 1e-9,
                     "birds_zapped": bool(birds is not None and birds.zapped(p.f))})
    return rows


def match_row(m: KnownMatch) -> dict:
    row = io.candidate_row(m.cand)
    row.update({"pulsar": m.pulsar, "harmonic": m.harmonic,
                "r_pred": m.r_pred, "z_pred": m.z_pred,
                "dr": m.cand.r - m.r_pred, "dz": m.cand.z - m.z_pred,
                "r_ratio": m.cand.r / (m.r_pred / m.q) if m.r_pred else "",
                "z_ratio": (m.cand.z / (m.z_pred / m.q)) if m.z_pred else "",
                "score": m.score, "expected": m.expected,
                "suspicious": m.suspicious, "related_to": m.related_to})
    return row


# --------------------------------------------------------------------------
# Top level
# --------------------------------------------------------------------------

def run_known(cfg: dict, log=print) -> dict:
    """Run Part A end to end and write every output file. Returns a summary."""
    t0 = time.time()
    k, out = cfg["known"], cfg["output"]
    outdir = out["outdir"]
    os.makedirs(outdir, exist_ok=True)

    pulsars = load_known(k["par_dir"], k["par_glob"], k["harmonic_exceptions"])
    log(f"Loaded {len(pulsars)} known pulsars from {k['par_dir']}")
    birds = None
    if k["birds_file"]:
        birds = read_birds(k["birds_file"])
        n_psr = sum(birds.zapped(p.par["F0"]) for p in pulsars)
        log(f"Read {len(birds)} zapped frequencies from {k['birds_file']} "
            f"({n_psr} known pulsars sit on a zapped frequency)")
    chunks = io.find_chunks(cfg)
    if not chunks:
        raise FileNotFoundError(f"no candidate files match {cfg['input']['cand_glob']}")
    days = sorted({c.day for c in chunks})
    log(f"Found {len(chunks)} candidate files on {len(days)} days")
    t1 = time.time()
    cands = io.load_candidates(chunks)
    log(f"Read {len(cands)} candidates in {time.time() - t1:.1f} s")

    predictions: dict = {}
    t1 = time.time()
    matches = match_known(cands, pulsars, cfg, predictions)
    check_harmonics(matches, pulsars)
    related = add_related(cands, matches) if k["zap_related"] else []
    log(f"Matched {len(matches)} candidates to known pulsars "
        f"(+{len(related)} related sidelobes/harmonics) in {time.time() - t1:.1f} s")
    allm = matches + related

    det = detection_table(matches, chunks, pulsars, cfg, predictions, birds)
    tot = pulsar_totals(det, pulsars)
    io.write_csv(os.path.join(outdir, "known_detections.csv"), det)
    io.write_csv(os.path.join(outdir, "known_totals.csv"), tot)
    io.write_csv(os.path.join(outdir, "known_matches.csv"),
                 [match_row(m) for m in sorted(allm, key=lambda m: (m.pulsar, m.cand.chunk.day))])
    io.write_csv(os.path.join(outdir, "known_predictions.csv"),
                 prediction_rows(predictions, pulsars, chunks, birds))
    zapped = {m.cand.key() for m in allm if not m.suspicious}
    io.write_csv(os.path.join(outdir, "zapped_candidates.csv"),
                 [match_row(m) for m in allm if not m.suspicious])
    n_unmatched = len(cands) - len(zapped)
    if out["write_unmatched"]:
        io.write_csv(os.path.join(outdir, "unmatched_candidates.csv"),
                     [io.candidate_row(c) for c in cands if c.key() not in zapped])

    summary = {
        "n_pulsars": len(pulsars), "n_files": len(chunks), "n_days": len(days),
        "n_candidates": len(cands), "n_matched": len(matches),
        "n_related": len(related), "n_suspicious": sum(m.suspicious for m in matches),
        "n_zapped": len(zapped), "n_unmatched": n_unmatched,
        "pulsars_detected": sum(t["days_detected"] > 0 for t in tot),
        "runtime_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(outdir, "run_log.txt"), "w") as fh:
        fh.write("chunksift known (Part A)\n")
        fh.write(time.strftime("run at %Y-%m-%d %H:%M:%S\n\n"))
        for sect, vals in cfg.items():
            fh.write(f"[{sect}]\n")
            for key, val in vals.items():
                fh.write(f"{key} = {val!r}\n")
            fh.write("\n")
        fh.write("[summary]\n")
        for key, val in summary.items():
            fh.write(f"{key} = {val}\n")
    log(f"Known pulsars detected on at least one day: "
        f"{summary['pulsars_detected']} of {len(pulsars)}")
    log(f"Outputs written to {outdir}")
    return summary
