"""Test 3: recovering injected known pulsars from synthetic search output.

Fake par files, .inf files and accelsearch candidate files are written
with detections placed exactly where each pulsar's orbit puts it, plus
noise, a decoy and an accelsearch sidelobe. The whole Part A pipeline is
run and every outcome is checked against the known answer.

Also tests one subset of the code on its own: the binary-search matcher
must return exactly what a brute-force double loop returns.
"""

import os

import numpy as np
import pytest

from chunksift import io
from chunksift.candidates import Chunk, ChunkCandidate
from chunksift.config import load_config
from chunksift.known import KnownPulsar, load_known, match_known, predict, run_known

from synth import write_chunk, write_par

N, DT = 352_000_000, 4.096e-05
T = N * DT
BIN_DM, ISO_DM = 236.0, 240.0
BINARY = {"BINARY": "DD", "PB": 1.0, "A1": 2.0, "ECC": 0.2, "OM": 40.0, "T0": 56000.3}


def _chunk(day, epoch, dm, idx=0):
    return Chunk("guppi", day, idx, dm, epoch, N, DT, True, "x", "x")


def _pick_days(psr):
    """Epochs where the binary's |z| is small (detectable) or large (not)."""
    small, large = [], []
    for k in range(400):
        epoch = 56010.0 + 0.37 * k
        z = predict(psr, _chunk(int(epoch), epoch, BIN_DM)).z
        if abs(z) < 120 and len(small) < 3 and int(epoch) not in {int(e) for e in small + large}:
            small.append(epoch)
        elif abs(z) > 260 and not large and int(epoch) not in {int(e) for e in small}:
            large.append(epoch)
        if len(small) == 3 and large:
            break
    return small, large[0]


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    root = tmp_path_factory.mktemp("synthetic")
    par_dir, cand_dir, out = root / "par", root / "cands", root / "out"
    for d in (par_dir, cand_dir):
        d.mkdir()
    write_par(par_dir / "1748-2446B1.par", "J1748-2446B1", 200.0, BIN_DM, BINARY)
    write_par(par_dir / "1748-2446iso.par", "J1748-2446iso", 95.3, ISO_DM)
    # An isolated pulsar removed by the birds file before the search.
    write_par(par_dir / "1748-2446zap.par", "J1748-2446zap", 151.7, BIN_DM)
    birds = root / "test.birds"
    birds.write_text("#Freq Width #harm grow? bary?\n60.0 0.05 1 0 0\n"
                     "151.7 0.01 20 0 1\n#B1 200.0\n")
    pulsars = {p.name: p for p in load_known(str(par_dir))}
    binp, iso = pulsars["J1748-2446B1"], pulsars["J1748-2446iso"]
    (e1, e2, e3), e4 = _pick_days(binp)
    rng = np.random.default_rng(42)

    def noise(n=8):
        out = []
        for _ in range(n):
            r = float(rng.uniform(2e4, 2e6))
            out.append((float(rng.uniform(5, 9)), r / T, r,
                        float(rng.uniform(-200, 200)), "", 2))
        return out

    def at(psr, epoch, q, sigma, dr=0.3, dz=-0.7, notes="", nh=4):
        p = predict(psr, _chunk(int(epoch), epoch, psr.DM))
        r, z = q * p.r + dr, q * p.z + dz
        return (sigma, r / T, r, z, notes, nh)

    plan = {}   # (day, chunk, epoch, dm) -> list of candidates
    for epoch in (e1, e2, e3, e4):
        for dm in (BIN_DM - 0.1, BIN_DM, BIN_DM + 0.1):
            plan[(int(epoch), 0, epoch, dm)] = noise()
        if epoch != e4:                       # day 4: isolated DM not searched
            for dm in (ISO_DM - 0.1, ISO_DM, ISO_DM + 0.1):
                plan[(int(epoch), 0, epoch, dm)] = noise()
    # Day 1: binary fundamental + 2nd harmonic + an accelsearch sidelobe of it,
    # and a second overlapping chunk where it is also detected.
    plan[(int(e1), 0, e1, BIN_DM)][:0] = [at(binp, e1, 1, 25.0),
                                          at(binp, e1, 2, 12.0)]
    sl = list(at(binp, e1, 1, 9.0, dr=4.5, dz=9.0))
    sl[4] = "SL? of Cand 1"
    plan[(int(e1), 0, e1, BIN_DM)].append(tuple(sl))
    e1b = e1 + 0.5 * T / 86400.0
    plan[(int(e1), 1, e1b, BIN_DM)] = [at(binp, e1b, 1, 20.0)] + noise()
    # Day 2: only the 4th harmonic -> suspicious.
    plan[(int(e2), 0, e2, BIN_DM)].insert(0, at(binp, e2, 4, 8.0))
    # Day 3: expected but missing; a decoy at the right r with the wrong z.
    decoy = list(at(binp, e3, 1, 15.0, dz=30.0))
    plan[(int(e3), 0, e3, BIN_DM)].insert(0, tuple(decoy))
    # Isolated pulsar: fundamental on days 1-2, only the 1/2 subharmonic on day 3.
    plan[(int(e1), 0, e1, ISO_DM)].insert(0, at(iso, e1, 1, 30.0))
    plan[(int(e2), 0, e2, ISO_DM + 0.1)].insert(0, at(iso, e2, 1, 18.0))
    plan[(int(e3), 0, e3, ISO_DM)].insert(0, at(iso, e3, 0.5, 9.0))
    for (day, idx, epoch, dm), cands in plan.items():
        write_chunk(str(cand_dir), "guppi", day, idx, dm, epoch, N, DT, cands)

    cfg = load_config(None, {
        "input": {"cand_glob": str(cand_dir / "*_ACCEL_200")},
        "known": {"par_dir": str(par_dir), "dm_tol": 1.0, "birds_file": str(birds)},
        "output": {"outdir": str(out)}})
    summary = run_known(cfg, log=lambda *a: None)
    det = {(r["pulsar"], int(r["day"])): r for r in io.read_csv(str(out / "known_detections.csv"))}
    return {"summary": summary, "det": det, "out": out,
            "days": [int(e) for e in (e1, e2, e3, e4)]}


def test_statuses(run):
    d1, d2, d3, d4 = run["days"]
    det = run["det"]
    B, I = "J1748-2446B1", "J1748-2446iso"
    assert det[(B, d1)]["status"] == "detected"
    assert det[(B, d1)]["n_chunks_detected"] == "2"
    assert det[(B, d1)]["harmonics_seen"] == "1 2"
    assert det[(B, d2)]["status"] == "suspicious_only"
    assert det[(B, d3)]["status"] == "missed"          # decoy must not match
    assert det[(B, d4)]["status"] == "not_expected"    # |z| > zmax
    assert det[(I, d1)]["status"] == "detected"
    assert det[(I, d2)]["status"] == "detected"
    assert det[(I, d3)]["status"] == "detected"         # subharmonic is fine
    assert det[(I, d3)]["best_harmonic"] == "1/2"
    assert det[(I, d4)]["status"] == "not_covered"
    for d in (d1, d2, d3, d4):                         # removed before search
        assert det[("J1748-2446zap", d)]["status"] == "zapped_in_search"
        assert det[("J1748-2446zap", d)]["expected"] == "False"


def test_counts_and_zapping(run):
    s = run["summary"]
    # Direct matches: B d1 (3: fund, 2nd, chunk 01), B d2 (1), iso (3).
    assert s["n_matched"] == 7
    assert s["n_related"] == 1             # the sidelobe of B's fundamental
    assert s["n_suspicious"] == 1
    assert s["n_zapped"] == 7              # 7 - 1 suspicious + 1 related
    zap = io.read_csv(str(run["out"] / "zapped_candidates.csv"))
    assert any(r["related_to"] == "cand 1" for r in zap)
    tot = {r["pulsar"]: r for r in io.read_csv(str(run["out"] / "known_totals.csv"))}
    assert tot["J1748-2446B1"]["days_detected"] == "1"
    assert tot["J1748-2446iso"]["days_detected"] == "3"
    assert tot["J1748-2446zap"]["days_zapped_in_search"] == "4"
    assert tot["J1748-2446zap"]["days_expected"] == "0"


def test_outputs_exist(run):
    for name in ("known_detections.csv", "known_totals.csv", "known_matches.csv",
                 "known_predictions.csv", "zapped_candidates.csv",
                 "unmatched_candidates.csv", "run_log.txt"):
        assert (run["out"] / name).exists(), name
    preds = io.read_csv(str(run["out"] / "known_predictions.csv"))
    assert all(r["in_orbit_range"] == "True" for r in preds)


# ---------------------------------------------------------------------------
# Matcher vs brute force
# ---------------------------------------------------------------------------

def _brute(cands, pulsars, cfg, preds):
    k = cfg["known"]
    best = {}
    for c in cands:
        for psr in pulsars:
            if abs(c.chunk.dm - psr.DM) > k["dm_tol"]:
                continue
            p = preds[(psr.name, c.chunk.epoch, c.chunk.N, c.chunk.dt)]
            for num, den in k["harmonics"]:
                q = num / den
                dr, dz = c.r - q * p.r, c.z - q * p.z
                if abs(dr) <= k["r_tol"] and abs(dz) <= k["z_tol"]:
                    s = (np.hypot(dr / k["r_tol"], dz / k["z_tol"]), num + den)
                    if c.key() not in best or s < best[c.key()][0]:
                        best[c.key()] = (s, psr.name, num, den)
    return {key: v[1:] for key, v in best.items()}


def test_matcher_equals_brute_force():
    rng = np.random.default_rng(1)
    cfg = load_config(None, {"known": {"r_tol": 3.0, "z_tol": 6.0}})
    pars = [{"F0": f, "F1": 0.0, "PEPOCH": 56000.0, "DM": 238.0} for f in (101.0, 202.5, 77.7)]
    pulsars = [KnownPulsar(f"P{i}", "", p, 238.0, "", False) for i, p in enumerate(pars)]
    cands = []
    for j in range(5):
        ch = Chunk("guppi", 56000 + j, 0, 238.0, 56000.0 + j, N, DT, True, f"f{j}", "")
        for i in range(400):
            # Mix of near-harmonic candidates and random ones.
            if i % 3 == 0:
                psr = pars[rng.integers(3)]
                q = [0.5, 1, 2, 3, 4][rng.integers(5)]
                r = q * psr["F0"] * T + rng.normal(0, 3)
                z = rng.normal(0, 5)
            else:
                r, z = rng.uniform(1e5, 1e7), rng.uniform(-200, 200)
            cands.append(ChunkCandidate(i + 1, 5.0, 25, 5, 2, 1.0, r / T, r, 0.0, z,
                                        0.0, "", chunk=ch))
    preds = {}
    fast = match_known(cands, pulsars, cfg, preds)
    got = {m.cand.key(): (m.pulsar, m.num, m.den) for m in fast}
    assert got == _brute(cands, pulsars, cfg, preds)
    assert len(got) > 50
