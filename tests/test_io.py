"""Test 2: reading the real PRESTO file formats.

tests/data holds one real accelsearch candidate file and its .inf file
from the Terzan 5 352M search (MJD 57119, DM 234.00, chunk 00).
"""

import os

import pytest

from chunksift import io
from chunksift.config import DEFAULTS, _fallback_toml, load_config
from chunksift.parfile import read_parfile

DATA = os.path.join(os.path.dirname(__file__), "data")
ACCEL = os.path.join(DATA, "guppi_57119_Terzan5_DM234.00_352M_00_ACCEL_200")
INF = os.path.join(DATA, "guppi_57119_Terzan5_DM234.00_352M_00.inf")


def test_read_inf():
    inf = io.read_inf(INF)
    assert inf["epoch"] == pytest.approx(57119.266883448290173)
    assert inf["N"] == 352_000_000
    assert inf["dt"] == pytest.approx(4.096e-05)
    assert inf["bary"] is True
    assert inf["dm"] == pytest.approx(234.0)


def test_read_accel_file():
    cands = io.read_accel_file(ACCEL)
    assert len(cands) == 27                    # second table is ignored
    c1, c3, c7 = cands[0], cands[2], cands[6]
    assert (c1.cand, c1.sigma, c1.numharm) == (1, 31.30, 4)
    assert c1.f == pytest.approx(2.343525)
    assert c1.r == pytest.approx(33788.75)
    assert c1.z == pytest.approx(-0.50)
    assert c1.fdot == pytest.approx(-2e-9)
    # Column overflow: "17299871.00(13" with no closing bracket.
    assert c3.r == pytest.approx(17299871.00)
    assert c3.fdot == pytest.approx(9.1e-8)
    assert c3.z == pytest.approx(19.0)
    assert "PSR J1748-2446J" in c7.notes
    assert cands[1].parent == 1                # "SL? of Cand 1"
    assert cands[14].parent == 22              # "H 24 of Cand 22"
    assert c1.parent is None


def test_r_over_T_is_printed_frequency():
    """f = r / T with T = N dt from the .inf: checks units and T."""
    inf = io.read_inf(INF)
    T = inf["N"] * inf["dt"]
    for c in io.read_accel_file(ACCEL):
        assert c.r / T == pytest.approx(c.f, rel=2e-6)
        assert c.z / T ** 2 == pytest.approx(c.fdot, rel=0.15, abs=3e-9)


def test_chunk_regex_and_find_chunks(tmp_path):
    cfg = load_config(None, {"input": {"cand_glob": os.path.join(DATA, "*_ACCEL_200")}})
    chunks = io.find_chunks(cfg)
    assert len(chunks) == 1
    ch = chunks[0]
    assert (ch.backend, ch.day, ch.chunk, ch.dm) == ("guppi", 57119, 0, 234.0)
    assert ch.T == pytest.approx(14417.92)
    assert ch.t_mid == pytest.approx(57119.266883448 + 14417.92 / 2 / 86400)


def test_odd_filename_mjd_uses_inf(tmp_path):
    """A name like guppi_550572_... falls back to the .inf epoch."""
    name = "guppi_550572_Terzan5_DM234.00_352M_00"
    (tmp_path / (name + "_ACCEL_200")).write_text(open(ACCEL).read())
    inf_text = open(INF).read().replace("57119.266883448290173", "55057.20")
    (tmp_path / (name + ".inf")).write_text(inf_text)
    cfg = load_config(None, {"input": {"cand_glob": str(tmp_path / "*_ACCEL_200")}})
    with pytest.warns(UserWarning, match="does not match"):
        chunks = io.find_chunks(cfg)
    assert chunks[0].day == 55057


def test_parfile_fortran_exponents_and_ell1(tmp_path):
    p = tmp_path / "1748-2446X.par"
    p.write_text("PSRJ  J1748-2446X\nF0  333.3D0  1  1D-12\nF1 -1.5D-15 1\n"
                 "PEPOCH 55000\nDM 238.5\nBINARY ELL1\nPB 0.5\nA1 0.6\n"
                 "TASC 55000.1\nEPS1 1D-5\nEPS2 0\nPBDOT 2.0\n")
    par = read_parfile(str(p))
    assert par["F0"] == pytest.approx(333.3)
    assert par["F1"] == pytest.approx(-1.5e-15)
    assert par["ECC"] == pytest.approx(1e-5)
    assert par["OM"] == pytest.approx(90.0)
    assert par["T0"] == pytest.approx(55000.1 + 0.5 / 4)
    assert par["PBDOT"] == pytest.approx(2.0e-12)     # TEMPO 1e-12 units


def test_config_fallback_parser_matches_tomllib():
    text = open(os.path.join(os.path.dirname(__file__), "..",
                             "config_ter5_352M.toml")).read()
    tomllib = pytest.importorskip("tomllib")
    assert _fallback_toml(text) == tomllib.loads(text)


def test_config_rejects_unknown_keys(tmp_path):
    p = tmp_path / "bad.toml"
    p.write_text("[known]\nr_tolerance = 3\n")
    with pytest.raises(KeyError):
        load_config(str(p))
    assert "r_tol" in DEFAULTS["known"]
