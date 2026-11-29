# Tests

Run everything with `python -m chunksift test` (or `python -m pytest tests -v`).

## Test 1 - orbit predictions vs analytic solutions (`tests/test_orbit.py`)

Tests one part of the code, `chunksift/orbit.py`, on its own:

- the Kepler solver satisfies M = E - e sin E to 1e-12 for e from 0 to 0.99;
- a circular orbit gives exactly Delta = x sin(M + w);
- the analytic velocity equals the numerical derivative of the delay;
- the circular-orbit f_obs and fdot_obs equal their closed forms;
- the orbit's frequency range is F0 / (1 +- x n) for a circular orbit;
- an ELL1 par file gives the same orbit as the equivalent DD parameters;
- a BTX-style FB0 orbit equals the PB form.

**Comparison with another code:** on a machine with PRESTO and the Terzan 5
par files (nimrod), every binary par file is also compared with
`presto.binary_psr`'s Doppler-shifted period over one orbit; they must agree
to 1% of the Doppler amplitude. Set `CHUNKSIFT_PARDIR` to use another par
directory. Elsewhere this test is skipped.

## Test 2 - reading the real file formats (`tests/test_io.py`)

Uses one real candidate file and `.inf` file from the Terzan 5 352M search
(`tests/data`):

- all 27 candidates are read and the second (per-harmonic) table is ignored;
- values with uncertainties, `x10^` exponents and a column that overflowed
  (`17299871.00(13`, closing bracket lost) are parsed correctly;
- sidelobe/harmonic notes point to the right parent candidate;
- f = r / T for every candidate, with T = N dt from the `.inf` (checks units);
- an odd file name (`guppi_550572_...`) falls back to the `.inf` epoch;
- par files with Fortran `D` exponents, ELL1 conversion and PBDOT units;
- the built-in TOML reader agrees with `tomllib`; unknown settings are errors;
- the first lines of the real Terzan 5 birds file: commented binaries are
  ignored, Ter5 C is zapped up to its 30th harmonic and not beyond, Ter5 A's
  zap width grows with harmonic, and topocentric lines are widened.

## Test 3 - recovering injected pulsars (`tests/test_known_end_to_end.py`)

Writes fake par files (an eccentric DD binary and an isolated pulsar), `.inf`
files and accelsearch files over four days, with candidates placed where
the orbit puts each pulsar plus noise, and runs the whole pipeline. The
answer is known exactly:

| Injected | Expected result |
|---|---|
| Binary: fundamental + 2nd harmonic, in both overlapping chunks | `detected`, 2 chunks, harmonics "1 2" |
| accelsearch sidelobe (`SL? of Cand 1`) of that detection | zapped as related |
| Binary: only the 4th harmonic | `suspicious_only`, not zapped |
| Binary: nothing, but a decoy at the right r with the wrong z | `missed` (decoy not matched) |
| Binary on a day where \|z\| > zmax | `not_expected` |
| Isolated pulsar on DM trials 240.0 / 240.1 | `detected` |
| Isolated pulsar: only the 1/2 subharmonic | `detected` (subharmonics are fine) |
| Isolated pulsar: DM not searched | `not_covered` |
| Isolated pulsar whose frequency is in the birds file | `zapped_in_search` every day, never expected |

It also checks the counts, the zap list and every output file.

**Fast matcher vs brute force:** 2,000 random and near-harmonic candidates
are matched with the binary-search matcher and with a plain double loop;
the results must be identical.

## On the real data

After a run on the 352M data, check:

1. `known_predictions.csv`: `in_orbit_range` is True everywhere.
2. `match_residuals.png`: the cloud is centred on (0, 0). If not, try
   `--r-reference start`.
3. `detection_grid.png`: the brightest known pulsars should be green on
   most days they were expected.
