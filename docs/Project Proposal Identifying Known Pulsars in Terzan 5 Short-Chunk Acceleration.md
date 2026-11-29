# Project Proposal: Identifying Known Pulsars in Terzan 5 Short-Chunk Acceleration Searches

Nov 29, 2026 · @Mari

ASTR 5470 final project · Code: chunksift (https://github.com/avmccarver/chunksift)

## 1. Scientific goal

This project builds a Python code, **chunksift**, that finds every known Terzan 5 pulsar among the candidates from a short-chunk acceleration search. It uses each pulsar's timing solution to predict where accelsearch should have found it, including the Doppler shift from its binary orbit. The code then reports how often each of the 49 known pulsars was detected across 31 observations from 2009–2023, compared with how often it could have been detected. It also writes a list of the matched candidates, so they can be removed ("zapped") before searching the remaining candidates for new pulsars.

The science question is how complete the search is: which known pulsars, and especially which binaries, a 4-hour-chunk acceleration search recovers, and at which orbital phases. Knowing this is a prerequisite for trusting a search for new binaries in the same data.

## 2. Background and problem

Terzan 5 has 49 known pulsars, many of them in binaries. In a binary the pulsar's line-of-sight velocity changes around the orbit, so its observed spin frequency drifts. PRESTO's `accelsearch` (Ransom, Eikenberry & Middleditch 2002) searches each Fourier spectrum over a range of drift z, assuming the drift is constant. That only holds when the data span is short compared with the orbit, so the observations are cut into chunks and each chunk is searched on its own.

This project uses the 352M-sample chunks from a previous student's search (Choza 2023): 4.0 h each (N = 352,000,000 samples of 40.96 µs). The data cover 31 observation days (11 of them with two 50%-overlapping chunks) and 184 DM trials from 230.3 to 248.6 pc cm⁻³. The search used zmax = 200 and summed 4 harmonics, giving 7,426 candidate files and about 4.6 million candidates. Before searching, a PRESTO `.birds` file zapped the frequencies of the isolated pulsars and Ter5 A. The other binaries could not be zapped this way because their frequencies move with the orbit.

The standard sifting tool, `ACCEL_sift.py`, removes duplicates and harmonics within one data span using a tolerance in Fourier frequency r alone. It knows nothing about orbits. A binary pulsar therefore appears with a different r and z in every chunk and on every day, and is not recognised as the same known source. accelsearch's own catalogue note (`PSR J...?`) compares against a catalogue frequency without the orbit, so it also misses most binaries. Choza (2023) tried density clustering (DBSCAN) on candidate parameters, followed by a neural-network classifier. Her own conclusions were that the clustering failed in noisy regions and was slow, so the known pulsars were never cleanly separated.

## 3. Methods and algorithms

**Predicting each pulsar in each chunk.** For a chunk starting at barycentric MJD t₀ with N samples of length dt, T = N·dt and t\_mid = t₀ + T/2. The intrinsic spin frequency comes from the par file:

```latex
f_{\rm spin}(t) = F_0 + F_1\,\Delta t + \tfrac{1}{2}F_2\,\Delta t^2, \qquad \Delta t = t - {\rm PEPOCH}
```

For a binary, the light-travel time across the orbit (the Roemer delay) for a Keplerian orbit is (Blandford & Teukolsky 1976):

```latex
\Delta_R = x\left[(\cos E - e)\sin\omega + \sqrt{1-e^2}\,\sin E\cos\omega\right]
```

Here x is the projected semi-major axis in light-seconds, e the eccentricity, and ω the longitude of periastron, including OMDOT. The eccentric anomaly E comes from Kepler's equation, solved by **Newton–Raphson root finding**:

```latex
M = E - e\sin E, \qquad E_{k+1} = E_k - \frac{E_k - e\sin E_k - M}{1 - e\cos E_k}
```

The mean anomaly M comes from PB and PBDOT, or from FB0–FB2 for BTX. ELL1 parameters are converted to (e, ω, T₀) (Lange et al. 2001). The line-of-sight velocity is β = dΔ\_R/dt, computed analytically. The observed frequency, and the Fourier values accelsearch should report, are:

```latex
f_{\rm obs} = \frac{f_{\rm spin}}{1+\beta}, \qquad r_{\rm pred} = f_{\rm obs}(t_{\rm mid})\,T, \qquad z_{\rm pred} = \dot f_{\rm obs}(t_{\rm mid})\,T^2
```

The derivative of f\_obs is taken by central difference. Relativistic and Shapiro terms change the Doppler shift negligibly over 4 h, so all six binary models in the par files (BT, BTX, DD, DDGR, ELL1, ELL1H) use this Keplerian orbit. The data are barycentred, so par-file frequencies are used directly.

**Matching.** A candidate matches harmonic ratio q = num/den of a pulsar if:

```latex
|{\rm DM}-{\rm DM}_{\rm psr}| \le \delta_{\rm DM}, \qquad |r - q\,r_{\rm pred}| \le \delta_r, \qquad |z - q\,z_{\rm pred}| \le \delta_z
```

The defaults are δ\_DM = 2 pc cm⁻³, δ\_r = 2 bins and δ\_z = 4 bins, with q in {1/3, 1/2, 1, 3/2, 2, …, 8}. Because both r and z scale with the harmonic, a candidate at the right frequency but with the wrong drift is rejected. Each file's candidates are sorted by r once, and each target window is found by binary search. This is O(n log n) instead of O(n × targets), and a prediction is computed once per chunk rather than once per DM trial.

**Harmonic sanity check.** If, for a pulsar and chunk, every match is at a ratio q > 1 ("a 4th harmonic but no fundamental"), those matches are flagged as suspicious and not zapped.

**Detectability.** Harmonic q is *expected* only if |q z\_pred| ≤ zmax and its frequency is in the searched band. A pulsar-day is labelled `zapped_in_search` if the birds file removed the predicted frequency. Each pulsar-day is then one of: detected, suspicious only, missed, not expected, zapped in search, or not covered (DM not searched). The recovery rate is days detected divided by days expected.

## 4. Code structure and API

chunksift is a Python package (numpy, matplotlib) with one module per job, a command-line entry point and a pytest suite. It runs from the repository directory on the machine that holds the data, and reads all inputs in place.

| Module | Responsibility |
| --- | --- |
| `config.py` | Read the TOML input file, fill in defaults, reject unknown settings |
| `io.py` | Find chunks from file names, read `.inf` and accelsearch text files, write CSVs |
| `candidates.py` | `Chunk` and `ChunkCandidate` data classes |
| `parfile.py` | Read par files (Fortran exponents, P0/P1, ELL1 → e, ω, T₀) |
| `orbit.py` | Kepler solver, Roemer delay, line-of-sight velocity, f\_obs and ḟ\_obs |
| `birds.py` | Read PRESTO birds files; test whether a frequency was zapped |
| `known.py` | Predict, match, check harmonics, build detection tables, write the zap list |
| `plots.py` | All plots, made from the output CSVs |
| `cli.py` | `known`, `plot` and `test` commands |

**Main API**

```python
solve_kepler(M, e) -> E                                   # orbit.py
observed_frequency(par, t_mjd) -> f_obs
observed_fdot(par, t_mjd) -> fdot_obs
find_chunks(cfg) -> list[Chunk]                            # io.py
read_accel_file(path, chunk) -> list[ChunkCandidate]
load_known(par_dir) -> list[KnownPulsar]                   # known.py
predict(psr, chunk) -> Prediction(f, fdot, r, z, f_min, f_max)
match_known(cands, pulsars, cfg) -> list[KnownMatch]
check_harmonics(matches, pulsars)
detection_table(matches, chunks, pulsars, cfg, preds, birds) -> rows
run_known(cfg) -> summary                                  # writes every output
```

Prediction, matching and summarising are separate functions behind small data classes, so the code can be extended without touching I/O. Examples are a new orbit model, a different matching rule, or the planned cross-day sifter (Part B), which takes `unmatched_candidates.csv` as its input.

## 5. Inputs and outputs

**Inputs, all read in place:** the accelsearch text candidate files and `.inf` files of the 352M chunks; the 49 par files in Ransom's Terzan 5 timing directory; and the birds file used for the search. A TOML input file sets the paths, the search settings (zmax, frequency band) and the matching tolerances. Any setting can be overridden on the command line:

```
python -m chunksift known config_ter5_352M.toml [--dm-tol 5] [--r-tol 3] [--outdir DIR]
python -m chunksift plot OUTDIR        # remake plots from saved outputs
python -m chunksift test               # run the test suite
```

**Outputs:**

| File | Contents |
| --- | --- |
| `known_detections.csv` | One row per pulsar and day: status, best sigma, DM and harmonic |
| `known_totals.csv` | Per pulsar: days detected, expected, missed, zapped in search, recovery rate |
| `known_matches.csv` | Every match, with its offset from the prediction (dr, dz) |
| `known_predictions.csv` | Predicted f, ḟ, r, z per pulsar and chunk, with the orbit's f range as a check |
| `zapped_candidates.csv`, `unmatched_candidates.csv` | The zap list, and the candidates left for a new-pulsar search |
| `run_log.txt` | All settings used and the counts at each step |

The code also makes three plots:

- a pulsar × day grid coloured by status;
- days detected vs days detectable, per pulsar;
- dr vs dz for all matches, with the tolerance box, which checks that the predictions are correct.

## 6. Tests

There are three tests, all run with `python -m chunksift test`.

1. **Orbit predictions vs analytic solutions and PRESTO** (tests `orbit.py` on its own). The Kepler solver must satisfy M = E − e sin E to 10⁻¹² for 0 ≤ e ≤ 0.99. A circular orbit must give Δ\_R = x sin(M + ω) exactly. The analytic velocity must equal the numerical derivative of the delay. Circular-orbit f\_obs and ḟ\_obs must equal their closed forms. ELL1 and BTX parameterisations must reproduce the equivalent DD orbit. Where PRESTO is installed, the Doppler factor for every binary par file is also compared with `presto.binary_psr` over a full orbit, to 1% of the Doppler amplitude.
2. **Reading the real file formats.** A real Terzan 5 candidate file and `.inf` file are parsed. This checks values with uncertainties, `x10^` exponents, an overflowed column (`17299871.00(13`), sidelobe/harmonic notes, and f = r/T for every candidate. It also covers par files with Fortran exponents and the real birds file: commented binaries are ignored, Ter5 C is zapped to its 30th harmonic, and Ter5 A's zap width grows with harmonic.
3. **Recovering injected pulsars end to end.** Fake par, `.inf` and candidate files are written with an eccentric binary, an isolated pulsar and a birds-zapped pulsar, placed where their orbits put them, plus noise. These include a decoy (right r, wrong z), a 4th harmonic with no fundamental, an accelsearch sidelobe, a chunk with |z| > zmax and a DM that was not searched. The full pipeline must give the known status for every pulsar-day. A separate test checks that the binary-search matcher returns exactly the same matches as a brute-force double loop.

The tests are complemented by a check on the real data: the median offset of all 6,567 matches from the predictions is 0.0003 bins in r and −0.1 bins in z.

## 7. Scope and plan

The project is scoped so that its core stands on its own:

- **Part A (core, this project):** identify, count and zap the 49 known pulsars in the 352M chunks, as described above.
- **Part B (extension, future work):** sift the unmatched candidates across days to search for new pulsars. A candidate would need to reappear at a consistent DM and at a frequency within the maximum orbital Doppler shift on several days, with a drift-consistency check between the overlapping chunks of a day. Whether and how to do this is to be decided with my advisor.

The build order was: package skeleton and repository; file readers checked against real files; the orbit module and its analytic tests; the synthetic-data generator; matching and the brute-force comparison; summaries, outputs and the command line; plots; then a run on the real data and adjustments to it. One of those adjustments was reading the birds file, after the first run showed that every isolated pulsar was missing.

**Status:** Part A runs on all 4.6 million candidates in about 2.5 minutes. Of the 825 pulsar-days on which the search could have found a known pulsar, 193 were detected. The bright binaries are recovered on most days (Ter5 E 31/31, Q 29/31, J 25/31, X 24/30, I 21/28), while the fainter, more recently discovered binaries are mostly missed. 372 pulsar-days (12 pulsars × 31 days) were zapped by the birds file before the search.

## References

- Blandford, R. & Teukolsky, S. A. 1976, ApJ, 205, 580: arrival-time analysis for a pulsar in a binary system.
- Choza, C. 2023, *Acceleration Searches for Pulsar Binaries in Terzan 5*, NRAO summer student project (mentor S. Ransom).
- Freire, P. C. C., Pulsars in globular clusters catalogue, <https://www3.mpifr-bonn.mpg.de/staff/pfreire/GCpsr.html>
- Lange, Ch., Camilo, F., Wex, N., et al. 2001, MNRAS, 326, 274: the ELL1 binary model for small-eccentricity orbits.
- Ransom, S. M. 2001, PhD thesis, Harvard University: PRESTO.
- Ransom, S. M., Eikenberry, S. S. & Middleditch, J. 2002, AJ, 124, 1788: Fourier-domain acceleration searches.
- PRESTO source code, <https://github.com/scottransom/presto>

## Note on AI use

I developed this project with Claude, an AI assistant made by Anthropic, used as a collaborator throughout.

**What I provided and decided.** I brought my advisor's design notes, the course instructions, Carmen Choza's write-up, the group's search script (`short_analysis_slurm.py`) and samples of the real files. I made the project decisions:

- write a new sifter rather than build on the earlier DBSCAN approach;
- make known-pulsar identification the core of the project, with new-pulsar sifting as an extension;
- use only the 352M chunks;
- read the data and par files in place on the work computer;
- use all 49 known pulsars as ground truth;
- try a wider DM tolerance.

When the first real-data run showed no isolated pulsars, I connected it to my advisor's earlier comment that they had been removed with the birds file, and confirmed it in the birds file.

**What Claude did.** Claude drafted the planning outline and this proposal from my notes and decisions. It wrote the code, tests and documentation, and suggested diagnostics when results looked wrong. It also pointed out a chunk start-time bug in `short_analysis_slurm.py` and the column-overflow case in accelsearch output.

**How we checked the work.** Claude had no access to the work computer or the data. I ran every test and every real-data run on nimrod and pasted the outputs back. Those outputs drove the changes, including adding birds-file handling and confirming the choice of reference time for r. The test suite, including the comparison with PRESTO's own orbit code, and the 0.0003-bin agreement between predicted and measured r on real data are how I verified the code, rather than relying on the AI's output being correct.
