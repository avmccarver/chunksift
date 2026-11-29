# chunksift

Sifting PRESTO short-chunk acceleration-search candidates for the globular
cluster Terzan 5. Final project for ASTR 5470 (Computational Astrophysics).

**Part A (this version): known pulsars.** For every known Terzan 5 pulsar and
every searched chunk, chunksift uses the pulsar's timing solution (par file)
to predict where accelsearch should have found it, including the Doppler
shift from its binary orbit. It then

- matches candidates to the pulsars and their harmonics (r **and** z must agree),
- flags harmonic detections that make no sense on their own (e.g. a 4th
  harmonic with no fundamental),
- counts how many observation days each pulsar was detected on, compared
  with the days it *could* have been detected (|z| <= zmax),
- marks pulsars whose frequencies were zapped by the search's birds file
  (the isolated Terzan 5 pulsars) instead of counting them as missed,
- writes a zap list, so the remaining candidates can be searched for new
  pulsars (Part B, planned).

More detail on inputs, outputs, the algorithm and the tests is in the wiki
(source in `docs/wiki/`).

## Requirements

Python >= 3.8 with numpy and matplotlib (pytest to run the tests). PRESTO's
Python package is optional: it is only used by one test, which compares the
orbit code with `presto.binary_psr`. TOML input files are read with `tomllib`
(Python >= 3.11), `tomli` if installed, or a small built-in reader otherwise.

No installation is needed: run it from the repository directory.

```bash
git clone <this repo> chunksift
cd chunksift
python -m chunksift --help
```

## Running Part A on nimrod

The example input file reads Carmen's 352M candidates and Ransom's par files
in place and writes to `/data2/people/amccarve/ter5`:

```bash
python -m chunksift known config_ter5_352M.toml
```

Any tolerance can be overridden on the command line, e.g.

```bash
python -m chunksift known config_ter5_352M.toml --outdir /data2/people/amccarve/ter5/try2 \
       --r-tol 3 --z-tol 6 --r-reference start
```

Remake the plots from an existing output directory (no re-matching):

```bash
python -m chunksift plot /data2/people/amccarve/ter5 --config config_ter5_352M.toml
```

`scripts/chunksift` is the same command as `python -m chunksift`.

## Outputs

| File | Contents |
|---|---|
| `known_detections.csv` | One row per pulsar and observation day: status (detected / suspicious_only / missed / not_expected / not_covered / zapped_in_search), best sigma, DM, harmonic |
| `known_totals.csv` | One row per pulsar: days detected, days expected, recovery fraction |
| `known_matches.csv` | Every matched candidate with its offset from the prediction (dr, dz) |
| `known_predictions.csv` | Predicted f, fdot, r, z for every pulsar and chunk, with the orbit's f range as a cross-check |
| `zapped_candidates.csv` | Candidates to remove before searching for new pulsars |
| `unmatched_candidates.csv` | Everything else (input for Part B) |
| `run_log.txt` | Settings used and counts |
| `plots/detection_grid.png` | Pulsars x days, coloured by status |
| `plots/detections_per_pulsar.png` | Days detected vs days detectable, per pulsar |
| `plots/match_residuals.png` | dr vs dz of all matches, with the tolerance box |

## Results on the Terzan 5 352M chunks

Run on nimrod with `config_ter5_352M.toml` and a DM tolerance of 2 pc cm^-3
(the config file now uses 5, which gave nearly the same result):

- 49 known pulsars, 31 observation days (2009-2023), 7,426 candidate files,
  4.6 million candidates; about 2.5 minutes in total.
- 6,567 candidates matched to known pulsars. The median offset of the matches
  from the predictions is 0.0003 bins in r and -0.1 bins in z.
- Of the 1,519 pulsar-days: 193 detected, 631 missed, 322 not detectable
  (|z| > zmax), 372 zapped by the search's birds file (the 12 isolated pulsars
  and Ter5 A, on every day), 1 with only a suspicious harmonic.
- Bright binaries are recovered on most days they were detectable (Ter5 E 31/31,
  Q 29/31, J 25/31, X 24/30, I 21/28); fainter, recently discovered binaries
  are mostly missed.

## Tests

```bash
python -m chunksift test        # or: python -m pytest tests -v
```

1. `tests/test_orbit.py` - the orbit code against analytic solutions (Kepler
   solver, circular orbit, velocity = d(delay)/dt, ELL1 = DD, FB0 = PB), and
   against `presto.binary_psr` for Ransom's par files when PRESTO is available.
2. `tests/test_io.py` - reading a real Terzan 5 candidate file and `.inf` file,
   par files with Fortran exponents, and the input-file reader.
3. `tests/test_known_end_to_end.py` - synthetic pulsars injected into fake
   search output and recovered by the full pipeline (including a decoy, a
   suspicious harmonic, a sidelobe and an undetectable chunk), plus the fast
   matcher compared with a brute-force double loop.

## Layout

```
chunksift/
  config.py       input file and defaults
  io.py           .inf and ACCEL file readers, chunk discovery, CSV output
  candidates.py   Chunk and ChunkCandidate data classes
  parfile.py      par file reader (BT, BTX, DD, DDGR, ELL1, ELL1H, isolated)
  orbit.py        Kepler solver, Roemer delay, Doppler-shifted f and fdot
  birds.py        PRESTO birds-file reader (frequencies zapped before the search)
  known.py        Part A: prediction, matching, harmonic checks, summaries
  plots.py        plots from the output CSVs
  cli.py          command line
tests/            pytest suite and real sample files (tests/data)
docs/wiki/        wiki pages
docs/proposal.md  project proposal
config_ter5_352M.toml   input file for the Terzan 5 352M chunks
```

## Project proposal

The project proposal (goal, methods, API, inputs/outputs, tests) is in
`docs/proposal.md`.

## Note on AI use

This project was developed with Claude, an AI assistant made by Anthropic.
Mari provided the advisor's design notes, the course requirements,
the earlier Terzan 5 work and samples of the real data files, and made the
project decisions (scope, known pulsars as the core, 352M chunks only, reading
data in place, the DM tolerance). Claude drafted the plan and proposal and
wrote the code, tests and documentation. Claude had no access to the data:
every test and real-data run was done by Mari on nimrod, and the outputs were
used to check and correct the code, for example adding birds-file handling
after the first run showed that the isolated pulsars had been zapped before
the search. The full note is at the end of the proposal.

