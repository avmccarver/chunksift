# Outputs

Everything goes in `outdir`. All tables are CSV.

## known_detections.csv - one row per pulsar and observation day

| Column | Meaning |
|---|---|
| `pulsar`, `day` | Pulsar name, observation MJD |
| `status` | `detected`: at least one non-suspicious match. `suspicious_only`: only harmonics with no fundamental. `zapped_in_search`: the pulsar's frequency was removed by the birds file before accelsearch ran (in every chunk that day). `missed`: detectable (\|z_pred\| <= zmax, f in band, DM searched, not zapped) but not found. `not_expected`: not detectable in any chunk that day. `not_covered`: no DM trial within `dm_tol` of the pulsar's DM that day. |
| `expected`, `covered` | The two conditions above |
| `n_matches` | Matched candidates (all DM trials, chunks and harmonics) |
| `n_chunks_detected` | Chunks of that day with a non-suspicious match (1 or 2 for 352M) |
| `best_sigma`, `best_dm`, `best_harmonic` | The strongest match |
| `harmonics_seen` | Every harmonic ratio matched that day |

## known_totals.csv - one row per pulsar

`binary` model (or `isolated`), `DM`, `F0`, `days_detected`, `days_expected`,
`days_suspicious_only`, `days_missed`, `days_zapped_in_search`, `recovery` =
days_detected / days_expected (zapped days are not expected).

## known_matches.csv - one row per matched candidate

The candidate (`day, backend, chunk, dm, cand, sigma, numharm, f, r, z, fdot,
notes, file`), what it matched (`pulsar, harmonic`), the prediction for that
harmonic (`r_pred, z_pred`), offsets `dr = r - r_pred`, `dz = z - z_pred`,
`r_ratio` and `z_ratio` (candidate / fundamental prediction, which should
both equal the harmonic number), `score` (distance in tolerance units),
`expected`, `suspicious`, and `related_to` (set for sidelobes/harmonics
zapped because their parent was).

## known_predictions.csv - one row per pulsar and chunk

`f_pred, fdot_pred, r_pred, z_pred` at the chunk, and the orbit's full
frequency range `f_min_orbit, f_max_orbit` (what `binary_info.py` reports).
`in_orbit_range` must be True; it is a sanity check of the predictions.
`birds_zapped` says whether the birds file removed that frequency.

## zapped_candidates.csv / unmatched_candidates.csv

Same columns as `known_matches.csv` / the candidate columns. Suspicious
matches are **not** zapped (they stay in `unmatched_candidates.csv`), since
they may not be the pulsar at all.

## run_log.txt

The complete settings used and counts: files, days, candidates, matches,
related zaps, suspicious matches, zapped, unmatched, runtime.

## Plots (`plots/`)

- **detection_grid.png** - pulsars (rows) x days (columns). Green: detected.
  Amber `?`: only suspicious harmonics. Red `x`: detectable but missed - the
  cells worth following up. Blue-grey `z`: removed by the birds file before
  the search. Grey: not detectable that day. White: DM not searched.
- **detections_per_pulsar.png** - for each pulsar, grey bar = days it was
  detectable, green bar = days detected. A short green bar inside a long grey
  one means a pulsar that is often missed.
- **match_residuals.png** - dr vs dz for every match, with the tolerance
  box. The cloud should sit at (0, 0) well inside the box. A cloud shifted in
  dr by about z/2 points to the wrong `r_reference`; points piling up at the
  box edge mean the tolerances are too tight.

Plots are made from the CSVs, so `python -m chunksift plot OUTDIR` remakes
them without rerunning anything.
