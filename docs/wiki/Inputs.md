# Inputs

## Files chunksift reads

All are read in place; nothing is copied or modified.

| What | Where (Terzan 5) | Notes |
|---|---|---|
| accelsearch text candidate files | `/data2/people/cchoza/chunk_search/candidates/352M/*_352M_*_ACCEL_200` | The summary table is read; the per-harmonic table after it is ignored. `.cand` files are ignored. |
| `.inf` files | same directory, same name without `_ACCEL_200` | Epoch (chunk start, barycentric MJD), N, dt, barycentred flag. Every chunk must be barycentred. |
| par files | `/users/sransom/timing/Ter5/*.par` | One per known pulsar (49). The pulsar name comes from the file name, so `A` and `aa` stay distinct. |
| birds file (optional) | `/data2/people/cchoza/chunk_search/Ter5_basic.birds` | `freq width nharm grow bary` per line; `#` lines ignored. |

File names must look like `guppi_57119_Terzan5_DM234.00_352M_00_ACCEL_200`:
backend, MJD, DM, chunk size and chunk number are read with `chunk_regex`.
The observation day is the MJD in the name; if it disagrees with the `.inf`
epoch by more than 2 days (e.g. `guppi_550572_...`), the `.inf` epoch is
used and a warning is printed. GUPPI and VEGAS files with the same MJD are
the same day.

## The input file

TOML, three sections. Every setting has a default (`chunksift/config.py`);
unknown settings are an error, so typos are caught. Command-line flags
override the file.

### `[input]`

| Setting | Default | Meaning |
|---|---|---|
| `cand_glob` | `*_ACCEL_200` | Glob for the candidate files |
| `chunk_regex` | see config.py | Regex with named groups `backend`, `mjd`, `dm`, `size`, `chunk` |

### `[known]`

| Setting | Default | Meaning |
|---|---|---|
| `par_dir` | `/users/sransom/timing/Ter5` | Directory of par files |
| `par_glob` | `*.par` | Which files in it |
| `zmax` | 200 | accelsearch `-zmax` used for the search. A harmonic is *expected* only if its predicted \|z\| <= zmax. |
| `flo`, `fhi` | 1, 10000 Hz | Frequency band searched |
| `dm_tol` | 2.0 | Candidates within this many pc cm^-3 of a pulsar's DM are compared with it |
| `r_tol` | 2.0 bins | Allowed \|r - q r_pred\| |
| `z_tol` | 4.0 bins | Allowed \|z - q z_pred\| |
| `harmonics` | 1, 1/2, 2, 3, 4, 3/2, 5-8, 1/3 | Ratios `[num, den]`: candidate f = (num/den) x pulsar f |
| `r_reference` | `"mid"` | Whether accelsearch's r refers to the middle or the start of the chunk (see [Algorithm](Algorithm)) |
| `harmonic_exceptions` | `[]` | Pulsar names (e.g. `"J1748-2446O"`) never flagged as suspicious |
| `zap_related` | true | Also zap candidates accelsearch marks `SL? of Cand N` / `H n of Cand N` when Cand N was zapped |
| `birds_file` | `""` (none) | PRESTO `.birds` file that was used to zap frequencies before the search. Pulsar-days whose predicted frequency it removed get the status `zapped_in_search` instead of `missed`. For Terzan 5: `/data2/people/cchoza/chunk_search/Ter5_basic.birds` (the isolated pulsars and Ter5 A are zapped; the binaries are commented out). |

### `[output]`

| Setting | Default | Meaning |
|---|---|---|
| `outdir` | `chunksift_out` | Output directory (created if needed) |
| `write_unmatched` | true | Write `unmatched_candidates.csv` |

## Command line

```
python -m chunksift known CONFIG [--outdir DIR] [--r-tol X] [--z-tol X]
                                 [--dm-tol X] [--r-reference mid|start] [--no-plots]
python -m chunksift plot OUTDIR [--config CONFIG]
python -m chunksift test
```
