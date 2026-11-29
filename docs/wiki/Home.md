# chunksift wiki

chunksift sifts PRESTO short-chunk acceleration-search candidates. This
version implements **Part A: identifying, counting and zapping the known
pulsars** of Terzan 5 in the 352M-sample (4 h) chunks of the Terzan 5 search.

- [Inputs](Inputs) - the input file, every setting, and the files it reads
- [Outputs](Outputs) - every output file and column, and how to read the plots
- [Algorithm](Algorithm) - how predictions and matching work, and how this differs from ACCEL_sift
- [Tests](Tests) - what each test checks and how to run them

## Why

Binary pulsars are searched for in short chunks so their changing orbital
acceleration looks constant. A binary therefore shows up with a different
acceleration in every chunk and on every day, and standard sifting
(`ACCEL_sift.py`) has no way to recognise it as the same known pulsar.
Before searching for new pulsars, the known ones (49 in Terzan 5) should be
found and removed. That is also a test of the search: how often was each
known pulsar found, compared with how often it could have been?

## Quick start (on nimrod)

```bash
cd chunksift
python -m chunksift known config_ter5_352M.toml
python -m chunksift test
```
