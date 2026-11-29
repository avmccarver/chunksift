# Algorithm

## 1. Predict where each known pulsar should be

For a chunk starting at barycentric MJD `t0` with N samples of length dt,
the length is T = N dt and the middle is t_mid = t0 + T/2.

The pulsar's intrinsic spin frequency from its par file is

    f_spin(t) = F0 + F1 (t - PEPOCH) + F2 (t - PEPOCH)^2 / 2

For a binary, the orbit adds a Roemer delay (light travel time across the
orbit). For a Keplerian orbit,

    Delta(t) = x [ (cos E - e) sin w + sqrt(1 - e^2) sin E cos w ]

with x = A1 (lt-s), e = ECC, w = OM + OMDOT (t - T0), and the eccentric
anomaly E from **Kepler's equation**

    M = E - e sin E,     M = 2 pi (orbital phase since T0)

solved by **Newton-Raphson** root finding (`orbit.solve_kepler`): converges
to 1e-14 in a few iterations for any e < 1. The orbital phase uses PB and
PBDOT, or FB0, FB1, FB2 for BTX. ELL1 / ELL1H parameters are converted:
e = sqrt(EPS1^2 + EPS2^2), w = atan2(EPS1, EPS2), T0 = TASC + PB w / 2 pi.
Relativistic and Shapiro terms (DD, DDGR, ELL1H) change the Doppler shift
negligibly over a 4 h chunk and are ignored.

The line-of-sight velocity is beta = dDelta/dt (analytic, using
dE/dt = 2 pi f_orb / (1 - e cos E)), and the observed frequency is

    f_obs(t) = f_spin(t) / (1 + beta(t))

fdot_obs is a central difference of f_obs. accelsearch's Fourier values are
then predicted as

    r_pred = f_obs(t_ref) T,     z_pred = fdot_obs(t_mid) T^2

where t_ref is the middle of the chunk (`r_reference = "mid"`) or its start.
The data are barycentred, so par-file frequencies are used directly.

**Open check:** whether accelsearch's r refers to the middle or the start of
the chunk changes r_pred by z/2 bins. The default is the middle. After a run,
the `match_residuals.png` plot shows which is right: if the cloud of dr is
shifted, rerun with `--r-reference start` and compare.

## 2. Match candidates

A candidate at DM trial `DM` matches harmonic ratio q = num/den of a pulsar if

    |DM - DM_psr| <= dm_tol,  |r - q r_pred| <= r_tol,  |z - q z_pred| <= z_tol

Both r and z scale with the harmonic, so z must be consistent with the same
harmonic as r. A candidate at the right frequency with the wrong drift is
not a match (the end-to-end test includes such a decoy).

**Efficiency.** Comparing every candidate with every (pulsar, harmonic)
target is O(n x 49 x 11) per file. Instead, each file's candidates are sorted
by r once, and each target's r window is found with binary search
(`numpy.searchsorted`), so the work is O(n log n) plus the few candidates in
each window. Predictions depend only on the chunk, not the DM trial, so they
are computed once per pulsar and chunk and reused across the 184 DMs.
A test checks that the fast matcher returns exactly what a brute-force
double loop does. If a candidate matches several targets, the closest one
(in units of the tolerances) wins.

## 3. Check harmonics

For each pulsar and each chunk of an observation, if every match is at a
ratio q > 1 - the fundamental (or a subharmonic) was never found - all those
matches are flagged **suspicious**: "why detect the 4th harmonic but not
the 1st?" They are reported but not zapped. Pulsars listed in
`harmonic_exceptions` are never flagged.

## 4. Decide what was detectable

accelsearch can only find a signal whose drift fits the search: harmonic q
is *expected* in a chunk if |q z_pred| <= zmax and flo <= q f <= fhi, and a
pulsar is *covered* on a day if some DM trial lies within dm_tol of its DM.
This turns the detection counts into a recovery rate: days detected /
days expected.

## 5. Account for frequencies zapped before the search

The search itself zapped a list of frequencies with a PRESTO birds file
(`simple_zapbirds.py` in `short_analysis_slurm.py`). For Terzan 5 that list
includes the known isolated pulsars and Ter5 A with up to 30 harmonics,
while the other binaries are commented out (their orbits move them too far
to zap at a fixed frequency). If `birds_file` is set, each line zaps
harmonics k = 1..nharm over a width `width` (or `k width` if grow = 1),
widened by 1e-4 k f for topocentric (bary = 0) lines. A pulsar whose
predicted frequency falls in a zapped window in every chunk of a day gets
the status `zapped_in_search` and is not counted as expected, so the
recovery rate only measures pulsars the search could have found.

## 6. Zap

Every non-suspicious match is zapped, plus candidates that accelsearch
itself labelled as a sidelobe or harmonic (`SL? of Cand N`, `H n of Cand N`)
of a zapped candidate, followed through chains.

## How this differs from ACCEL_sift

`ACCEL_sift.py` (`presto.sifting`) removes duplicates and harmonics *within*
one data span using tolerances in r alone, and knows nothing about known
pulsars or orbits. accelsearch's own `PSR J...?` note compares with a
catalogue frequency without the orbit, so it misses most binaries. chunksift
predicts each known pulsar's exact Doppler-shifted r **and** z in every chunk
from its timing solution, so it recognises a binary at every orbital phase,
checks harmonics for consistency, and knows when a pulsar was undetectable
rather than missed.
