"""Synthetic PRESTO files for testing: par files, .inf files and accelsearch
candidate files with injected known-pulsar detections and noise."""

from __future__ import annotations

import os

import numpy as np

DAY = 86400.0

HEADER = """\
             Summed  Coherent  Num        Period          Frequency         FFT 'r'        Freq Deriv       FFT 'z'         Accel
Cand  Sigma  Power    Power    Harm        (ms)             (Hz)             (bin)           (Hz/s)         (bins)         (m/s^2)             Notes
------------------------------------------------------------------------------------------------------------------------------------------------------------
"""

INF = """\
 Data file name without suffix          =  {name}
 Telescope used                         =  GBT
 Instrument used                        =  GUPPI
 Object being observed                  =  Terzan5
 Epoch of observation (MJD)             =  {epoch:.15f}
 Barycentered?           (1 yes, 0 no)  =  1
 Number of bins in the time series      =  {N}
 Width of each time series bin (sec)    =  {dt}
 Any breaks in the data? (1 yes, 0 no)  =  0
 Dispersion measure (cm-3 pc)           =  {dm}
"""


def _sci(x: float) -> str:
    """accelsearch-style '4.3(2)x10^-8'."""
    if x == 0:
        return "0.0(2)x10^-8"
    exp = int(np.floor(np.log10(abs(x))))
    return f"{x / 10 ** exp:.2f}(2)x10^{exp}"


def accel_line(num, sigma, f, r, z, T, notes="", numharm=4):
    fdot = z / T ** 2
    accel = z * 2.99792458e8 / (f * T ** 2) if f else 0.0
    return (f"{num:<5d} {sigma:<6.2f} {sigma ** 2:<8.2f} {sigma:<8.2f} {numharm:<4d}"
            f"  {1000.0 / f:>14.6f}(2)  {f:>14.6f}(9)  {r:>14.2f}(13)  "
            f"{_sci(fdot):>15}  {z:>8.2f}(50)  {accel:>10.4f}(31)       {notes}\n")


def write_par(path, name, F0, DM, binary=None):
    lines = [f"PSRJ  {name}", f"F0  {F0!r}  1", "F1  -1.0D-16  1",
             "PEPOCH  56000.0", f"DM  {DM}"]
    if binary:
        for k, v in binary.items():
            lines.append(f"{k}  {v}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_chunk(outdir, backend, day, chunk, dm, epoch, N, dt, cands):
    """cands: list of (sigma, f, r, z, notes, numharm)."""
    base = f"{backend}_{day}_Terzan5_DM{dm:.2f}_352M_{chunk:02d}"
    T = N * dt
    with open(os.path.join(outdir, base + ".inf"), "w") as fh:
        fh.write(INF.format(name=base, epoch=epoch, N=N, dt=dt, dm=dm))
    with open(os.path.join(outdir, base + "_ACCEL_200"), "w") as fh:
        fh.write(HEADER)
        for i, (sig, f, r, z, notes, nh) in enumerate(cands, start=1):
            fh.write(accel_line(i, sig, f, r, z, T, notes, nh))
        fh.write("\n\n")
    return base
