"""Data classes for chunks and accelsearch candidates."""

from __future__ import annotations

from dataclasses import dataclass, field

SECPERDAY = 86400.0


@dataclass
class Chunk:
    """One searched chunk of one dedispersed time series (one DM)."""
    backend: str          # "guppi" / "vegas"
    day: int              # observation MJD (integer, from the filename / .inf)
    chunk: int            # chunk number within the observation (00, 01, ...)
    dm: float             # DM trial (pc cm^-3)
    epoch: float          # MJD of the first sample (barycentric)
    N: int                # number of samples
    dt: float             # sample time (s)
    bary: bool            # was the time series barycentred?
    accel_file: str
    inf_file: str

    @property
    def T(self) -> float:
        """Chunk length in seconds."""
        return self.N * self.dt

    @property
    def t_mid(self) -> float:
        """MJD of the middle of the chunk."""
        return self.epoch + 0.5 * self.T / SECPERDAY

    @property
    def obs_id(self) -> str:
        """Identifier of one observation's chunk, independent of DM."""
        return f"{self.backend}_{self.day}_{self.chunk:02d}"


@dataclass
class ChunkCandidate:
    """One line of an accelsearch candidate table, plus where it came from."""
    cand: int             # candidate number in the file
    sigma: float
    summed_power: float
    coherent_power: float
    numharm: int
    period_ms: float
    f: float              # Hz, as printed by accelsearch (= r / T)
    r: float              # Fourier bin
    fdot: float           # Hz/s (= z / T^2)
    z: float              # Fourier bins
    accel: float          # m/s^2
    notes: str
    w: float = 0.0        # jerk search only
    chunk: Chunk | None = field(default=None, repr=False)
    parent: int | None = None   # "SL? of Cand N" / "H n of Cand N" -> N

    def key(self) -> tuple:
        """Unique key for this candidate across all files."""
        return (self.chunk.accel_file, self.cand)
