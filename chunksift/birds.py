"""Reading PRESTO .birds files (frequencies zapped before the search).

Each non-comment line is

    freq  width  nharm  grow  bary

and zaps harmonics k = 1..nharm of freq, each over a full width of
width (Hz), or k*width if grow = 1. bary = 1 means freq is barycentric;
bary = 0 means topocentric (e.g. RFI), whose barycentric frequency moves
by up to ~1e-4 f with the Earth's motion, so those windows are widened by
that much. Lines starting with '#' are ignored -- in the Terzan 5 birds
file the binary pulsars are commented out and therefore were not zapped.
"""

from __future__ import annotations

import numpy as np

EARTH_V_OVER_C = 1.0e-4


class Birds:
    def __init__(self, intervals, lines):
        iv = np.array(sorted(intervals)) if intervals else np.zeros((0, 2))
        self.lo, self.hi = iv[:, 0], iv[:, 1]
        self.lines = lines          # the parsed (freq, width, nharm, grow, bary)

    def zapped(self, f: float) -> bool:
        """Was frequency f (Hz, barycentric) removed by this birds file?"""
        i = np.searchsorted(self.lo, f, side="right")
        # Intervals may overlap, so check every interval starting below f
        # whose end is above it (few intervals, so a short scan is fine).
        return bool(np.any(self.hi[:i] >= f))

    def __len__(self):
        return len(self.lines)


def read_birds(path: str) -> Birds:
    intervals, lines = [], []
    with open(path) as fh:
        for raw in fh:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            parts = line.split()
            freq, width = float(parts[0]), float(parts[1])
            nharm = int(parts[2]) if len(parts) > 2 else 1
            grow = len(parts) > 3 and parts[3] == "1"
            bary = len(parts) > 4 and parts[4] == "1"
            lines.append((freq, width, nharm, grow, bary))
            for k in range(1, nharm + 1):
                half = 0.5 * width * (k if grow else 1)
                if not bary:
                    half += EARTH_V_OVER_C * k * freq
                intervals.append((k * freq - half, k * freq + half))
    return Birds(intervals, lines)
