"""Which orbit fits candidate c of TOI-7954?

Two clear dips, in 2018 and 2023, 1,836.10 days apart. This tries every whole
number of trips in between and checks each due date against the pictures.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from light import DEPTH, FIRST, MONTHS, SECOND, days_in, measure

gap = SECOND - FIRST
noise = {}
for m in MONTHS:                # how much a "dip" jumps around where none is due
    day = days_in(m)
    free = [measure(m, x) for x in np.arange(day[0] + 0.3, day[-1] - 0.3, 0.1)
            if abs((x - FIRST + 12) % 23.8454 - 12) > 0.35]
    ratio = np.array([d / e for d, e, share in free if share > 0.8 and np.isfinite(d)])
    noise[m] = max(1.0, 1.4826 * np.median(np.abs(ratio - np.median(ratio))))

rows = []
for n in range(1, 260):
    orbit = gap / n
    for m in MONTHS:
        day = days_in(m)
        for k in range(int((day[0] - FIRST) / orbit) - 1, int((day[-1] - FIRST) / orbit) + 2):
            when = FIRST + k * orbit
            if k in (0, n) or not day[0] - 0.05 < when < day[-1] + 0.05:
                continue
            depth, error, share = measure(m, when)
            if not np.isfinite(depth):
                continue
            error *= noise[m]
            empty = (DEPTH - depth) / error > 3 and depth / error < 2.5 and share > 0.6
            rows.append((n, orbit, m, when, depth, error, empty))
due = pd.DataFrame(rows, columns="trips orbit month day depth error empty".split())


def left_after(months):
    out = set(due.loc[due["empty"] & due.month.isin(months), "trips"])
    return [n for n in range(1, 260) if n not in out]


early = left_after((2, 29, 69))
mid = left_after((2, 29, 69, 96))
short = [n for n in mid if gap / n < 92]
late = left_after(MONTHS)
print(f"{gap:.2f} days between the two clear dips")
print(f"Orbits left after 2018 to 2023:   {len(early)}")
print(f"Orbits left after August 2025:    {len(mid)}, of which {len(short)} are under 92 days")

CLEAR = (4224.56, 4272.25)      # the two clear dips of 2026
fits = []
for n in late:
    miss = [min(abs(FIRST + k * gap / n - c) for k in range(0, 6 * n)) for c in CLEAR]
    if n in mid and max(miss) < 0.1:
        fits.append(n)
print("Orbits that also explain both clear 2026 dips:",
      ", ".join(f"{gap / n:.3f} days ({n} trips)" for n in fits))

print("\nLight missing at each date that orbit calls for:")
orbit = gap / fits[0]
for m in MONTHS:
    day = days_in(m)
    for k in range(0, 130):
        when = FIRST + k * orbit
        if day[0] - 0.05 < when < day[-1] + 0.05:
            depth, error, share = measure(m, when)
            text = (f"{100 * depth:.3f} ± {100 * error * noise[m]:.3f}%" if np.isfinite(depth)
                    else "only the end was visible")
            print(f"  TESS month {m:3d}, day {when:.2f}: {text}")
