"""Which orbit fits body B of TIC 17551456?

B crossed the star on 6 January and 5 December 2026, 333.19 days apart. This
tries every whole number of trips in between, first with TESS and then with
Gaia. At the end it finds the shortest orbit that body A could have.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import depth_at, hours_from_dip, scatter

B1, B2 = 4046.6868, 4379.8756
A = 4374.927
B_LENGTH, B_DEPTH = 7.13, 0.0099
A_LENGTH, A_DEPTH = 8.1, 0.0083

tess = pd.read_csv(HERE / "data/tess_all.csv")
gaia = pd.read_csv(HERE / "data/gaia.csv")
months = {s: (g.day.values, g.change.values) for s, g in tess.groupby("sector")}
first, last = tess.day.min(), tess.day.max()


def empty_dates(start, orbit, length, depth, skip):
    """Days when a dip was due, TESS had a good view, and the star stayed bright."""
    found = []
    for k in range(int((first - start) / orbit) - 1, int((last - start) / orbit) + 2):
        when = start + k * orbit
        if min(abs(when - s) for s in skip) < 0.25:
            continue
        for day, change in months.values():
            if day[0] - 0.3 < when < day[-1] + 0.3:
                seen = depth_at(day, change, when, length)
                if seen is not None and seen < 0.4 * depth:
                    found.append(round(when, 2))
    return found


gap = B2 - B1
left = [n for n in range(1, 80) if not empty_dates(B1, gap / n, B_LENGTH, B_DEPTH, (B1, B2))]
print(f"{gap:.2f} days between B's two dips")
print(f"{len(left)} orbits left after TESS:", ", ".join(f"{gap / n:.2f}" for n in left))
print("Next one down,", f"{gap / 6:.2f} days, had no dip on days",
      empty_dates(B1, gap / 6, B_LENGTH, B_DEPTH, (B1, B2)))

good = gaia[np.abs(gaia.g_change) < 0.05]
low = good[(good.g_change < -0.5 * B_DEPTH) & (good.blue_change < -0.5 * B_DEPTH)]
print(f"\nGaia: {len(gaia)} readings, typical spread {100 * scatter(gaia.g_change):.2f}%. The low ones:")
for r in low.itertuples():
    print(f"  day {r.day:.3f}: {-100 * r.g_change:.2f}% fainter")

print("\nGaia readings that fall inside a due dip, for each orbit:")
for n in left:
    hours = hours_from_dip(good.day.values, B1, gap / n)
    inside = np.abs(hours) < 0.95 * B_LENGTH / 2
    seen = [f"day {d:.2f} {'low' if c < -0.5 * B_DEPTH else 'NORMAL'}"
            for d, c in zip(good.day[inside], good.g_change[inside])]
    print(f"  {gap / n:7.3f} days:", ", ".join(seen) or "Gaia never looked")

print(f"\nFrom TESS alone:       {gap / 5:.3f} days")
print(f"Back to Gaia in 2016:  {(B1 - low.day.mean()) / 54:.3f} days")

for orbit in np.arange(20, 200, 0.05):
    clash = empty_dates(A, orbit, A_LENGTH, A_DEPTH, (A,))
    back = hours_from_dip(np.array([B1, B2]), A, orbit)
    if not clash and np.all(np.abs(back) > 5):
        print(f"\nShortest orbit A could have: about {orbit:.0f} days")
        break
