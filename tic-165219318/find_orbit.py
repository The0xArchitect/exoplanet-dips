"""Which orbit fits TIC 165219318?

Two full dips, 2,119.26 days apart. The body made a whole number of trips in
between. This tries every whole number, drops the orbits that TESS rules out,
then asks Gaia about the ones left.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import depth_at, hours_from_dip, scatter

DIP_2020, DIP_2026 = 2147.6474, 4266.9033
LENGTH = 5.6        # hours
DEPTH = 0.0070

tess = pd.read_csv(HERE / "data/tess_all.csv")
gaia = pd.read_csv(HERE / "data/gaia.csv")
months = {s: (g.day.values, g.change.values) for s, g in tess.groupby("sector")}
first, last = tess.day.min(), tess.day.max()


def empty_dates(orbit):
    """Days when a dip was due, TESS had a good view, and the star stayed bright."""
    found = []
    for k in range(int((first - DIP_2020) / orbit) - 1, int((last - DIP_2020) / orbit) + 2):
        when = DIP_2020 + k * orbit
        if min(abs(when - DIP_2020), abs(when - DIP_2026)) < 0.25:
            continue
        for day, change in months.values():
            if day[0] - 0.3 < when < day[-1] + 0.3:
                depth = depth_at(day, change, when, LENGTH)
                if depth is not None and depth < 0.4 * DEPTH:
                    found.append(round(when, 2))
    return found


gap = DIP_2026 - DIP_2020
left = [n for n in range(1, 141) if not empty_dates(gap / n)]
print(f"{gap:.2f} days between the two full dips")
print(f"{len(left)} orbits left after TESS:", ", ".join(f"{gap / n:.2f}" for n in left))

spread = scatter(gaia.g_change)
low = gaia[gaia.g_change < -0.5 * DEPTH]
print(f"\nGaia: {len(gaia)} readings, each good to about {100 * spread:.2f}%. The low ones:")
for r in low.itertuples():
    print(f"  day {r.day:.3f}: {-100 * r.g_change:.2f}% fainter")

print("\nHow far each low reading is from a due dip, in hours. Under 2.8 is inside the dip.")
for n in left:
    hours = hours_from_dip(low.day.values, DIP_2026, gap / n)
    mark = "  <- all inside" if np.all(np.abs(hours) < LENGTH / 2) else ""
    if mark or n <= 3:
        print(f"  {gap / n:9.3f} days:", np.round(hours, 1), mark)

print("\nHalf that orbit fits Gaia too. TESS says no, the star was bright on days",
      empty_dates(gap / 122))
print("(Day 4214.79 was a noisy one, so the paper leaves it out and counts five.)")

# Slide both TESS dips by a random amount and see how often any orbit on the
# list still catches the low Gaia readings.
rng = np.random.default_rng(1)
tries = 20000
hits = 0
for slide in rng.uniform(-300, 300, tries):
    for n in left:
        hours = hours_from_dip(low.day.values, DIP_2026 + slide, gap / n)
        if np.all(np.abs(hours) < LENGTH / 2):
            hits += 1
            break
print(f"\nA clock with a random start catches all three low readings {100 * hits / tries:.2f}% of the time.")
