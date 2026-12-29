"""Do two bodies pulling on each other explain the 30 dips of TOI-7535?

Fits three explanations, hides the ten newest dips as a test, looks back at two
old Gaia readings, and prints the next dips. Takes about 20 seconds.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import indian_time
from gravity import JUPITER, crossings, nearest, solve

STAR = 1.17                     # Suns, the starting value
STAR_FITTED = (1.20, 0.07)      # Suns, once dip lengths are fitted too
DAY = 4300.0                    # 16 September 2026
RA, DEC = 96.653708, -18.922747

table = pd.read_csv(HERE / "data/dip_times.csv")
B, C = [table[table.body == n][["day", "error_days"]].values for n in "bc"]
START = np.array([np.log(0.49 * JUPITER / STAR), np.log(1.67 * JUPITER / STAR),
                  7.5964, 15.5159, 4296.6161, 4293.5176, 0.05, 0.0, 0.007, 0.0])
STEP = np.array([1e-4, 1e-4, 1e-6, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5])


def model(p, start=1464.0, stop=4371.0, **more):
    return crossings(np.exp(p[:2]), p[2:4], p[4:6], (p[6:8], p[8:10]), DAY, start, stop, **more)


def misses(p, b=B, c=C):
    """How far each dip is from its predicted time, in error bars."""
    if max(np.hypot(*p[6:8]), np.hypot(*p[8:10])) > 0.6 or np.max(p[:2]) > -2:
        return np.full(len(b) + len(c) + 4, 1e3)
    mb, mc = model(p, start=min(b[0, 0], c[0, 0]) - 5)
    return np.concatenate([(b[:, 0] - nearest(mb, b[:, 0])) / b[:, 1],
                           (c[:, 0] - nearest(mc, c[:, 0])) / c[:, 1],
                           p[6:10] / 0.1])      # a mild push towards round orbits


def line_score(count, dips, wave=None):
    """Score of an even clock, with or without a smooth wave of the given length."""
    t, e = dips.T
    columns = [np.ones(len(t)), count]
    if wave:
        columns += [np.sin(2 * np.pi * t / wave), np.cos(2 * np.pi * t / wave)]
    M = np.column_stack(columns)
    fix = np.linalg.lstsq(M / e[:, None], t / e, rcond=None)[0]
    return (((t - M @ fix) / e) ** 2).sum(), fix


if __name__ == "__main__":
    best, _, errors = solve(misses, START, STEP)
    score = (misses(best)[:30] ** 2).sum()
    mb, mc = model(best, start=1400, stop=4400)
    trips_b, trips_c = [np.array([np.abs(m - t).argmin() for t in d[:, 0]]) for m, d in ((mb, B), (mc, C))]

    steady = line_score(trips_b, B)[0] + line_score(trips_c, C)[0]
    waves = min(line_score(trips_b, B, w)[0] + line_score(trips_c, C, w)[0] for w in np.arange(190, 260, 0.25))
    print("How badly three explanations miss the 30 dips (lower is better)")
    print(f"  each body keeps steady time       {steady:9,.0f}")
    print(f"  each body has its own smooth wave {waves:9,.0f}")
    print(f"  both bodies pull on each other    {score:9.1f}")

    ratio = np.exp(best[:2])
    print("\nWeights, in Jupiters            b       c")
    print("  star at %.2f Suns          %5.2f   %5.2f" % (STAR, *(ratio * STAR / JUPITER)))
    print("  star at %.2f Suns          %5.2f   %5.2f" % (STAR_FITTED[0], *(ratio * STAR_FITTED[0] / JUPITER)))
    print("  error, mostly from the star %5.2f   %5.2f" % tuple(ratio * STAR_FITTED[1] / JUPITER))
    print(f"\nOrbit of c in September 2026: {best[3]:.2f} days")
    for name, m in (("b", mb), ("c", mc)):
        print(f"Average orbit of {name}: {np.polyfit(np.arange(len(m)), m, 1)[0]:.3f} days")

    print("\nHide the ten dips of October and November 2026, then predict them")
    old_b, old_c = B[B[:, 0] < 4314.5], C[C[:, 0] < 4314.5]
    blind, _, _ = solve(lambda p: misses(p, old_b, old_c), START, STEP)
    pb, pc = model(blind, start=1464)
    for name, m, d in (("b", pb, B), ("c", pc, C)):
        new = d[d[:, 0] > 4314.5, 0]
        print(f"  {name}: off by", ", ".join(f"{x:+.0f}" for x in 1440 * (new - nearest(m, new))), "minutes")

    print("\nTwo old Gaia readings, and the nearest dip the TESS fit predicts")
    gaia = pd.read_csv(HERE / "data/gaia.csv")
    back = model(best, start=-110)
    for when in (856.189, 1461.328):
        g = gaia.iloc[np.abs(gaia.day - when).argmin()]
        far = [24 * (g.day - nearest(m, np.array([g.day]))[0]) for m in back]
        who = int(np.argmin(np.abs(far)))
        print(f"  day {g.day:.3f}: {-100 * g.g_change:.2f}% fainter, {abs(far[who]):.1f} hours "
              f"{'after' if far[who] > 0 else 'before'} the middle of a dip of {'bc'[who]}")

    print("\nNext dips, Indian time, give or take an hour")
    ahead = model(best, start=4290, stop=4445)
    for name, m in zip("bc", ahead):
        print(f"  {name}:", ", ".join(indian_time(t, RA, DEC) for t in m[m > 4406]))
