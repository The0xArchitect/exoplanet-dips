"""Could b's dips alone have given c away?

Uses only the 20 dips of b. An unseen body is put somewhere at random, and the
computer walks downhill to the best fit. c's own dips are only used at the end,
to mark the answer.

python b_alone.py               finishes the five fits that worked, about a minute
python b_alone.py --guesses 50  fifty fresh random guesses, a few minutes

In the full hunt, 5 of 3,197 random guesses led to a good fit. The rest got
stuck in poor answers, so a small run will most likely find nothing. The file
data/five_good_fits.csv holds those five as the hunt left them, before the last
steps downhill.
"""
import argparse
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gravity import JUPITER, crossings, nearest, solve

STAR = 1.17
DAY = 4304.2
table = pd.read_csv(HERE / "data/dip_times.csv")
B = table[table.body == "b"][["day", "error_days"]].values
C = table[table.body == "c"].day.values
STEP = np.array([1e-4, 1e-4, 1e-6, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5])


def model(p, start):
    weights = np.exp(p[:2]) * JUPITER / STAR
    return crossings(weights, p[2:4], p[4:6], (p[6:8], p[8:10]), DAY, start - 10, 4371.0,
                     step=min(0.25, p[3] / 30))


def misses(p, start):
    """b's misses in error bars, then mild preferences: near-round orbits, b near half a Jupiter."""
    bad = np.full(26, 1e3)
    if (not np.isfinite(p).all() or not 7.3 < p[2] < 7.8 or not 1 < p[3] < 120 or abs(p[3] / p[2] - 1) < 0.01
            or not -7 < p[0] < 3 or not -9 < p[1] < 4.2 or max(np.hypot(*p[6:8]), np.hypot(*p[8:10])) > 0.6):
        return bad
    b = model(p, start)[0]
    if len(b) < 4 or not np.isfinite(b).all():
        return bad
    use = B[:, 0] > start
    r = np.zeros(26)
    r[:20] = np.where(use, (B[:, 0] - nearest(b, B[:, 0])) / B[:, 1], 0)
    r[20:24] = p[6:10] / 0.1
    r[24] = (p[0] - np.log(0.5)) / 1.5
    r[25] = p[1] / 3
    return r


def score(p, start):
    return (misses(p, start)[:20] ** 2).sum()


def finish(p):
    """Up to 80 more steps downhill with all 20 dips of b."""
    return solve(lambda v: misses(v, 1465.0), p, STEP, 80)[0]


def hunt(p):
    """Fit the 2026 dips first, then add 2024 and 2025, then 2018. None if it gets stuck."""
    for start, limit in ((4200.0, 30), (3650.0, 150)):
        p, _, _ = solve(lambda v: misses(v, start), p, STEP, 14)
        if score(p, start) > limit:
            return None
    return finish(p)


def random_guess(rng):
    while True:
        orbit = np.exp(rng.uniform(np.log(1.5), np.log(80)))
        if abs(orbit / 7.53 - 1) > 0.12:
            break
    ovals = rng.rayleigh(rng.choice([0.02, 0.06, 0.15]), 4) * rng.choice([-1, 1], 4)
    return np.r_[np.log(10 ** rng.uniform(-1, 0.6)), np.log(10 ** rng.uniform(-1.5, 1.3)),
                 7.55 + rng.normal(0, 0.03), orbit, DAY, DAY + rng.uniform(-0.5, 0.5) * orbit, ovals]


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--guesses", type=int, default=0)
    args.add_argument("--seed", type=int, default=1)
    args = args.parse_args()
    with Pool() as pool:
        if args.guesses:
            rng = np.random.default_rng(args.seed)
            guesses = [random_guess(rng) for _ in range(args.guesses)]
            first = [g[3] for g in guesses]
            answers = pool.map(hunt, guesses, chunksize=1)
        else:
            saved = pd.read_csv(HERE / "data/five_good_fits.csv").values
            first = saved[:, 0]
            answers = pool.map(finish, saved[:, 1:], chunksize=1)

    print("First guess   Answer   Weight     Score for b's 20 dips")
    print("(days)        (days)   (Jupiters)")
    good = []
    for orbit, p in zip(first, answers):
        if p is None:
            print(f"{orbit:6.1f}        stuck")
            continue
        s = score(p, 1465.0)
        print(f"{orbit:6.1f}        {p[3]:.2f}    {np.exp(p[1]):.2f}       {s:.1f}")
        if s < 20:
            good.append((s, p))
    if good:
        orbits = [p[3] for _, p in good]
        weights = [np.exp(p[1]) for _, p in good]
        print(f"\n{len(good)} good. The unseen body goes round in {min(orbits):.2f} to {max(orbits):.2f} days "
              f"and weighs {min(weights):.1f} to {max(weights):.1f} Jupiters.")
        print("With c's own dips included: 15.52 days and 1.67 Jupiters.")
        p = min(good, key=lambda x: x[0])[1]
        off = 24 * (C - nearest(model(p, 1465.0)[1], C))
        print("The best one misses c's ten real dips by", ", ".join(f"{x:+.1f}" for x in off), "hours.")
