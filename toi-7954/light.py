"""Reads the TOI-7954 brightness data and measures how much light is missing at any moment."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import dip_curve, scatter

FIRST, SECOND = 1363.1095, 3199.2081    # the clear dips of 2018 and 2023
ORBIT = 23.8454
DEPTH = 0.0009
RESTART_2025 = 3914.4064                # TESS restarted just before this dip was due
MONTHS = (2, 29, 69, 96, 104, 105, 107)
SHAPE = dict(size=0.0284, height=0.39, distance=32.05, limb=(0.33, 0.22))

table = pd.read_csv(HERE / "data/tess_all.csv")
DATA = {m: g for m, g in table.groupby("sector")}


def days_in(month):
    return DATA[month].day.values


def trends(month, day, when, frame):
    """Things other than a dip that moved the brightness."""
    if month == 104:                                    # star at the edge of the chip
        x, y = frame.shake_x.values, frame.shake_y.values
        return [x - x.mean(), y - y.mean(), x ** 2 - (x ** 2).mean()]
    if month == 96 and abs(when - 3914.57) < 0.25:      # the camera settling down
        return [np.exp(-(day - RESTART_2025) / 0.03), np.exp(-(day - RESTART_2025) / 0.08)]
    return []


def window(month, when, half=0.8):
    d = DATA[month]
    if month == 96 and abs(when - 3914.57) < 0.25:
        return d[(d.day > RESTART_2025 - 0.001) & (d.day < when + 1.6)]
    return d[np.abs(d.day - when) < half]


def measure(month, when):
    """Depth, its error, and how much of the dip was caught (0 to 1)."""
    d = window(month, when)
    day, y = d.day.values, d.brightness.values
    step = np.median(np.diff(days_in(month)))
    share = min(1, (np.abs(day - when) < 0.113).sum() * step / 0.226)
    if share < 0.45 or len(day) * step < 0.45:
        return np.nan, np.nan, share
    dip = (dip_curve(day, when, ORBIT, exposure=step, **SHAPE) - 1) / (SHAPE["size"] ** 2 * 1.16)
    columns = [dip, np.ones(len(day)), day - when] + trends(month, day, when, d)
    fit = np.column_stack(columns)
    size = np.abs(fit).max(0)
    if size[0] == 0:
        return np.nan, np.nan, share
    fit = fit / size
    keep = np.ones(len(day), bool)
    for _ in range(4):
        best = np.linalg.lstsq(fit[keep], y[keep], rcond=None)[0]
        rest = y - fit @ best
        keep = np.abs(rest) < 4 * scatter(rest[keep])
    error = np.sqrt(np.linalg.pinv(fit[keep].T @ fit[keep])[0, 0]) * rest[keep].std()
    return best[0] / size[0], error / size[0], share
