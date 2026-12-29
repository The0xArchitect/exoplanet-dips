"""Size and orbit of candidate c of TOI-7954, from all its dips at once.

Takes about 40 seconds. Use --steps 6000 for a longer, smoother run.
"""
import argparse
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from light import FIRST, ORBIT, RESTART_2025, days_in, trends, window
from dips import EARTHS_PER_SUN, middle_and_error
from fit import Stretch, fit, report

STAR_WIDTH = (1.10, 0.045)      # Suns
STAR_WEIGHT = (1.00, 0.05)      # Suns
STAR_HEAT = (5862, 100)         # kelvin
STAR_DENSITY = (1.06, 0.17)     # g/cm3
LIMB = (0.33, 0.22)             # usual values for a star this warm

args = argparse.ArgumentParser()
args.add_argument("--steps", type=int, default=2000)
steps = args.parse_args().steps

data = []
for month, trip in ((2, 0), (69, 77), (96, 107), (104, 119), (105, 120), (107, 122)):
    when = FIRST + trip * ORBIT
    d = window(month, when)
    if month == 96:             # planet b crosses soon after, so stop before that
        d = d[d.day < when + 0.77]
    step = np.median(np.diff(days_in(month)))
    data.append(Stretch(d.day, d.brightness, when, 5.4, curve=1, exposure=step, weight=d.n / d.n.median(),
                        extra=trends(month, d.day.values, when, d)))

chain = fit(data, FIRST + 77 * ORBIT, ORBIT, 0.0285, LIMB, STAR_DENSITY, density_start=1.06, steps=steps)
print("TOI-7954 c, six dips together. The dip of September 2020 has no usable data.")
k, length, distance = report(chain)

rng = np.random.default_rng(0)
n = len(k)
width, weight = rng.normal(*STAR_WIDTH, n), rng.normal(*STAR_WEIGHT, n)
far = (weight * (chain[:, 1] / 365.25) ** 2) ** (1 / 3)
heat = rng.normal(*STAR_HEAT, n) * np.sqrt(width * 0.00465047 / (2 * far))
for name, v, form in (("width, Earths", k * width * EARTHS_PER_SUN, "%.2f"),
                      ("distance, Earth to Sun = 1", far, "%.3f"),
                      ("rough temperature, kelvin", heat, "%.0f")):
    print(f"  {name:36s}" + " ± ".join(form % x for x in middle_and_error(v)))
