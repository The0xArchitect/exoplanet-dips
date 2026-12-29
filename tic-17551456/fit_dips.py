"""Size and length of the three dips of TIC 17551456, and whether they match.

Each reading comes with four "chip" columns. They hold the brightness wobbles
shared by other stars on the same camera chip, so the fit can remove them.
Takes about 40 seconds. Use --steps 6000 for a longer, smoother run.
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import EARTHS_PER_SUN, middle_and_error
from fit import Stretch, fit, report

STAR_WIDTH = (0.89, 0.03)       # Suns
STAR_WEIGHT = (0.97, 0.06)      # Suns
STAR_HEAT = (5700, 130)         # kelvin
NEIGHBOURS = (1.08, 0.015)      # 8% of the light in the picture is from other stars
LIMB = (0.30, 0.22)             # usual values for a star this warm
MIDDLE = {"B1": 4046.6868, "A": 4374.927, "B2": 4379.8756}
ORBIT_B = 66.6378
ORBIT_A = 133.0                 # a stand-in, only the length of A's dip is known

args = argparse.ArgumentParser()
args.add_argument("--steps", type=int, default=2000)
steps = args.parse_args().steps
tess = pd.read_csv(HERE / "data/tess_dips.csv")


def stretch(name, length):
    d = tess[tess.dip == name]
    for other, day in MIDDLE.items():       # A and B2 are five days apart
        if other != name:
            d = d[np.abs(d.day - day) > 0.3]
    chips = [d[f"chip{i}"] for i in range(1, 5)]
    return Stretch(d.day, d.brightness, MIDDLE[name], length, curve=2, extra=chips)


rng = np.random.default_rng(0)
RESULT = {}
for title, names, orbit, size, length in (
        ("B, 6 January 2026", ["B1"], ORBIT_B, 0.095, 7.2),
        ("B, 5 December 2026", ["B2"], ORBIT_B, 0.095, 7.2),
        ("B, both dips together", ["B1", "B2"], ORBIT_B, 0.095, 7.2),
        ("A, 30 November 2026", ["A"], ORBIT_A, 0.088, 8.1)):
    data = [stretch(n, length) for n in names]
    if len(names) == 1:
        chain = fit(data, MIDDLE[names[0]], orbit, size, LIMB, orbit_free=False, steps=steps)
    else:
        chain = fit(data, MIDDLE["B2"], orbit, size, LIMB, steps=steps)
    print("\n" + title)
    k, hours, distance = report(chain)
    width = k * rng.normal(*STAR_WIDTH, len(k)) * EARTHS_PER_SUN * np.sqrt(rng.normal(*NEIGHBOURS, len(k)))
    print(f"  {'width, Earths':36s}" + " ± ".join("%.1f" % x for x in middle_and_error(width)))
    RESULT[title[0] + names[0]] = (k, hours)

gap = np.median(RESULT["AA"][1]) - np.median(RESULT["BB2"][1])
print(f"\nA's dip is {gap:.1f} hours longer than B's December dip and "
      f"{100 * (1 - np.median(RESULT['AA'][0] ** 2) / np.median(RESULT['BB2'][0] ** 2)):.0f}% shallower.")

n = 20000
weight, width = rng.normal(*STAR_WEIGHT, n), rng.normal(*STAR_WIDTH, n)
far = (weight * (ORBIT_B / 365.25) ** 2) ** (1 / 3)
heat = rng.normal(*STAR_HEAT, n) * np.sqrt(width * 0.00465047 / (2 * far))
wobble = 28.4329 * (ORBIT_B / 365.25) ** (-1 / 3) * weight ** (-2 / 3)
print("\nB, from its orbit")
for name, v, form in (("distance, Earth to Sun = 1", far, "%.2f"),
                      ("rough temperature, kelvin", heat, "%.0f"),
                      ("star's wobble for 1 Jupiter, m/s", wobble, "%.0f"),
                      ("star's wobble for 13 Jupiters, m/s", 13 * wobble, "%.0f")):
    print(f"  {name:36s}" + " ± ".join(form % x for x in middle_and_error(v)))
