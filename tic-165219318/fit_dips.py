"""Size and orbit of the TIC 165219318 candidate, from two TESS dips and Gaia.

Takes about 20 seconds. Use --steps 7000 for a longer, smoother run.
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from dips import EARTHS_PER_SUN, middle_and_error, scatter
from fit import Stretch, fit, report

STAR_WIDTH = (0.872, 0.03)      # Suns
STAR_WEIGHT = (0.92, 0.06)      # Suns
STAR_DENSITY = (1.95, 0.20)     # g/cm3
STAR_HEAT = (5430, 100)         # kelvin
LIMB = (0.33, 0.22)             # usual values for a star this warm

args = argparse.ArgumentParser()
args.add_argument("--steps", type=int, default=2500)
steps = args.parse_args().steps

tess = pd.read_csv(HERE / "data/tess_dips.csv")
gaia = pd.read_csv(HERE / "data/gaia.csv")
data = []
for sector, middle in ((31, 2147.6474), (107, 4266.9033)):
    d = tess[tess.sector == sector]
    data.append(Stretch(d.day, d.brightness, middle, 5.6, curve=2))
# Gaia's own error is too small for this star. Its readings really scatter by 0.13%.
noise = np.sqrt(scatter(gaia.g_change) ** 2 - np.median(gaia.g_error) ** 2)
data.append(Stretch(gaia.day, 1 + gaia.g_change, 1383.0, 5.6, curve=0,
                    error=np.hypot(gaia.g_error, noise), exposure=0.0005,
                    limb_shift=0.09, forgive=True))

chain = fit(data, 4266.9033, 34.7419, 0.08, LIMB, STAR_DENSITY, density_start=1.95, steps=steps)
print("TIC 165219318, the two full TESS dips plus all Gaia readings")
k, length, distance = report(chain)

rng = np.random.default_rng(0)
n = len(k)
width = rng.normal(*STAR_WIDTH, n)
weight = rng.normal(*STAR_WEIGHT, n)
orbit = chain[:, 1]
far = (weight * (orbit / 365.25) ** 2) ** (1 / 3)
heat = rng.normal(*STAR_HEAT, n) * np.sqrt(width * 0.00465047 / (2 * far))
wobble = 28.4329 * (orbit / 365.25) ** (-1 / 3) * weight ** (-2 / 3)
for name, v, form in (("width, Earths", k * width * EARTHS_PER_SUN, "%.1f"),
                      ("distance, Earth to Sun = 1", far, "%.3f"),
                      ("rough temperature, kelvin", heat, "%.0f"),
                      ("star's wobble for 1 Jupiter, m/s", wobble, "%.0f")):
    print(f"  {name:36s}" + " ± ".join(form % x for x in middle_and_error(v)))
