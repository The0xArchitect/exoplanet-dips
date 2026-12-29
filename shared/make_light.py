"""Makes a brightness curve for one star straight from NASA's TESS pictures.

    python shared/make_light.py 57.061857 -40.359022 107

The numbers are the star's position in degrees and the TESS sector, which is the
month of pictures to use. Downloads a small cut-out (tens of megabytes) from
NASA's public archive and writes light_s107.csv in the folder you run it from.

This is the simple version. It adds up the pixels on the star and takes away the
sky. The curves in the data folders also had wobbles shared by other stars on
the chip removed, so they are a little cleaner.
"""
import io
import sys
import urllib.parse
import urllib.request
import zipfile
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

SITE = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
BAD_FLAGS = 1 | 2 | 4 | 8 | 32 | 128 | 16384    # shaking, stray light and similar trouble


def download(ra, dec, sector, size=15):
    ask = urllib.parse.urlencode(dict(ra=ra, dec=dec, y=size, x=size, sector=sector))
    with urllib.request.urlopen(SITE + ask, timeout=600) as r:
        pack = zipfile.ZipFile(io.BytesIO(r.read()))
    return fits.open(io.BytesIO(pack.read(pack.namelist()[0])))


def brightness(pictures, ra, dec, minutes=10):
    d = pictures[1].data
    x0, y0 = WCS(pictures[2].header).all_world2pix(ra, dec, 0)
    flux, day = d["FLUX"].astype(float), d["TIME"].astype(float)
    good = np.isfinite(day) & (day > 0) & ((d["QUALITY"] & BAD_FLAGS) == 0) & (np.nansum(flux, (1, 2)) != 0)
    day, flux = day[good], flux[good]

    step = np.median(np.diff(day)) * 1440
    if step < minutes:                      # average short exposures into 10 minute ones
        group = np.floor((day - day[0]) * 1440 / minutes + 1e-3).astype(int)
        keep = [np.flatnonzero(group == g) for g in np.unique(group)]
        keep = [k for k in keep if len(k) >= minutes / step / 2]
        day, flux = np.array([day[k].mean() for k in keep]), np.array([flux[k].mean(0) for k in keep])

    y, x = np.mgrid[:flux.shape[1], :flux.shape[2]]
    far = np.hypot(x - x0, y - y0)
    usual = np.median(flux, 0)
    sky = (far > 3.5) & (usual < np.percentile(usual[far > 3.5], 30))
    # the sky is a tilted plane, fitted again for every picture
    plane = np.column_stack([np.ones(sky.sum()), x[sky] - x0, y[sky] - y0])
    a, b, c = np.linalg.pinv(plane) @ flux[:, sky].T
    flux = flux - (a[:, None, None] + b[:, None, None] * (x - x0) + c[:, None, None] * (y - y0))
    star = flux[:, far <= 1.5].sum(1)
    return pd.DataFrame(dict(day=day, brightness=star / np.median(star)))


if __name__ == "__main__":
    ra, dec, sector = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    light = brightness(download(ra, dec, sector), ra, dec)
    light.to_csv(f"light_s{sector}.csv", index=False, float_format="%.6f")
    print(f"light_s{sector}.csv: {len(light)} readings, day {light.day.min():.1f} to {light.day.max():.1f}")
