"""Small helpers used by all four folders.

Days are always BJD (TDB) minus 2,457,000, the running count TESS uses.
Brightness changes are fractions: -0.007 means 0.7% fainter.
"""
import batman
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time, TimeDelta
import astropy.units as u

DAY0 = 2457000
EARTHS_PER_SUN = 109.08     # the Sun's width in Earth widths
G = 6.674e-8                # cm^3 / g / s^2


def scatter(x):
    """Typical spread of the values. Ignores the odd wild one."""
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def hours_from_dip(day, middle, orbit):
    """How far each day is from the nearest dip, in hours."""
    return ((day - middle + orbit / 2) % orbit - orbit / 2) * 24


def star_widths(orbit, density):
    """Distance from the star in star radii, for a round orbit. density in g/cm3."""
    return (G * density * (orbit * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)


def dip_hours(orbit, size, height, distance):
    """Length of a dip from first touch to last touch, in hours."""
    chord = np.sqrt(np.clip((1 + size) ** 2 - height ** 2, 0, None))
    return 24 * orbit / np.pi * np.arcsin(np.clip(chord / distance, 0, 1))


def dip_curve(day, middle, orbit, size, height, distance, limb, exposure=10 / 1440):
    """Brightness of the star (1 = normal) while a dark ball crosses it.

    size      width of the ball compared with the star
    height    how far from the star's centre it crosses, 0 = middle, 1 = edge
    distance  distance from the star, in star radii
    limb      two numbers for how much dimmer the star's edge looks
    """
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a = 0.0, orbit, size, distance
    p.inc = np.degrees(np.arccos(min(height / distance, 1)))
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(limb), "quadratic"
    x = hours_from_dip(np.asarray(day), middle, orbit) / 24
    out = np.ones(len(x))
    near = np.abs(x) < 0.4
    if near.any():
        fine = 5 if exposure > 0.001 else 1
        model = batman.TransitModel(p, x[near], supersample_factor=fine, exp_time=exposure)
        out[near] = model.light_curve(p)
    return out


def depth_at(day, change, when, length):
    """How much light is missing around one moment. None if TESS wasn't watching.

    Compares the middle of the expected dip with the quiet time on both sides.
    """
    half = length / 48
    step = max(10 / 1440, np.median(np.diff(day)))
    inside = np.abs(day - when) < 0.8 * half
    if inside.sum() < 0.35 * (1.6 * half / step):
        return None
    away = np.abs(day - when)
    outside = (away > 1.15 * half) & (away < 1.15 * half + 0.6)
    level = np.median(change[outside]) if outside.sum() >= 20 else 0.0
    return level - np.mean(change[inside])


def indian_time(day, ra, dec):
    """Clock time in India when the dip's middle reaches Earth."""
    t = Time(day + DAY0, format="jd", scale="tdb",
             location=EarthLocation.from_geodetic(77 * u.deg, 10 * u.deg))
    star = SkyCoord(ra * u.deg, dec * u.deg)
    seen = t - t.light_travel_time(star)
    return (seen.utc + TimeDelta(5.5 * 3600, format="sec")).strftime("%d %b %Y %H:%M")


def middle_and_error(samples):
    lo, mid, hi = np.percentile(samples, [15.87, 50, 84.13])
    return mid, (hi - lo) / 2
