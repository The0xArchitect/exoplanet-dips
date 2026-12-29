"""Fit the shape of a dip: how wide the body is, how long it takes to cross, when.

Each stretch of data has its own slow drift (and sometimes telescope shaking).
The drift is worked out again for every trial dip, so it can't hide a mistake.
"""
import emcee
import numpy as np
from dips import dip_curve, dip_hours, middle_and_error, scatter, star_widths

LIMB_ERROR = 0.08


class Stretch:
    """One stretch of brightness readings around a dip.

    extra     other things that moved the brightness, one column each
    error     None works it out from the quiet part of the data
    """

    def __init__(self, day, brightness, middle, length, curve=1, extra=(), error=None,
                 exposure=10 / 1440, limb_shift=0.0, forgive=False, weight=None):
        self.day = np.asarray(day, float)
        y = np.asarray(brightness, float)
        x = (self.day - middle) / np.ptp(self.day)
        columns = [x ** k for k in range(curve + 1)] + [np.asarray(c, float) for c in extra]
        table = np.column_stack(columns)
        table = table / np.abs(table).max(0)
        quiet = np.abs(self.day - middle) > length / 48 + 0.02
        keep = np.ones(len(y), bool)
        weight = np.ones(len(y)) if weight is None else np.asarray(weight, float)
        if error is None:
            for _ in range(4):
                use = quiet & keep
                fix = np.linalg.lstsq(table[use], y[use], rcond=None)[0]
                rest = y - table @ fix
                keep = ~quiet | (np.abs(rest) < 4 * scatter(rest[use]))
            r = rest[quiet & keep]
            blocks = len(r) // 6
            slow = np.std(r[:blocks * 6].reshape(blocks, 6).mean(1)) * np.sqrt(6) / np.std(r)
            error = np.std(r) * max(1.0, slow)
        self.error = np.broadcast_to(np.asarray(error, float), y.shape)[keep] / np.sqrt(weight[keep])
        self.day, self.y, table = self.day[keep], y[keep], table[keep]
        self.q = np.linalg.qr(table / self.error[:, None])[0]
        self.exposure, self.limb_shift, self.forgive = exposure, limb_shift, forgive

    def misfit(self, curve):
        r = (self.y - (curve - 1)) / self.error
        r = r - self.q @ (self.q.T @ r)
        return np.minimum(r * r, 16).sum() if self.forgive else r @ r


def fit(stretches, middle, orbit, size, limb, density=None, orbit_free=True,
        density_start=1.4, steps=2500, walkers=28, seed=0):
    """Returns the samples: middle, orbit, size, height, ln(density), limb, limb.

    density   (value, error) in g/cm3 from the star's size and weight, or None
    """
    start = np.array([middle, orbit, size, 0.3, np.log(density_start), *limb])
    step = np.array([2e-3, 1e-4 if orbit_free else 0, 0.03 * size, 0.12, 0.08, 0.04, 0.04])

    def score(v):
        when, period, k, height, ln_rho, u1, u2 = v
        if not (0 < k < 0.3 and 0 <= height < 1 + k and -4 < ln_rho < 4):
            return -np.inf
        if u1 < 0 or u1 + u2 > 1 or abs(when - middle) > 0.2:
            return -np.inf
        distance = star_widths(period, np.exp(ln_rho))
        if height >= distance:
            return -np.inf
        total = ((u1 - limb[0]) ** 2 + (u2 - limb[1]) ** 2) / LIMB_ERROR ** 2
        if density:
            total += ((np.exp(ln_rho) - density[0]) / density[1]) ** 2 - 2 * ln_rho
        for s in stretches:
            total += s.misfit(dip_curve(s.day, when, period, k, height, distance,
                                        (u1 + s.limb_shift, u2), s.exposure))
        return -0.5 * total

    rng = np.random.default_rng(seed)
    first = []
    while len(first) < walkers:
        v = start + step * rng.normal(size=7)
        v[3] = abs(v[3])
        if np.isfinite(score(v)):
            first.append(v)
    free = [i for i in range(7) if orbit_free or i != 1]

    def score_free(w):
        v = start.copy()
        v[free] = w
        return score(v)

    np.random.seed(seed)
    sampler = emcee.EnsembleSampler(walkers, len(free), score_free,
                                    moves=[(emcee.moves.DEMove(), 0.7), (emcee.moves.StretchMove(), 0.3)])
    sampler.run_mcmc(np.array(first)[:, free], steps)
    out = np.tile(start, (walkers * (steps - steps // 3), 1))
    out[:, free] = sampler.get_chain(discard=steps // 3, flat=True)
    return out


def report(samples):
    when, orbit, k, height, ln_rho = samples[:, :5].T
    distance = star_widths(orbit, np.exp(ln_rho))
    length = dip_hours(orbit, k, height, distance)
    show = lambda name, v, form: print(f"  {name:36s}" + " ± ".join(form % x for x in middle_and_error(v)))
    show("middle of the dip, day", when, "%.4f")
    if np.ptp(orbit) > 0:
        show("orbit, days", orbit, "%.4f")
    show("width compared with the star", k, "%.4f")
    show("length of the dip, hours", length, "%.2f")
    print(f"  {'height across the star':36s}under {np.percentile(height, 95):.2f}")
    return k, length, distance
