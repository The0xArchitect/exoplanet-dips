"""A star and two bodies pulling on each other. Finds when each one crosses the star.

Plain Newton gravity, moved forward with an eighth-order Runge-Kutta method.
Units: days, Earth to Sun distances, Sun weights. We look along the z axis, so a
body crosses the star when it is closest to the star on the x-y plane, with z > 0.
"""
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as rk

G = 2.959122082855911e-4
JUPITER = 9.5458e-4             # Jupiter's weight in Suns
STEPS = np.array(rk.A[:12, :12])
WEIGHTS = np.array(rk.B)


@njit(cache=True)
def pull(x, m, a):
    a[:] = 0.0
    for i in range(3):
        for j in range(i + 1, 3):
            dx, dy, dz = x[j, 0] - x[i, 0], x[j, 1] - x[i, 1], x[j, 2] - x[i, 2]
            far = dx * dx + dy * dy + dz * dz
            r = G / (far * np.sqrt(far))
            a[i, 0] += m[j] * r * dx
            a[i, 1] += m[j] * r * dy
            a[i, 2] += m[j] * r * dz
            a[j, 0] -= m[i] * r * dx
            a[j, 1] -= m[i] * r * dy
            a[j, 2] -= m[i] * r * dz


@njit(cache=True)
def between(p0, v0, a0, p1, v1, a1, h, s):
    """Smooth path between two steps: place and speed at fraction s."""
    s2, s3, s4, s5 = s * s, s ** 3, s ** 4, s ** 5
    p = ((1 - 10 * s3 + 15 * s4 - 6 * s5) * p0 + (s - 6 * s3 + 8 * s4 - 3 * s5) * h * v0
         + (0.5 * s2 - 1.5 * s3 + 1.5 * s4 - 0.5 * s5) * h * h * a0
         + (10 * s3 - 15 * s4 + 6 * s5) * p1 + (-4 * s3 + 7 * s4 - 3 * s5) * h * v1
         + (0.5 * s3 - s4 + 0.5 * s5) * h * h * a1)
    v = ((-30 * s2 + 60 * s3 - 30 * s4) * p0 + (1 - 18 * s2 + 32 * s3 - 15 * s4) * h * v0
         + (s - 4.5 * s2 + 6 * s3 - 2.5 * s4) * h * h * a0
         + (30 * s2 - 60 * s3 + 30 * s4) * p1 + (-12 * s2 + 28 * s3 - 15 * s4) * h * v1
         + (1.5 * s2 - 4 * s3 + 2.5 * s4) * h * h * a1) / h
    return p, v


@njit(cache=True)
def run(x, v, m, t, stop, h, A, B, times, count, path):
    """Moves everything from t to stop and writes down each crossing."""
    kx, kv = np.zeros((12, 3, 3)), np.zeros((12, 3, 3))
    a0, a1, xk = np.empty((3, 3)), np.empty((3, 3)), np.empty((3, 3))
    pull(x, m, a0)
    n = int(np.ceil(abs(stop - t) / abs(h)))
    for step in range(n):
        x0, v0 = x.copy(), v.copy()
        for k in range(12):
            for i in range(3):
                for c in range(3):
                    dx = dv = 0.0
                    for j in range(k):
                        dx += A[k, j] * kx[j, i, c]
                        dv += A[k, j] * kv[j, i, c]
                    xk[i, c] = x0[i, c] + h * dx
                    kx[k, i, c] = v0[i, c] + h * dv
            pull(xk, m, kv[k])
        for i in range(3):
            for c in range(3):
                for k in range(12):
                    x[i, c] += h * B[k] * kx[k, i, c]
                    v[i, c] += h * B[k] * kv[k, i, c]
        pull(x, m, a1)
        for i in (1, 2):
            p0, q0, p1, q1 = x0[i] - x0[0], v0[i] - v0[0], x[i] - x[0], v[i] - v[0]
            b0, b1 = a0[i] - a0[0], a1[i] - a1[0]
            g0 = p0[0] * q0[0] + p0[1] * q0[1]
            g1 = p1[0] * q1[0] + p1[1] * q1[1]
            if p0[2] + p1[2] > 0 and g0 * g1 <= 0 and (g1 - g0) * h > 0:
                lo, hi = 0.0, 1.0
                for _ in range(40):
                    s = 0.5 * (lo + hi)
                    X, U = between(p0[0], q0[0], b0[0], p1[0], q1[0], b1[0], h, s)
                    Y, V = between(p0[1], q0[1], b0[1], p1[1], q1[1], b1[1], h, s)
                    if (X * U + Y * V) * g0 > 0:
                        lo = s
                    else:
                        hi = s
                if count[i - 1] < times.shape[1]:
                    times[i - 1, count[i - 1]] = t + s * h
                    count[i - 1] += 1
        t += h
        a0[:] = a1
        if step < path.shape[0]:
            path[step, 0], path[step, 1] = x, v


def place(orbit, cross, h, k, tilt, mass, day):
    """Where a body is on `day`, if its own orbit has it crossing at `cross`.
    h and k say how oval the orbit is and which way the oval points."""
    e, w = np.hypot(h, k), np.arctan2(k, h)
    a = (G * mass * (orbit / 2 / np.pi) ** 2) ** (1 / 3)
    f = np.pi / 2 - w
    E0 = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    M = (E0 - e * np.sin(E0) + 2 * np.pi * (day - cross) / orbit) % (2 * np.pi)
    E = M + e * np.sin(M)
    for _ in range(60):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= d
        if abs(d) < 1e-14:
            break
    n, r = 2 * np.pi / orbit, 1 - e * np.cos(E)
    flat = np.sqrt(1 - e * e)
    X, Y = a * (np.cos(E) - e), a * flat * np.sin(E)
    U, V = -a * n * np.sin(E) / r, a * n * flat * np.cos(E) / r
    c, s = np.cos(w), np.sin(w)
    turn = lambda p, q: np.array([c * p - s * q, (s * p + c * q) * np.cos(tilt), (s * p + c * q) * np.sin(tilt)])
    return turn(X, Y), turn(U, V)


def crossings(ratios, orbits, cross, ovals, day, start, stop, tilts=(np.pi / 2, np.pi / 2),
              step=0.25, keep_path=False):
    """Crossing days of two bodies between start and stop.

    ratios   weight of each body divided by the star's weight
    orbits   days to go round, on `day`
    cross    a crossing near `day` for each
    ovals    (h, k) for each
    The body with the shorter orbit is worked out round the star, the other one
    round the middle of the star and the first body.
    """
    inner, outer = (0, 1) if orbits[0] <= orbits[1] else (1, 0)
    m = np.array([1.0, ratios[inner], ratios[outer]])
    x1, v1 = place(orbits[inner], cross[inner], *ovals[inner], tilts[inner], m[0] + m[1], day)
    x2, v2 = place(orbits[outer], cross[outer], *ovals[outer], tilts[outer], m.sum(), day)
    share = m[1] / (m[0] + m[1])
    x = np.array([np.zeros(3), x1, x2 + share * x1])
    v = np.array([np.zeros(3), v1, v2 + share * v1])
    x -= (m[:, None] * x).sum(0) / m.sum()
    v -= (m[:, None] * v).sum(0) / m.sum()
    found, paths = [[], []], []
    for end, h in ((stop, step), (start, -step)):
        if (end - day) * h <= 0:
            continue
        size = int(np.ceil(abs(end - day) / step))
        times, count = np.zeros((2, 1200)), np.zeros(2, np.int64)
        path = np.zeros((size if keep_path else 0, 2, 3, 3))
        run(x.copy(), v.copy(), m, day, end, h, STEPS, WEIGHTS, times, count, path)
        for i in range(2):
            found[i].append(times[i, :count[i]])
        paths.append(path)
    out = [np.sort(np.concatenate(f)) for f in found]
    out = [out[0], out[1]] if inner == 0 else [out[1], out[0]]
    return (out, paths) if keep_path else out


def nearest(model, day):
    return model[np.abs(model[:, None] - day).argmin(0)]


def solve(residuals, p, step, rounds=40):
    """Walks downhill to the best fit (Levenberg-Marquardt). Returns the answer, its score and errors."""
    r = residuals(p)
    score, damp = r @ r, 1e-2
    for _ in range(rounds):
        J = np.array([(residuals(p + step * (np.arange(len(p)) == i))
                       - residuals(p - step * (np.arange(len(p)) == i))) / (2 * step[i])
                      for i in range(len(p))]).T
        if not np.isfinite(J).all():
            break
        size = np.sqrt((J ** 2).sum(0)) + 1e-12
        H, g = (J / size).T @ (J / size), (J / size).T @ r
        better = False
        for _ in range(9):
            q = p - np.linalg.solve(H + damp * np.eye(len(p)), g) / size
            rq = residuals(q)
            if rq @ rq < score:
                gain, better = score - rq @ rq, True
                p, r, score, damp = q, rq, rq @ rq, max(damp / 8, 1e-10)
                break
            damp *= 6
        if not better or gain < 1e-3:
            break
    return p, score, np.linalg.pinv(J.T @ J, rcond=1e-14)
