"""The two weights again, from the equations of Lithwick, Xie and Wu (2012).

The equations need the size of the timing swings and how oval the orbits are.
Both come from the simulation, so this checks the sums. It isn't a separate
measurement. Paper: https://arxiv.org/abs/1207.4192
"""
import numpy as np
from fit_two_bodies import DAY, STAR, START, STEP, misses, model, solve
from gravity import G, JUPITER

best, _, _ = solve(misses, START, STEP)
mb, mc = np.exp(best[:2])
b, c = model(best, start=1400, stop=4400)
path = model(best, start=DAY - 3120, stop=DAY, keep_path=True)[1][0]     # eight and a half years back


def swing(times):
    """Average orbit, and size of the smooth wave the dips make round an even clock."""
    n = np.arange(len(times))
    result = None
    for wave in np.arange(200, 235, 0.1):
        M = np.column_stack([np.ones(len(n)), n, np.sin(2 * np.pi * times / wave), np.cos(2 * np.pi * times / wave)])
        fix = np.linalg.lstsq(M, times, rcond=None)[0]
        miss = ((times - M @ fix) ** 2).sum()
        if result is None or miss < result[0]:
            result = miss, fix[1], np.hypot(fix[2], fix[3]), wave
    return result[1:]


def oval(x, v, mass):
    """How oval the orbit is and where the oval points, as one complex number."""
    x, v = x[:, [0, 2]], v[:, [0, 2]]
    spin = x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]
    far = np.hypot(*x.T)
    return (v[:, 1] * spin / mass - x[:, 0] / far) + 1j * (-v[:, 0] * spin / mass - x[:, 1] / far)


star, first, second = (path[:, :, i] for i in range(3))
share = mb / (1 + mb)
eb = oval(first[:, 0] - star[:, 0], first[:, 1] - star[:, 1], G * (1 + mb))
middle = star + share * (first - star)
ec = oval(second[:, 0] - middle[:, 0], second[:, 1] - middle[:, 1], G * (1 + mb + mc))
smooth = np.ones(int(round(216.6 / 0.25))) / int(round(216.6 / 0.25))
eb, ec = np.convolve(eb, smooth, "valid"), np.convolve(ec, smooth, "valid")

Pb, Vb, _ = swing(b)
Pc, Vc, _ = swing(c)
D = Pc / (2 * Pb) - 1
f, g = -1.190 + 2.20 * D, 0.4284 - 3.69 * D
Z = f * eb + g * ec
print(f"Vb {24 * Vb:.2f} hours, Vc {24 * Vc:.2f} hours")
print(f"Pb {Pb:.4f} days, Pc {Pc:.4f} days, D {D:.4f}, f {f:.3f}, g {g:.3f}")
for name, z in (("round orbits", 0 * Z), ("oval orbits from the simulation", Z)):
    part_b = np.mean(np.abs(-f - 1.5 * np.conj(z) / D))
    part_c = np.mean(np.abs(-g + 1.5 * np.conj(z) / D))
    heavy_c = Vb * np.pi * 1.587 * D / (Pb * part_b)
    heavy_b = Vc * np.pi * 2 * D / (Pc * part_c)
    print(f"{name}: parts between the bars {part_b:.2f} and {part_c:.2f}, "
          f"b {heavy_b * STAR / JUPITER:.2f} Jupiters, c {heavy_c * STAR / JUPITER:.2f} Jupiters")
print(f"simulation: b {mb * STAR / JUPITER:.2f} Jupiters, c {mc * STAR / JUPITER:.2f} Jupiters")
