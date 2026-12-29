# TIC 17551456

TESS saw three dips in 2026. Two match, so I call that body B. The third has a different shape, so I call that one A.

| Script | What it does | Time |
|---|---|---|
| `find_orbit.py` | Tries every whole number of trips between B's two dips | 3 seconds |
| `fit_dips.py` | Measures the size and length of all three dips | 40 seconds |

## What you should see

- Five orbits left after TESS
- Gaia catches a dip only for the 66.638 day orbit, and rules out 111.06 days
- B about 9.6 and A about 8.8 times as wide as Earth
- A's dip about an hour longer than B's

## Data

`tess_all.csv`: every usable TESS reading, with slow drifts removed
- `sector`: the TESS month
- `day`, `change`: -0.01 means 1% fainter

`tess_dips.csv`: the readings around each dip
- `dip`: B1 is 6 January, A is 30 November, B2 is 5 December 2026
- `chip1` to `chip4`: brightness wobbles shared by other stars on the same camera chip, which the fit removes

`gaia.csv`: Gaia's 132 readings (source 5627732653387537280)
- `g_change`, `g_error`: main brightness and its printed error
- `blue_change`, `red_change`: the same in blue and red light

The odds of being a planet, the mass limits and the likely range for A's orbit are in the paper but not in these scripts.
