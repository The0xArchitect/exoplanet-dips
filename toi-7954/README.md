# TOI-7954

This star has a known planet, b. These scripts look at a second set of dips, from a candidate called c.

| Script | What it does | Time |
|---|---|---|
| `find_orbit.py` | Tries every whole number of trips between the 2018 and 2023 dips | 7 seconds |
| `fit_dips.py` | Measures the candidate's size and orbit from six dips together | 35 seconds |

`light.py` is used by both. It reads the data and measures how much light is missing at any moment.

## What you should see

- 70 orbits left after 2023, then 47 after August 2025, 29 of them under 92 days
- One that also explains the clear dips of July and August 2026: 23.845 days
- A body about 3.35 times as wide as Earth
- A weak dip in TESS month 96. The paper explains why I don't count it.

## Data

`tess_all.csv`: TESS brightness, with the known planet's dips taken out
- `sector`: the TESS month
- `day`, `brightness`: 1 is normal
- `n`: how many pictures were averaged into that reading
- `shake_x`, `shake_y`: how far the star moved on the camera, only for sector 104, where it sat at the edge of the chip

Planet b was announced by [Lafarga and colleagues](https://arxiv.org/abs/2603.22597). The false alarm odds in the paper aren't worked out in these scripts.
