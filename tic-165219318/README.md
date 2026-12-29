# TIC 165219318

TESS saw this star dip once in 2020 and once in 2026. These scripts work out how often the body goes round.

| Script | What it does | Time |
|---|---|---|
| `find_orbit.py` | Tries every whole number of trips between the two dips | 15 seconds |
| `fit_dips.py` | Measures the body's size and orbit from TESS and Gaia together | 20 seconds |

## What you should see

- 22 orbits left after TESS, and one after Gaia: 34.742 days
- A clock with a random start matches Gaia about 3 times in 1,000
- A body about 7.8 to 7.9 times as wide as Earth, with dips 5.6 hours long

## Data

`tess_all.csv`: every usable TESS reading, with slow drifts removed
- `sector`: the TESS month
- `day`, `change`: -0.007 means 0.7% fainter

`tess_dips.csv`: the readings around each dip, before any drift was removed. Sector 97 has only the end of the October 2025 dip. The fit doesn't use it.

`gaia.csv`: Gaia's 92 readings (source 4855051617178747648)
- `g_change`, `g_error`: main brightness and its printed error
- `blue_change`, `red_change`: the same in blue and red light

The 2020 dip was first listed by [Salinas and colleagues](https://arxiv.org/abs/2610.24882).
