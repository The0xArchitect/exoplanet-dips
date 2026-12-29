# TOI-7535

Two bodies cross this star, and each one makes the other early or late. These scripts use the times of their 30 dips to weigh them.

| Script | What it does | Time |
|---|---|---|
| `fit_two_bodies.py` | Tests three explanations, hides ten dips and predicts them, checks two Gaia readings, forecasts the next dips | 20 seconds |
| `b_alone.py` | Asks whether b's 20 dips point to c by themselves | 1 minute |
| `formula.py` | Gets the weights again from published equations | 15 seconds |

`gravity.py` is used by all three. It moves the star and both bodies under gravity and writes down each crossing.

## What you should see

- Scores of about 64,000 for steady clocks, 349 for smooth waves and 9.6 for two bodies pulling on each other
- About 0.5 Jupiters for b and 1.7 for c
- The ten hidden dips predicted to within 13 minutes
- Five fits from b alone, all with an orbit of about 15.5 days
- 0.47 and about 1.65 Jupiters from the equations

The paper's final weights, 0.51 and 1.73, also use the length of each dip. That's why they're a touch higher than the ones here.

## The hunt with b alone

`b_alone.py` normally finishes the five fits that worked, out of 3,197 random guesses. To try fresh guesses, run `python b_alone.py --guesses 50`. Most runs that small find nothing, since only about 1 guess in 640 works.

## Data

`dip_times.csv`: the middle of each dip
- `body`: b or c
- `day`, `error_days`: when it happened and how well it's known. Each time is the average of two separate measurements of the same pictures.

`five_good_fits.csv`: the five fits as the hunt left them, before the last steps

`gaia.csv`: Gaia's 107 readings (source 2940225076294458240)
- `g_change`, `g_error`: main brightness and its printed error
- `blue_change`, `red_change`: the same in blue and red light

Others had already noticed b's timing shifts: the [TESS follow-up team](https://exofop.ipac.caltech.edu/tess/target.php?id=60527976) and the [Exoplanet Science Lab](https://github.com/pearsonkyle/exoplanet-science-lab-data).
