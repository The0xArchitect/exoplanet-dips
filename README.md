# exoplanet-dips

Code and data for four papers about stars that get a little fainter when something passes in front of them. Each folder redoes the main numbers of one paper.

| Folder | Paper | What it finds |
|---|---|---|
| [tic-165219318](tic-165219318) | [TIC 165219318](https://xkid.org/research/tic-165219318) | One dip turned into a 34.742 day orbit |
| [toi-7535](toi-7535) | [TOI-7535](https://xkid.org/research/toi-7535) | Two bodies making each other early and late |
| [toi-7954](toi-7954) | [TOI-7954](https://xkid.org/research/toi-7954) | A second set of dips, 23.845 days apart |
| [tic-17551456](tic-17551456) | [TIC 17551456](https://xkid.org/research/tic-17551456) | Two large bodies, one with a 66.638 day orbit |

All of these are candidates. No astronomer has checked them yet. If you find a mistake, please open an issue.

## Run it

You need Python 3.10 or newer.

```
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python tic-165219318/find_orbit.py
```

The data is in the repo, so nothing else needs downloading. Each script prints its results and takes from a few seconds to about two minutes. Every folder has a README with the scripts, what they should print and what the data columns mean.

`python next_dips.py` prints when to look next, in Indian time.

## What's in shared

- `dips.py`: the shape of a dip, and the change from TESS days to clock time in India
- `fit.py`: finds the size, length and timing of a dip
- `make_light.py`: makes a brightness curve from NASA's TESS pictures, if you want to start from the raw data

## Days

Every day number is BJD (TDB) minus 2,457,000, the count TESS uses. Day 4406.1 is 31 December 2026.

## What isn't here

The search that found these stars went through thousands of others and used far more data than fits in a repo. These are the steps that came after it, rewritten so people can read them. Each script was run and its results compared with the papers. Small differences in the last digit are normal, because the fits use random numbers.

## Credits

The brightness data comes from NASA's TESS mission, through the [MAST archive](https://mast.stsci.edu/tesscut/), and from ESA's [Gaia](https://gea.esac.esa.int/archive/) mission, data release 4. The idea behind the TOI-7535 test comes from [Kento Masuda's 2017 paper](https://arxiv.org/abs/1706.04990), and the equations in `formula.py` from [Lithwick, Xie and Wu](https://arxiv.org/abs/1207.4192). The dip shapes use [batman](https://github.com/lkreidberg/batman) and the fits use [emcee](https://github.com/dfm/emcee).

I did this with the help of AI tools. I started the search and decided what to publish. The AI tools wrote the code, ran the calculations and checked each other's work.
