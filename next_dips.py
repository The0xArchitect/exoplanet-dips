"""The next dips, in Indian Standard Time. TOI-7535 has its own forecast in its folder."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "shared"))
from dips import indian_time

# name, one dip in the middle, orbit, right ascension, declination, dates to print
STARS = (
    ("TIC 165219318", 4266.904, 34.7419, 57.061857, -40.359022, (4, 5, 6, 7), "10 minutes"),
    ("TOI-7954 c", 3199.2024, 23.84541, 9.48007, -37.06629, (51, 52, 60, 61), "15 minutes"),
    ("TIC 17551456 B", 4379.8756, 66.6378, 135.319920, -33.442189, (1, 2, 3), "3 hours"),
)

for name, middle, orbit, ra, dec, trips, error in STARS:
    print(f"\n{name}, give or take {error}")
    for k in trips:
        print("  ", indian_time(middle + k * orbit, ra, dec))
