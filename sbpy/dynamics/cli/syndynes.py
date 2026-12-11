# Licensed under a 3-clause BSD style license - see LICENSE.rst

import argparse

import numpy as np
import matplotlib.pyplot as plt

import astropy.units as u
from astroquery.jplhorizons import Horizons
from astropy.time import Time
from ...data.ephem import Ephem
from ...dynamics import State, SynGenerator

today = Time(Time.now().iso[:10])

parser = argparse.ArgumentParser()
parser.add_argument("target", help="target name, resolvable by Horizons")
parser.add_argument(
    "--observer",
    "--location",
    default="399",
    help="observer location, resolvable by Horizons (default: 399, i.e., Earth)",
)
parser.add_argument(
    "--date",
    type=Time,
    default=today,
    help="time of observation, UTC (default: today)",
)
parser.add_argument(
    "--min-age",
    type=float,
    default=None,
    help="minimum age of the syndynes, days (default: 0 for --scale=linear, 0.1 for --scale=log)",
)
parser.add_argument(
    "--max-age",
    type=float,
    default=100,
    help="maximum age of the syndynes, days (default: 100)",
)
parser.add_argument(
    "--steps",
    type=int,
    default=30,
    help="number of time steps to simulate (default: 30)",
)
parser.add_argument(
    "--scale",
    choices=["linear", "log"],
    default="linear",
    help="scale to use for time step generation (default: linear)",
)
parser.add_argument(
    "--beta",
    type=float,
    action="extend",
    default=[1, 0.1, 0.01, 0.001],
    help="beta values to simulate (default: 1, 0.1, 0.01, 0.001)",
)
parser.add_argument(
    "--no-orbit",
    dest="orbit",
    action="store_false",
    help="do not save the orbit positions",
)


def get_state_from_horizons(target: str, date: Time, **kwargs) -> State:
    q = Horizons(id=target, location="@0", epochs=Time([date]), **kwargs)
    tab = q.vectors(refplane="earth")
    if "k1" in tab.colnames:
        tab["k1"].unit = u.dimensionless_unscaled
    tab["date"] = Time(tab["datetime_jd"], format="jd")
    eph = Ephem.from_table(tab)
    return State.from_ephem(eph, frame="icrs")


def plot(dust: SynGenerator, plot_orbit: bool):
    fig, ax = plt.subplots()

    syndynes = dust.syndynes()
    syndynes[:-1].plot(ax)

    if plot_orbit:
        dt = np.linspace(-2, 2) * u.d
        orbit = dust.source_orbit(dt)
        orbit.plot(ax, color="k", ls=":", label="Orbit")

    ax.set(
        xlabel="$\\Delta$RA (arcsec)",
        ylabel="$\\Delta$Dec (arcsec)",
    )
    ax.legend()
    fig.tight_layout()
    fig.show()


def main():
    args = parser.parse_args()
    target = get_state_from_horizons(args.target, args.date, id_type="smallbody")
    observer = get_state_from_horizons(args.observer, args.date)

    if args.scale == "linear":
        min_age = 0 if args.min_age is None else args.min_age
        ages = np.linspace(min_age, args.max_age, args.steps) * u.day
    else:
        min_age = 0.1 if args.min_age is None else args.min_age
        ages = (
            np.logspace(np.log10(min_age), np.log10(args.max_age), args.steps) * u.day
        )

    dust = SynGenerator(target, args.beta, ages, observer=observer)

    plot(dust, args.orbit)
