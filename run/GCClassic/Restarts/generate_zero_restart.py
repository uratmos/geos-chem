#!/usr/bin/env python3
"""Write a species-only zero restart for a GEOS-Chem Classic 14CO run."""

import argparse
from datetime import datetime
from math import floor
from pathlib import Path
from tempfile import TemporaryDirectory

from netCDF4 import Dataset
import numpy as np
import yaml


def grid_centers(grid, met_field):
    """Reproduce the horizontal grid and offsets in gc_grid_mod.F90."""
    dy, dx = (float(value) for value in grid["resolution"].lower().split("x"))
    nested = grid["nested_grid_simulation"]["activate"].lower() == "true"
    half_polar = grid["latitude"]["half_size_polar_boxes"].lower() == "true"
    center_180 = grid["longitude"]["center_at_180"].lower() == "true"
    gmao = met_field.upper() in ("MERRA2", "GEOSFP", "GEOSIT")
    west, east = (float(value) for value in grid["longitude"]["range"])
    south, north = (float(value) for value in grid["latitude"]["range"])
    nx = floor((east - west) / dx) + nested
    ny = floor((north - south) / dy) + (half_polar and not nested)

    lon = -180 + dx * (np.arange(floor(360 / dx)) + (0 if center_180 else 0.5))
    edges = -90 + dy * np.arange(floor(180 / dy) + 1)
    if (half_polar and not nested) or gmao:
        edges = np.r_[-90, edges[1:] - dy / 2, 90]
    lat = (edges[:-1] + edges[1:]) / 2
    lon, lat = lon[lon >= west][:nx], lat[lat >= south][:ny]
    if nx < 1 or ny < 1 or len(lon) != nx or len(lat) != ny:
        raise ValueError("The configured domain does not fit the GEOS-Chem grid")
    return lon, lat


def generate(config_path):
    # Preserve the time as written in YAML, including leading zeros.
    config = yaml.load(config_path.read_text(), Loader=yaml.BaseLoader)
    simulation = config["simulation"]
    if simulation.get("read_restart_as_real8", "false").lower() == "true":
        raise ValueError("Set simulation.read_restart_as_real8 to false for a species-only restart")

    day, clock = simulation["start_date"]
    day, clock = day.zfill(8), clock.zfill(6)
    timestamp = datetime.strptime(day + clock, "%Y%m%d%H%M%S")
    if timestamp.second:
        raise ValueError("GEOS-Chem restart filenames require a whole-minute start time")
    species = config["operations"]["transport"]["transported_species"]
    if not isinstance(species, list) or not species or len(set(species)) != len(species):
        raise ValueError("Supply a nonempty list of distinct transported species")

    grid = config["grid"]
    lon, lat = grid_centers(grid, simulation["met_field"])
    levels = int(grid["number_of_levels"])
    if levels < 1:
        raise ValueError("grid.number_of_levels must be positive")

    directory = config_path.parent / "Restarts"
    directory.mkdir(exist_ok=True)
    output = directory / f"GEOSChem.Restart.{timestamp:%Y%m%d_%H%M}z.nc4"
    if output.exists():
        raise FileExistsError(f"Restart already exists: {output}")
    # Publish only after closing the completed file. A concurrent generator
    # or model checkpoint at the same path takes precedence.
    with TemporaryDirectory(dir=directory) as temporary:
        staged = Path(temporary) / output.name
        with Dataset(staged, "w", format="NETCDF4") as restart:
            coordinates = (
                ("time", [0.0], f"hours since {timestamp:%Y-%m-%d %H:%M:%S}", "T"),
                ("lev", np.arange(1, levels + 1), "level", "Z"),
                ("lat", lat, "degrees_north", "Y"),
                ("lon", lon, "degrees_east", "X"),
            )
            for name, values, units, axis in coordinates:
                restart.createDimension(name, len(values))
                variable = restart.createVariable(name, "f8", (name,))
                variable.units = units
                variable.axis = axis
                variable[:] = values
            restart["time"].calendar = "gregorian"
            restart["lev"].positive = "up"
            for tracer in species:
                variable = restart.createVariable(
                    f"SpeciesRst_{tracer}", "f4", ("time", "lev", "lat", "lon"),
                    zlib=True, chunksizes=(1, 1, min(len(lat), 128), min(len(lon), 128)),
                )
                variable.units = "mol mol-1 dry"
                variable.long_name = f"Dry mixing ratio of species {tracer}"
                variable.averaging_method = "instantaneous"
                variable[:] = 0.0
        output.hardlink_to(staged)
    print(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", nargs="?", type=Path,
                        default=Path(__file__).resolve().parents[1] / "geoschem_config.yml")
    generate(parser.parse_args().config.resolve())

