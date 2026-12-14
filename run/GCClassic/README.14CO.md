# 14CO simulation

Choose 14CO in the run-directory generator, then select a total 14CO-only simulation,
or total 14CO plus source tracers.
The total 14CO tracer receives every enabled source. Each optional source tracer
receives emissions from one source and uses the same OH chemistry as total 14CO.
Initialize source tracers from source-specific restart fields or from zero.

Supply a local restart for the start date and time in `geoschem_config.yml`.
The data downloader skips 14CO restart files. To start from zero, run either
of the optional scripts from the run directory:

```sh
python3 Restarts/generate_zero_restart.py
Rscript Restarts/generate_zero_restart.R
```

The scripts read the start date, grid, and transported species from
`geoschem_config.yml` and write the corresponding restart in `Restarts/`.
They write zero dry-air mole fractions for every configured tracer and
refuse to overwrite an existing checkpoint. The file contains species
and their coordinates only. Use the default HEMCO restart reader
(`read_restart_as_real8: false`). Python requires NumPy, netCDF4, and
PyYAML. R requires ncdf4 and yaml.

| Tracer | Source |
| --- | --- |
| 14COcosmo | All cosmogenic production |
| 14COcosmoLS | Cosmogenic production above the local model tropopause |
| 14CObb | Biomass burning |
| 14COch4 | Methane oxidation |
| 14COnmvoc | NMVOC oxidation |

The available inputs were prepared for a global 4° × 5° MERRA-2 grid
with 47 levels. To continue a simulation, place its checkpoint in `Restarts/`
using `GEOSChem.Restart.YYYYMMDD_HHmmz.nc4`. HEMCO loads `GLOBAL_OH` from
`$ROOT/14CO/v2026-12/oxidants/OH.climatology.Spivakovsky2000.4x5.47L.nc`.

ObsPack is off in newly generated run directories. To enable sampling, set
`extra_diagnostics.obspack.activate: true` in `geoschem_config.yml`.
The input path points to the historical files distributed under
`ExtData/HEMCO/14CO/v2026-12/obspack/YYYY/MM/obs.14CO.YYYYMMDD.nc4`.
These files use integer observation IDs.

The 14CO simulation uses the 14.2.1 boundary-layer fractions and vertical
diffusion inputs for reproducibility with the legacy 14CO run.

## Source switches

The GC_14CO extension has four independent switches in HEMCO_Config.rc.
All are enabled by default: 14CO_COSMOGENIC, 14CO_NMVOC_OXIDATION,
14CO_CH4_OXIDATION, and 14CO_BIOMASS_BURNING. Set a switch to false
to disable that source for every tracer. Extension 140 calculates all
four sources online.

## Cosmogenic inputs

The GC_14CO extension reads its input choices from `HEMCO_Config.rc`.
The default files are under `$ROOT/14CO/v2026-12`, where HEMCO's
`ROOT` points to `ExtData/HEMCO`.

- `production/` holds the static carbon-14 production lookup table.
  `Production table` selects the NetCDF file, which must contain a
  `production` variable. Each table dimension has a one-dimensional coordinate
  variable with units of MV (SMP), GV (GCR), or g cm-2 (atmospheric
  column mass). The order of those dimensions is read from the file.

Set `Solar modulation potential` under `GC_14CO` to `historical`
or a constant in MV, such as `640`. A constant must fall within the
production table's solar modulation range and applies everywhere at all
times. Use `0` for the unmodulated table entry. In historical mode,
HEMCO reads:

- 1850–1950: annual Owens 2024, `$ROOT/14CO/v2026-12/cosmogenic/SMP/Owens2024.nc4`.
- 1951–2022: hourly Väisänen 2026 in
  `$ROOT/14CO/v2026-12/cosmogenic/SMP/Vaisanen2026.nc4`.

The annual potential is held constant within each year. Missing hours
in the staged Väisänen 2026 data use their calendar month's mean.
The staged hourly record ends in December 2022.

Set `Geomagnetic cutoff reconstruction` to one of these monthly 1° map archives
for 1850–2022. HEMCO regrids cutoff rigidity in GV.

- `fixed-strength-dip-pole` (default)
- `time-dependent-dip-pole`
- `time-dependent-centered-dipole`
- `particle-backtracing` (COV-OBS.x2 through 2019, IGRF-14 from 2020)

The NetCDF inputs are under `SMP/` and `GCR/` in versioned 14CO
ExtData. Both quantities use HEMCO source unit `1` to preserve their
numerical values. When upgrading an older run directory, use the
new solar modulation setting and input entries from the current
HEMCO configuration template. Atmospheric column mass and layer mass are
calculated from HEMCO grid pressure interfaces in Pa. The production rate uses the
nearest lookup coordinate on each axis.

## Secondary sources

The NMVOC and fire calculations use the monthly atmospheric CO₂ ¹⁴C/C ratio from
`ExtData/HEMCO/14CO/v2026-12/historical-isotopes/co2-c14-carbon-ratios.1850-2022.nc4`.
The NMVOC series interpolates the annual midyear ratios in the legacy
MEGAN `process.R` to monthly midpoints and holds the endpoint through
2022. In a 1975 spinup, HEMCO pairs the 1975 ratio with cycled 1980
MEGAN precursor fluxes. The methane isotope history covers 1850–2022
and is stored in the same subdirectory.

- NMVOC oxidation reads hourly fluxes for 11 offline MEGAN species from
  `$ROOT/OFFLINE_BIOVOC/v2026-12/<resolution>/YYYY/MM/biovoc_<grid>.YYYYMMDD.nc`.
  This is the planned GEOS-Chem inventory release path. The manuscript
  runs use the locally reprocessed precursor files while the official
  replacement is pending.
  HEMCO uses cycling mode `C` with the 1980–2022 inventory window.
  Dates before 1980 request the corresponding month and day in 1980,
  and dates after 2022 request the corresponding date in 2022.
  The extension converts each species to carbon flux and applies the
  historical 14C/C ratio and the `NMVOC CO yield` from the `GC_14CO`
  section of `HEMCO_Config.rc`. The yield is a fraction from 0 to 1 and
  defaults to 0.37 (37%). It applies to online NMVOC oxidation.
  Stage all files for the simulated dates before running.
- Methane oxidation reconstructs the monthly 3-D ¹⁴CH₄ mole fraction
  from the surface CH₄ reconstruction, the historical ¹⁴CH₄/CH₄ ratio selected by `MethaneIsotopeHistory`,
  and a seasonal 3-D CH₄ profile normalized to the surface. The rate
  uses model air temperature at each emissions step and the HEMCO
  `GLOBAL_OH` field shared with ¹⁴CO loss. Methane oxidation has unit
  conversion yield and no kinetic isotope effect. The mass flux conversion uses
  live dry air mass divided by grid-cell area, equivalent to live dry air
  density times layer thickness. HEMCO reads the Meinshausen et al. (2017)
  4° × 5° surface methane reconstruction for 1850–1981 and
  `NOAA_GMD/v2023-10/monthly.gridded.surface.methane.1975-2022.1x1.nc`
  for 1982–2022. Each field uses the simulation year and month and its
  native record day (the 15th for Meinshausen and the 1st for NOAA).

## Historical meteorology

Before the start of the selected meteorology archive, generated 14CO run
directories repeat its first complete year according to the public AWS
GEOS-Chem Input Data bucket (`s3://geos-chem`). The years are 1980 for
MERRA-2, 1998 for GEOS-IT, 2013 for standard GEOS-FP at 4° × 5° and
2° × 2.5°, and 2014 for standard GEOS-FP at 0.25° × 0.3125°. The separate
high-resolution GEOS-FP template uses 2021, the start configured for its
derived-wind archive. The public bucket has no standard GEOS-FP archive
at 0.5° × 0.625°. GCAP 2.0 uses the
first year of the selected scenario. February 29 uses February 28
if the repeated year is a non-leap year. Static meteorology retains the
product's designated files. The simulation calendar still governs other
inputs and diagnostics.

## Online fire emissions

Set `Fire inventory schedule` under `GC_14CO` in `HEMCO_Config.rc`.
Use comma-separated inclusive ranges in `Name=YYYY-YYYY` form.

```text
    --> Fire inventory schedule  : BB4CMIP=1750-2002,GFED4=2003-2022
    --> GFED4_daily              : true
```

| Inventory | Available coverage |
| --- | --- |
| `BB4CMIP` | 1750–2015, monthly sector CO |
| `GFED4` | 1997–2022, monthly dry matter by sector |
| `GFAS` | 2003-01-01 through 2022-12-31, daily bulk surface CO |

For a 1997 handoff, set `BB4CMIP=1750-1996,GFED4=1997-2022`.
Each simulated year must have one covered inventory. There is no
automatic handoff beyond the dates in the schedule. Enable
`GFED4_daily` for daily activity factors from January 2003.
The active input set has no three-hourly factors.
The monthly GFED4 dry matter and daily factors come from the
v2020-02 archive through 2009 and v2023-03 from 2010.
The daily factors multiply the monthly flux during GFED4 periods.

BB4CMIP uses actual CMIP6 input4MIPs total CO and six CO sector
percentages. The originals are archived under
`$ROOT/14CO/v2026-11/secondary/fires/BB4CMIP/input4MIPs`. The gridded
sector CO file is prepared on the native grid by normalizing the
percentages as in the legacy R calculation and multiplying by total CO.
HEMCO regrids the resulting fluxes. GFED4 uses the six dry-matter
classes and the legacy class-specific CO emission factors. GFAS supplies
a bulk CO field with one biomass lifetime. Online fire is emitted in
the surface layer and uses extension 140, category 1.

Set `Biomass lifetime` in years to apply one value to all fuel classes.
Zero uses the current month's atmospheric CO₂ ¹⁴C/C ratio. A value of
100 uses the mean of the monthly reconstruction integrated over the
preceding 100 years. Fractional years are supported. The extension
linearly interpolates monthly midpoints and holds the nearest endpoint
outside the ratio record. It converts ordinary CO mass to ¹⁴CO mass
using the isotope ratio and molar-mass ratio.

With no common lifetime, the defaults are 0 years for grass and crop
residue and 100 years for forest, peat, and bulk GFAS. The options
`Grass and crop lifetime`, `Forest lifetime`, `Peat lifetime`, and
`GFAS bulk lifetime` override the common value for individual fuels.
`CarbonIsotopeHistory` points to the same 1850–2022 atmospheric ratio
archive used for NMVOC. This calculation integrates the atmospheric record
directly.

## Emissions and atmospheric budget diagnostics

The five default rows in `HEMCO_Diagn.rc` request the HEMCO total 14CO
tracer `14CO`, so they are available in each tracer mode. The total
uses extension and category `-1`. Extension 140 uses category 90 for
cosmogenic production, 21 for methane oxidation, 20 for NMVOC
oxidation, and 1 for biomass burning. The online routines supply
these categories when adding the emissions to HEMCO.

The monthly `Carbon14CO` History collection writes total 14CO concentration
(`Conc14CO`) in molecules per cubic centimeter at 273.15 K and 101325 Pa,
full-column burden after chemistry in kg, and
separate OH oxidation and radioactive decay losses in kg/s per
column. Positive values denote removal. Both loss rates
contribute to the exponential survival factor.

With source tracers enabled, `14COcosmoLS` receives the portion of
cosmogenic production above the local tropopause at each emissions
step. Its emissions are part of the full cosmogenic source. Obtain
the tropospheric-origin contribution by subtracting its
concentration from `14COcosmo`.

## ¹⁴CO ObsPack input and sampling

The ¹⁴CO diagnostic reads the current historical ObsPack format. Each
file has an `obs` dimension and one-dimensional `latitude`, `longitude`,
`altitude`, integer `obspack_id`, `CT_sampling_strategy`, `time_start`,
and `time_end` variables. Set the strategy to 5 for every row. Supply the
bounds in whole UTC seconds since 1970-01-01 in the file corresponding to
the UTC start date. The end may fall on a later day.

Samples are weighted by the seconds of overlap with each transport step.
At 30-minute resolution an 11:10–11:45 window combines the 11:00–11:30
and 11:30–12:00 steps with weights of 20/35 and 15/35. A zero-length interval
samples the step containing its timestamp. The output retains the requested
bounds, the number of discrete samples in `nsamples`, and the number of
simulated seconds covered in `sampled_duration`. The historical ObsPack
postprocessor uses those durations to merge observations split across files.
Other GEOS-Chem simulations use standard ObsPack sampling.
