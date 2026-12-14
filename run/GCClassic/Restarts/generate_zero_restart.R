#!/usr/bin/env Rscript
# Write a species-only zero restart for a GEOS-Chem Classic 14CO run.
# Usage: Rscript generate_zero_restart.R [geoschem_config.yml]
library(ncdf4)
library(yaml)

grid_centers <- function(grid, met_field) {
    # Follow the global centers and domain offsets in gc_grid_mod.F90.
    resolution <- as.numeric(strsplit(tolower(grid$resolution), "x", fixed = TRUE)[[1L]])
    dy <- resolution[1L]
    dx <- resolution[2L]
    nested <- isTRUE(grid$nested_grid_simulation$activate)
    half_polar <- isTRUE(grid$latitude$half_size_polar_boxes) && !nested
    center_180 <- isTRUE(grid$longitude$center_at_180)
    gmao <- toupper(met_field) %in% c("MERRA2", "GEOSFP", "GEOSIT")
    lon_limits <- as.numeric(grid$longitude$range)
    lat_limits <- as.numeric(grid$latitude$range)
    nx <- floor(diff(lon_limits) / dx) + nested
    ny <- floor(diff(lat_limits) / dy) + half_polar

    lon <- -180 + dx * (seq_len(floor(360 / dx)) - 1 + if (center_180) 0 else 0.5)
    edges <- -90 + dy * (0:floor(180 / dy))
    if (half_polar || gmao) edges <- c(-90, edges[-1L] - dy / 2, 90)
    lat <- (head(edges, -1L) + tail(edges, -1L)) / 2
    lon <- head(lon[lon >= lon_limits[1L]], nx)
    lat <- head(lat[lat >= lat_limits[1L]], ny)
    if (nx < 1 || ny < 1 || length(lon) != nx || length(lat) != ny) {
        stop("The configured domain does not fit the GEOS-Chem grid")
    }
    list(lon = lon, lat = lat)
}

generate <- function(config_path) {
    # Keep numeric YAML tokens as written, especially zero-padded times.
    config <- read_yaml(config_path, handlers = list(int = identity, "int#oct" = identity))
    simulation <- config$simulation
    if (isTRUE(simulation$read_restart_as_real8)) {
        stop("Set simulation.read_restart_as_real8 to false for a species-only restart")
    }
    start <- simulation$start_date
    stamp <- paste0(sprintf("%08d", as.integer(start[[1L]])),
                    sprintf("%06d", as.integer(start[[2L]])))
    timestamp <- strptime(stamp, "%Y%m%d%H%M%S", tz = "UTC")
    if (is.na(timestamp) || format(timestamp, "%Y%m%d%H%M%S") != stamp ||
        timestamp$sec != 0) {
        stop("GEOS-Chem restart filenames require a valid whole-minute start time")
    }
    species <- config$operations$transport$transported_species
    if (!is.character(species) || !length(species) || anyDuplicated(species)) {
        stop("Supply a nonempty list of distinct transported species")
    }

    grid <- config$grid
    centers <- grid_centers(grid, simulation$met_field)
    levels <- as.integer(grid$number_of_levels)
    if (is.na(levels) || levels < 1L) stop("grid.number_of_levels must be positive")
    directory <- file.path(dirname(config_path), "Restarts")
    if (!dir.exists(directory)) dir.create(directory)
    output <- file.path(directory, paste0("GEOSChem.Restart.",
                                          format(timestamp, "%Y%m%d_%H%M"), "z.nc4"))
    if (file.exists(output)) stop("Restart already exists: ", output)
    temporary <- tempfile(tmpdir = directory, fileext = ".nc4")
    on.exit(unlink(temporary))

    lon <- ncdim_def("lon", "degrees_east", as.double(centers$lon))
    lat <- ncdim_def("lat", "degrees_north", as.double(centers$lat))
    lev <- ncdim_def("lev", "level", as.double(seq_len(levels)))
    time <- ncdim_def("time", paste("hours since", format(timestamp, "%Y-%m-%d %H:%M:%S")),
                      0, calendar = "gregorian")
    fields <- lapply(species, function(tracer) {
        ncvar_def(paste0("SpeciesRst_", tracer), "mol mol-1 dry", list(lon, lat, lev, time),
                  longname = paste("Dry mixing ratio of species", tracer),
                  prec = "float", compression = 4L,
                  chunksizes = c(min(lon$len, 128L), min(lat$len, 128L), 1L, 1L))
    })

    restart <- nc_create(temporary, fields, force_v4 = TRUE)
    tryCatch({
        axes <- c(lon = "X", lat = "Y", lev = "Z", time = "T")
        for (name in names(axes)) ncatt_put(restart, name, "axis", axes[[name]])
        ncatt_put(restart, "lev", "positive", "up")
        # Write one layer at a time to bound memory on high-resolution grids.
        zeros <- matrix(0, nrow = lon$len, ncol = lat$len)
        for (field in fields) {
            ncatt_put(restart, field$name, "averaging_method", "instantaneous")
            for (layer in seq_len(levels)) {
                ncvar_put(restart, field, zeros, start = c(1L, 1L, layer, 1L),
                          count = c(lon$len, lat$len, 1L, 1L))
            }
        }
    }, finally = nc_close(restart))
    if (!file.link(temporary, output)) stop("Could not publish restart: ", output)
    cat(output, "\n", sep = "")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript generate_zero_restart.R [geoschem_config.yml]")
script <- grep("^--file=", commandArgs(), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script[[1L]])))
config <- if (length(args)) args[[1L]] else file.path(directory, "..", "geoschem_config.yml")
generate(normalizePath(config, mustWork = TRUE))

