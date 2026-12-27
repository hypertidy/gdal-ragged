# gdal-ragged

A GDAL plugin for NASA's ocean colour level 3 bins: tables of *bin number plus
values*, on a global grid whose latitude rows each have their own number of
cells. Nothing in the file says where a bin is; that has to be worked out from
its number. This plugin does that, so GDAL can use the table as a vector layer
or as a raster.

One of the [gdal-plugins](https://github.com/mdsumner/osgeo-upstream/tree/main/gdal-plugins) family.

Status: discussion piece and first pilot. It works for one format; whether and
how it should grow, to other tables, other global grids or other ragged data,
is open. See [DISCUSSION.md](DISCUSSION.md); ideas are welcome as
[issues](https://github.com/hypertidy/gdal-ragged/issues).

## The L3BIN driver

NASA's L3 bins are equal-area cells in rows of constant latitude (the
integerized sinusoidal grid): 4320 rows and 23.8 million bins for MODIS
Aqua. A file lists only the bins that saw something, sorted south to north,
with an index of how many each row has. It stores `sum`, `sum_squared` and
`weights`, not means, so days add up to weeks and months exactly.

GDAL's multidimensional API already reads those columns. The driver adds what
a bin number means.

**Vector**: one feature per bin, `FID` = bin number, fields `bin_num`, `nobs`,
`nscenes`, `weights`, `time_rec` and `<product>_sum`,
`<product>_sum_squared`. A spatial filter becomes a range of table rows
through the index, and only the products asked for are read.

**Raster**: a global lon/lat grid with one line per bin row and twice as many
columns, one band per field. Each pixel holds the values of the bin its centre
falls in, NaN where there is none.

| open option | values | |
| --- | --- | --- |
| `GEOMETRY` | `POINT` (default), `POLYGON`, `NONE` | bin centre, bin outline, or no geometry (vector) |
| `VALUES` | `SUMS` (default), `MEAN` | products as stored, or one `sum / weights` per product |

Files named `*.L3b*` open directly; put `L3BIN:` before any other name.

```sh
f=AQUA_MODIS.20021111.L3b.DAY.RRS.nc
l=AQUA_MODIS.20021111.L3b.DAY.RRS

ogrinfo -so $f $l
ogr2ogr -spat 140 -50 150 -40 -select weights,Rrs_443_sum tas.parquet $f

# Bins summed onto a grid: add sums and weights, over as many days as you
# like (repeat on the same output), then divide.
gdal_rasterize -add -a Rrs_443_sum -te -180 -90 180 90 -tr 0.25 0.25 -ot Float64 $f sum.tif
gdal_rasterize -add -a weights     -te -180 -90 180 90 -tr 0.25 0.25 -ot Float64 $f weights.tif

# A quick look in another projection.
gdalwarp -oo VALUES=MEAN -t_srs EPSG:3031 -te -5e6 -5e6 5e6 5e6 -tr 5000 5000 $f polar.tif
```

### Rasterizing a region

`gdal_rasterize -te` sets the output grid only. It does not filter the input,
so every bin in the file is read, however small the box. To read only the
region, wrap the layer in an [OGR VRT](https://gdal.org/en/stable/drivers/vector/vrt.html)
with a `SrcRegion`, which becomes the spatial filter:

```sh
cat > region.vrt <<EOF
<OGRVRTDataSource>
  <OGRVRTLayer name="$l">
    <SrcDataSource>$f</SrcDataSource>
    <SrcRegion>POLYGON((90 -68,130 -68,130 -55,90 -55,90 -68))</SrcRegion>
  </OGRVRTLayer>
</OGRVRTDataSource>
EOF
gdal_rasterize -add -a weights -te 90 -68 130 -55 -tr 0.25 0.25 -ot Float64 region.vrt weights.tif
```

For one day of Aqua (1.2 million bins) and this box, that took 0.15 s in place
of 1.9 s, with the same raster (GDAL 3.14.0beta2, local file). `ogr2ogr -spat`
sets the filter itself.

### The same table as Parquet

Without geometry, a file is a plain table, and converts to Parquet as one:

```sh
gdal vector convert --oo GEOMETRY=NONE AQUA_MODIS.20261224.L3b.DAY.RRS.NRT.nc day.parquet
```

[ausantarctic/oceancolour-l3bin](https://source.coop/ausantarctic/oceancolour-l3bin)
on source.coop holds that table for MODIS Aqua, one file per day, with a
`date` column added. It reads over the web with GDAL's Parquet driver, and
needs no plugin. Rows are in bin order, so a range of `bin_num` (a band of
latitude) reads only part of the file:

```sh
f=/vsicurl/https://data.source.coop/ausantarctic/oceancolour-l3bin/modis-aqua/data/year=2026/2026-12-24.parquet
gdal vector info $f
gdal vector info --features $f \
  --sql 'SELECT bin_num, Rrs_443_sum / weights AS rrs_443 FROM "2026-12-24" WHERE bin_num BETWEEN 1079000 AND 1079720'
```

For that day the two tables are identical: 1,194,263 rows and all 29 columns
of the NASA file. The Parquet table has bin numbers only. Turning them into
places is what this driver does for NASA's files, and it does not yet do it
for the Parquet ones.

### Which one to grid with

- To **accumulate**, rasterize the points: each bin goes into exactly one
  cell, once, so totals are kept. Use cells larger than the bins, or there
  will be gaps.
- To **look at** or **resample** the data, use the raster. Towards the poles
  one bin covers many of its pixels, so never add those pixels up
  (`gdalwarp -r sum`). `-r average` on a sum band and on `weights`, then
  dividing, does give a properly weighted mean.

## Build

Needs GDAL 3.12 or later with its netCDF driver, and a C++17 compiler.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
export GDAL_DRIVER_PATH=$PWD/build:$(gdal-config --plugindir)
ogrinfo --format L3BIN
```

Setting `GDAL_DRIVER_PATH` replaces GDAL's default plugin directory, so keep
that directory in the list (as above) or drivers such as netCDF disappear.

With conda-forge: `libgdal-core libgdal-netcdf libgdal-hdf5 cmake ninja
cxx-compiler`.

## Layout

- `src/rowgrid.hpp`: cell number to position and back, for any grid of
  latitude rows. No GDAL, no files.
- `src/l3binfile.*`: the tables of one L3 bin file.
- `src/l3binlayer.cpp`, `src/l3bindataset.cpp`: the vector and raster views.

## Known limits

- The files are read through GDAL's netCDF driver. NASA's files have unlimited
  dimensions, which GDAL's HDF5 driver (3.14.0beta2) reports as size 0, so
  HDF5 is only a fallback. Remote files (`/vsicurl/`) depend on what the
  netCDF driver can open, and are untested.
- HDF4 bin files (older missions) are not supported.
- Rows have equal height, and cells start at 180W.

## Next

- `gdal driver l3bin grid`: many files summed straight onto a target grid,
  without making features.
- Arrow batches straight from the columns, for Python and R.
- Band-ratio products such as chlorophyll, worked out after the sums.

Anything beyond L3 bins is for the [discussion](DISCUSSION.md).

## Provenance

This repository was written with Claude (an LLM), directed and reviewed by
Michael Sumner. It is not part of GDAL. GDAL's policy on AI tools (RFC 111)
means that nothing here is submitted to GDAL as it stands; any upstream work
is written separately by a person.

The bin geometry follows the [L3bin](https://github.com/hypertidy/L3bin) R
package and NASA OBPG's *Integerized Sinusoidal Binning Scheme for Level 3
Data*.

Apache License 2.0; see `LICENSE` and `NOTICE`.
