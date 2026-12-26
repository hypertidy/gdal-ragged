# Ragged rows, global grids, and GDAL

A discussion piece. gdal-ragged is the first pilot: one format, working, small
enough to change or throw away. Nothing below is decided, and ideas,
objections and test files are welcome as
[issues](https://github.com/hypertidy/gdal-ragged/issues).

## Two ideas that are easy to mix up

**Ragged** is about *storage*: rows of different lengths laid end to end in
flat arrays, with counts or offsets that say where each row starts.

**A discrete global grid (DGG)** is about *space*: a fixed set of cells
covering the globe, each with a number, so that the number alone gives the
position.

Neither needs the other.

| | cells found by number | positions stored or otherwise given |
| --- | --- | --- |
| **ragged rows** | NASA L3 bins; reduced Gaussian grids, stored by row | Argo profiles, ship tracks (CF ragged arrays) |
| **not ragged** | a table of H3 or HEALPix cells and values | ordinary point tables; ordinary rasters |

L3 bins are both, which makes them a good pilot and a misleading one. What
works for them may be due to the row index, to the cell numbering, or to
having both.

A third term is stricter again. A **DGGRS**, in the OGC's sense, is a
*hierarchy* of grids, a zone identifier system, and a fixed order for the zones
inside a parent. L3 bins number their cells but do not nest: the row at the
pole has 3 bins whether the grid has 2160 rows or 4320. So they are a global
grid, not a DGGRS.

## What the pilot shows

The `L3BIN` driver gives GDAL a bin file as a layer (one feature per bin) and
as a raster (each pixel looks up its bin).

- From the **grid** half: geometry never has to be stored, and a raster in
  any projection is a lookup, not an interpolation.
- From the **ragged** half: a latitude range is a range of table rows, so a
  regional read touches little of the file.
- From neither, but useful: storing sums and weights instead of means lets
  days add up exactly, on the bins or on a coarser grid.

## Where it could go

**A. Any table as input.** The same bins turn up in Parquet, databases and
CSV. A driver could wrap any GDAL vector source, given:

- which column is the cell, which are weights and sums: from open options,
  else metadata, else common names (`bin_num`, `*_sum`, `weights`);
- which grid: from options or metadata, or a column name that makes it plain;
- which resolution: from options or metadata only. The largest cell number
  gives only a lower bound, and a wrong guess misplaces every cell without an
  error.

Without a row index, a spatial filter relies on the table being sorted by
cell, or on a full scan.

**B. Other global grids.** `src/rowgrid.hpp` covers grids of equal-height
latitude rows. Reduced Gaussian grids need unequal row heights. HEALPix needs
different formulas, and its cells are not lon/lat boxes. H3, S2 and the
icosahedral grids need a library; [DGGAL](https://github.com/ecere/dggal)
offers one interface to many of them.

**C. Other ragged data.** Profiles and tracks share the storage and none of
the geometry. They may belong with GDAL's netCDF driver, not here.

A and B lead towards a DGGS tool, C towards a ragged array tool. They are
probably two projects.

## Questions

1. Is the useful general thing the cell scheme (B), the table mapping (A), or
   neither beyond L3 bins?
2. If a DGGS plugin makes sense, should it wrap DGGAL from the start?
3. What metadata should say "this column is cell numbers on that grid"? The
   Zarr [dggs convention](https://github.com/zarr-conventions/dggs) and the
   CF HEALPix grid mapping are candidates. What would Parquet use?
4. Vector, raster, or both? Which would you use?
5. Where should sums become means, and band ratios such as chlorophyll be
   worked out: in the driver, or left to the user?
6. Which files should be tried next?

## Background

- [OGC API - Discrete Global Grid Systems](https://ogcapi.ogc.org/dggs/overview.html),
  which defines DGGRS
- [Integerized Sinusoidal Binning Scheme for Level 3 Data](https://hypertidy.github.io/L3bin/articles/l3bins.html)
  (NASA OBPG, archived copy) and the
  [L3bin](https://github.com/hypertidy/L3bin) R package
- Sister plugins: [gdal-burn](https://github.com/hypertidy/gdal-burn),
  [gdal-blockinfo](https://github.com/hypertidy/gdal-blockinfo),
  [gdal-uvwarp](https://github.com/hypertidy/gdal-uvwarp)
