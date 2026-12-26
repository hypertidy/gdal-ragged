#!/bin/sh
# Checks the L3BIN driver on a synthetic grid and a two-bin SeaWiFS file.
# Usage: l3bin.sh DATADIR WORKDIR   (GDAL_DRIVER_PATH must point at the plugin)
set -eu
D=$1
W=$2
rm -rf "$W" && mkdir -p "$W"
T="$D/tiny.L3b.nc"
S="$D/S2008001.L3b_DAY_RRS.nc"

fail() { echo "FAIL: $*" >&2; exit 1; }
# near NAME GOT WANT TOLERANCE
near() {
    echo "$1: $2 (want $3)"
    awk -v g="$2" -v w="$3" -v t="$4" \
        'BEGIN { d = g - w; if (d < 0) d = -d; exit !(g != "" && d <= t) }' ||
        fail "$1"
}
# csv FILE OGR2OGR-ARGS...
csv() { f=$1; shift; ogr2ogr -f CSV "$f" "$@"; }
rows() { tail -n +2 "$1" | wc -l | tr -d ' '; }

# Synthetic file: 375 of 412 bins; positions agree with the stored latitude.
csv "$W/all.csv" "$T" -oo VALUES=MEAN -lco GEOMETRY=AS_XY
near "features" "$(rows "$W/all.csv")" 375 0
bad=$(awk -F, 'NR == 1 { for (i = 1; i <= NF; ++i) c[$i] = i; next }
    { d = $c["Y"] - $c["lat"]; e = $c["ones"] - 1
      if (d*d > 1e-8 || e*e > 1e-10) ++n } END { print n + 0 }' "$W/all.csv")
near "positions and means off" "$bad" 0 0

# A spatial filter gives the same bins as filtering the full table.
want=$(awk -F, 'NR > 1 && $1 >= 20 && $1 <= 100 && $2 >= -32 && $2 <= 12' "$W/all.csv" | wc -l)
csv "$W/box.csv" "$T" -spat 20 -32 100 12
near "bins in box" "$(rows "$W/box.csv")" "$want" 0

# By FID, which is the bin number; bin 413 does not exist, nor do row 4's.
ogrinfo -q -fid 412 "$T" tiny.L3b | grep -q 'bin_num (Integer64) = 412' || fail "FID 412"
if ogrinfo -q -fid 413 "$T" tiny.L3b 2>/dev/null | grep -q bin_num; then fail "FID 413"; fi

# Raster: an empty row stays empty, and means are 1 wherever there is data.
gdal_translate -q -oo VALUES=MEAN -b 5 "$T" "$W/ones.tif"
info=$(gdalinfo -stats "$W/ones.tif")
near "raster mean" "$(echo "$info" | sed -n 's/.*STATISTICS_MEAN=//p')" 1 1e-6
near "raster max" "$(echo "$info" | sed -n 's/.*STATISTICS_MAXIMUM=//p')" 1 1e-6
# Row 4 (45S) is empty; row 5 (35S) is not.
test "$(gdallocationinfo -valonly -geoloc -oo VALUES=MEAN -b 5 "$T" 5 -45)" = nan || fail "row 4"
near "pixel at 35S" "$(gdallocationinfo -valonly -geoloc -oo VALUES=MEAN -b 4 "$T" 5 -35)" -35 1e-4

# Summing bins onto a coarser grid keeps the total.
gdal_rasterize -q -add -a weights -te -180 -90 180 90 -ts 12 6 -ot Float64 \
    "$T" "$W/sum.tif"
total=$(ogrinfo -q -dialect SQLite -sql 'SELECT SUM(weights) AS s FROM "tiny.L3b"' "$T" |
    sed -n 's/.*s (Real) = //p')
mean=$(gdalinfo -stats "$W/sum.tif" | sed -n 's/.*STATISTICS_MEAN=//p')
near "gridded weights" "$(awk -v m="$mean" 'BEGIN { printf "%.8f", m * 72 }')" "$total" 1e-3

# NASA's own layout (netCDF named dimensions, 2160 rows, two bins). The
# position of bin 89250 is from the L3bin R package.
csv "$W/s.csv" "$S" -lco GEOMETRY=AS_XY
near "SeaWiFS bins" "$(rows "$W/s.csv")" 2 0
near "lon of 89250" "$(sed -n 3p "$W/s.csv" | cut -d, -f1)" 170.5534351 1e-6
near "lat of 89250" "$(sed -n 3p "$W/s.csv" | cut -d, -f2)" -75.95833333 1e-6
csv "$W/p.csv" "$S" -oo GEOMETRY=POLYGON -lco GEOMETRY=AS_WKT
grep -q '^"POLYGON' "$W/p.csv" || fail "polygons"
echo "l3bin OK"
