"""Write tiny.L3b.nc: an 18-row bin grid laid out like NASA's files.

Every bin is present except all of row 4 and every third bin of row 9.
Products: ones (sum = weights, so the mean is 1) and lat (the mean is the
bin's centre latitude).
"""
import sys
import h5py
import numpy as np

N = 18
lat = (np.arange(N) + 0.5) * 180 / N - 90
num = np.trunc(2 * N * np.cos(np.radians(lat)) + 0.5).astype("u4")
base = np.concatenate([[1], 1 + np.cumsum(num)[:-1]]).astype("u4")

bins, extent, begin = [], [], []
for r in range(N):
    b = base[r] + np.arange(num[r], dtype="u4")
    if r == 4:
        b = b[:0]
    if r == 9:
        b = b[np.arange(len(b)) % 3 != 0]
    bins.append(b)
    extent.append(len(b))
    begin.append(b[0] if len(b) else 0)
bins = np.concatenate(bins)
row = np.searchsorted(base, bins, "right") - 1

bl = np.zeros(len(bins), [("bin_num", "<u4"), ("nobs", "<i2"), ("nscenes", "<i2"),
                          ("weights", "<f4"), ("time_rec", "<f4")])
bl["bin_num"] = bins
bl["nobs"] = 1 + bins % 4
bl["nscenes"] = 1
bl["weights"] = np.sqrt(bl["nobs"])
ix = np.zeros(N, [("start_num", "<u4"), ("begin", "<u4"), ("extent", "<u4"), ("max", "<u4")])
ix["start_num"], ix["begin"], ix["extent"], ix["max"] = base, begin, extent, num

with h5py.File(sys.argv[1], "w") as h:
    h.attrs["title"] = "Synthetic level-3 binned data"
    g = h.create_group("level-3_binned_data")
    kw = dict(chunks=(64,), compression="gzip", shuffle=True)
    g.create_dataset("BinList", data=bl, **kw)
    g.create_dataset("BinIndex", data=ix)
    for name, mean in (("ones", np.ones(len(bins))), ("lat", lat[row])):
        d = np.zeros(len(bins), [("sum", "<f4"), ("sum_squared", "<f4")])
        d["sum"] = mean * bl["weights"]
        d["sum_squared"] = mean**2 * bl["weights"]
        g.create_dataset(name, data=d, **kw)
print(len(bins), "of", num.sum(), "bins")
