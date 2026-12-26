// Reads NASA OBPG level 3 bin files (HDF5/netCDF-4) through GDAL's
// multidimensional API: a table of bins, sorted by number, with one entry
// per latitude row saying how many of the table's rows it owns.
#ifndef GDAL_RAGGED_L3BINFILE_HPP
#define GDAL_RAGGED_L3BINFILE_HPP

#include "rowgrid.hpp"

#include <memory>
#include <string>
#include <vector>

#include "gdal_multidim_cpp.h"
#include "gdal_priv.h"

namespace ragged
{

struct BinRecord  // of BinList
{
    GUInt32 bin_num;
    GInt16 nobs;
    GInt16 nscenes;
    float weights;
    float time_rec;
};

struct SumRecord  // of each product
{
    float sum;
    float sum_squared;
};

class L3BinFile
{
  public:
    static std::unique_ptr<L3BinFile> Open(const std::string &osPath);

    const RowGrid &Grid() const { return m_grid; }
    GIntBig Size() const { return m_rowStart.back(); }
    // Table rows [RowStart(row), RowStart(row + 1)) are the bins of grid row
    // `row`.
    GIntBig RowStart(int row) const { return m_rowStart[row]; }

    const std::vector<std::string> &Products() const { return m_products; }
    const CPLStringList &Metadata() const { return m_metadata; }

    bool ReadBins(GIntBig start, size_t count, std::vector<BinRecord> &out);
    bool ReadSums(size_t product, GIntBig start, size_t count,
                  std::vector<SumRecord> &out);

  private:
    bool Init(const std::string &osPath);

    std::unique_ptr<GDALDataset> m_poDS{};
    std::shared_ptr<GDALMDArray> m_binList{};
    std::vector<std::shared_ptr<GDALMDArray>> m_sums{};
    std::vector<std::string> m_products{};
    std::vector<GIntBig> m_rowStart{};
    RowGrid m_grid{};
    CPLStringList m_metadata{};
};

}  // namespace ragged

#endif
