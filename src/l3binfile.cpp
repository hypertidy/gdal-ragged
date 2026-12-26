#include "l3binfile.hpp"

#include <cstddef>

namespace ragged
{

namespace
{

constexpr const char *GROUP = "level-3_binned_data";

struct IndexRecord  // of BinIndex
{
    GUInt32 start_num;
    GUInt32 begin;
    GUInt32 extent;
    GUInt32 max;
};

using Components = std::vector<std::unique_ptr<GDALEDTComponent>>;

void Add(Components &c, const char *name, size_t offset, GDALDataType eType)
{
    c.push_back(std::make_unique<GDALEDTComponent>(
        name, offset, GDALExtendedDataType::Create(eType)));
}

GDALExtendedDataType BinType()
{
    Components c;
    Add(c, "bin_num", offsetof(BinRecord, bin_num), GDT_UInt32);
    Add(c, "nobs", offsetof(BinRecord, nobs), GDT_Int16);
    Add(c, "nscenes", offsetof(BinRecord, nscenes), GDT_Int16);
    Add(c, "weights", offsetof(BinRecord, weights), GDT_Float32);
    Add(c, "time_rec", offsetof(BinRecord, time_rec), GDT_Float32);
    return GDALExtendedDataType::Create("binListType", sizeof(BinRecord),
                                        std::move(c));
}

GDALExtendedDataType SumType()
{
    Components c;
    Add(c, "sum", offsetof(SumRecord, sum), GDT_Float32);
    Add(c, "sum_squared", offsetof(SumRecord, sum_squared), GDT_Float32);
    return GDALExtendedDataType::Create("binDataType", sizeof(SumRecord),
                                        std::move(c));
}

GDALExtendedDataType IndexType()
{
    Components c;
    Add(c, "start_num", offsetof(IndexRecord, start_num), GDT_UInt32);
    Add(c, "begin", offsetof(IndexRecord, begin), GDT_UInt32);
    Add(c, "extent", offsetof(IndexRecord, extent), GDT_UInt32);
    Add(c, "max", offsetof(IndexRecord, max), GDT_UInt32);
    return GDALExtendedDataType::Create("binIndexType", sizeof(IndexRecord),
                                        std::move(c));
}

bool HasComponents(const GDALMDArray &array,
                   std::initializer_list<const char *> names)
{
    const auto &dt = array.GetDataType();
    if (array.GetDimensionCount() != 1 || dt.GetClass() != GEDTC_COMPOUND)
        return false;
    for (const char *name : names)
    {
        bool found = false;
        for (const auto &c : dt.GetComponents())
            found = found || c->GetName() == name;
        if (!found)
            return false;
    }
    return true;
}

template <class T>
bool ReadSlice(const GDALMDArray &array, const GDALExtendedDataType &type,
               GIntBig start, size_t count, std::vector<T> &out)
{
    out.resize(count);
    if (count == 0)
        return true;
    const GUInt64 anStart[] = {static_cast<GUInt64>(start)};
    const size_t anCount[] = {count};
    return array.Read(anStart, anCount, nullptr, nullptr, type, out.data(),
                      out.data(), count * sizeof(T));
}

}  // namespace

std::unique_ptr<L3BinFile> L3BinFile::Open(const std::string &osPath)
{
    auto file = std::make_unique<L3BinFile>();
    if (!file->Init(osPath))
        return nullptr;
    return file;
}

bool L3BinFile::Init(const std::string &osPath)
{
    // netCDF first: these files have unlimited dimensions, whose size GDAL's
    // HDF5 driver takes from the (empty) dimension scale rather than the
    // array. HDF5 serves files whose arrays have no named dimensions, which
    // the netCDF driver leaves out.
    std::shared_ptr<GDALGroup> root, group;
    std::shared_ptr<GDALMDArray> binIndex;
    for (const char *pszDriver : {"netCDF", "HDF5"})
    {
        if (GDALGetDriverByName(pszDriver) == nullptr)
            continue;
        const char *const apszDrivers[] = {pszDriver, nullptr};
        CPLErrorHandlerPusher oQuiet(CPLQuietErrorHandler);
        CPLErrorStateBackuper oBackuper;
        root.reset();
        group.reset();
        binIndex.reset();
        m_binList.reset();
        m_poDS.reset(GDALDataset::Open(osPath.c_str(), GDAL_OF_MULTIDIM_RASTER,
                                       apszDrivers));
        root = m_poDS ? m_poDS->GetRootGroup() : nullptr;
        group = root ? root->OpenGroup(GROUP) : nullptr;
        m_binList = group ? group->OpenMDArray("BinList") : nullptr;
        binIndex = group ? group->OpenMDArray("BinIndex") : nullptr;
        if (m_binList && binIndex &&
            HasComponents(*m_binList, {"bin_num", "nobs", "nscenes", "weights",
                                       "time_rec"}) &&
            HasComponents(*binIndex, {"start_num", "begin", "extent", "max"}) &&
            binIndex->GetDimensions()[0]->GetSize() > 0)
            break;
        binIndex.reset();
    }
    if (!binIndex)
    {
        CPLError(CE_Failure, CPLE_OpenFailed,
                 "%s: cannot read /%s/BinList and BinIndex with GDAL's netCDF "
                 "or HDF5 driver",
                 osPath.c_str(), GROUP);
        return false;
    }

    const GUInt64 nRows = binIndex->GetDimensions()[0]->GetSize();
    if (nRows > 1000000)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: BinIndex has %s rows",
                 osPath.c_str(), std::to_string(nRows).c_str());
        return false;
    }
    std::vector<IndexRecord> index;
    if (!ReadSlice(*binIndex, IndexType(), 0, static_cast<size_t>(nRows),
                   index))
        return false;

    // The file states its own grid; check it is the one computed here, as
    // positions come from the computed one.
    m_grid = RowGrid::IntegerizedSinusoidal(static_cast<int>(nRows));
    m_rowStart.assign(1, 0);
    for (int r = 0; r < m_grid.Rows(); ++r)
    {
        // Some files leave start_num at 0 in rows without bins.
        const bool bStartOk = index[r].start_num == m_grid.FirstCell(r) ||
                              (index[r].start_num == 0 && index[r].extent == 0);
        if (!bStartOk ||
            index[r].max != m_grid.CellsInRow(r) ||
            index[r].extent > index[r].max)
        {
            CPLError(CE_Failure, CPLE_AppDefined,
                     "%s: BinIndex row %d is not from the %d-row integerized "
                     "sinusoidal grid",
                     osPath.c_str(), r, m_grid.Rows());
            return false;
        }
        m_rowStart.push_back(m_rowStart.back() + index[r].extent);
    }
    const GUInt64 nBins = m_binList->GetDimensions()[0]->GetSize();
    if (static_cast<GUInt64>(Size()) != nBins)
    {
        CPLError(CE_Failure, CPLE_AppDefined,
                 "%s: BinIndex counts %s bins but BinList has %s",
                 osPath.c_str(), std::to_string(Size()).c_str(),
                 std::to_string(nBins).c_str());
        return false;
    }

    for (const auto &name : group->GetMDArrayNames())
    {
        if (name == "BinList" || name == "BinIndex")
            continue;
        auto array = group->OpenMDArray(name);
        if (array && HasComponents(*array, {"sum", "sum_squared"}) &&
            array->GetDimensions()[0]->GetSize() == nBins)
        {
            m_products.push_back(name);
            m_sums.push_back(std::move(array));
        }
    }
    for (const auto &attr : root->GetAttributes())
    {
        if (const char *pszValue = attr->ReadAsString())
            m_metadata.SetNameValue(attr->GetName().c_str(), pszValue);
    }
    return true;
}

bool L3BinFile::ReadBins(GIntBig start, size_t count,
                         std::vector<BinRecord> &out)
{
    static const auto type = BinType();
    if (!ReadSlice(*m_binList, type, start, count, out))
        return false;
    for (const auto &rec : out)
    {
        if (!m_grid.Contains(rec.bin_num))
        {
            CPLError(CE_Failure, CPLE_AppDefined,
                     "Bin number %u is outside the grid", rec.bin_num);
            return false;
        }
    }
    return true;
}

bool L3BinFile::ReadSums(size_t product, GIntBig start, size_t count,
                         std::vector<SumRecord> &out)
{
    static const auto type = SumType();
    return ReadSlice(*m_sums[product], type, start, count, out);
}

}  // namespace ragged
