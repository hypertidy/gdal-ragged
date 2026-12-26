// The L3BIN driver's dataset: the bins as a layer and, for raster opens, as
// a global lon/lat grid whose rows are the bin rows. Each pixel holds the
// values of the bin its centre falls in.
#include "l3bindataset.hpp"

#include <algorithm>
#include <cstring>
#include <limits>

namespace ragged
{

namespace
{

constexpr const char *PREFIX = "L3BIN:";
constexpr int BLOCK_ROWS = 64;

enum class Value
{
    Weights,
    NObs,
    NScenes,
    Sum,
    SumSquared,
    Mean
};

class L3BinDataset final : public GDALDataset
{
    friend class L3BinBand;

  public:
    static GDALDataset *Open(GDALOpenInfo *poOpenInfo);

    int GetLayerCount() const override { return m_poLayer ? 1 : 0; }
    using GDALDataset::GetLayer;
    const OGRLayer *GetLayer(int i) const override
    {
        return i == 0 ? m_poLayer.get() : nullptr;
    }
    Capability TestCapability(const char *) const override { return false; }
    const OGRSpatialReference *GetSpatialRef() const override { return &m_srs; }
    CPLErr GetGeoTransform(GDALGeoTransform &gt) const override;

  private:
    // Table rows of a range of grid rows, kept for the other bands' reads of
    // the same block.
    template <class T> struct Slice
    {
        GIntBig start = -1;
        size_t count = 0;
        std::vector<T> rows{};
        bool Holds(GIntBig s, size_t n) const { return start == s && count == n; }
    };

    const std::vector<BinRecord> *Bins(GIntBig start, size_t count);
    const std::vector<SumRecord> *Sums(size_t p, GIntBig start, size_t count);

    std::unique_ptr<L3BinFile> m_file{};
    std::unique_ptr<OGRLayer> m_poLayer{};
    OGRSpatialReference m_srs{};
    Slice<BinRecord> m_bins{};
    std::vector<Slice<SumRecord>> m_sums{};
};

class L3BinBand final : public GDALRasterBand
{
  public:
    L3BinBand(L3BinDataset *poDSIn, int nBandIn, Value eValue, size_t product,
              const std::string &osName)
        : m_eValue(eValue), m_product(product)
    {
        poDS = poDSIn;
        nBand = nBandIn;
        eDataType = GDT_Float32;
        nBlockXSize = poDSIn->GetRasterXSize();
        nBlockYSize = std::min(BLOCK_ROWS, poDSIn->GetRasterYSize());
        SetDescription(osName.c_str());
    }

    double GetNoDataValue(int *pbSuccess) override
    {
        if (pbSuccess)
            *pbSuccess = TRUE;
        return std::numeric_limits<double>::quiet_NaN();
    }

  protected:
    CPLErr IReadBlock(int, int nBlockYOff, void *pImage) override;
    int IGetDataCoverageStatus(int nXOff, int nYOff, int nXSize, int nYSize,
                               int nMaskFlagStop, double *pdfDataPct) override;

  private:
    const Value m_eValue;
    const size_t m_product;
};

CPLErr L3BinDataset::GetGeoTransform(GDALGeoTransform &gt) const
{
    if (nBands == 0)
        return CE_Failure;
    const double h = 180.0 / nRasterYSize;
    const double v[6] = {-180.0, 360.0 / nRasterXSize, 0, 90.0, 0, -h};
    for (int i = 0; i < 6; ++i)
        gt[i] = v[i];
    return CE_None;
}

const std::vector<BinRecord> *L3BinDataset::Bins(GIntBig start, size_t count)
{
    if (!m_bins.Holds(start, count))
    {
        m_bins.start = -1;
        if (!m_file->ReadBins(start, count, m_bins.rows))
            return nullptr;
        m_bins.start = start;
        m_bins.count = count;
    }
    return &m_bins.rows;
}

const std::vector<SumRecord> *L3BinDataset::Sums(size_t p, GIntBig start,
                                                 size_t count)
{
    auto &slice = m_sums[p];
    if (!slice.Holds(start, count))
    {
        slice.start = -1;
        if (!m_file->ReadSums(p, start, count, slice.rows))
            return nullptr;
        slice.start = start;
        slice.count = count;
    }
    return &slice.rows;
}

CPLErr L3BinBand::IReadBlock(int, int nBlockYOff, void *pImage)
{
    auto poGDS = static_cast<L3BinDataset *>(poDS);
    L3BinFile &file = *poGDS->m_file;
    const RowGrid &grid = file.Grid();
    auto *out = static_cast<float *>(pImage);
    std::fill(out, out + static_cast<size_t>(nBlockXSize) * nBlockYSize,
              std::numeric_limits<float>::quiet_NaN());

    // Raster lines run north to south, bin rows south to north.
    const int line0 = nBlockYOff * nBlockYSize;
    const int line1 = std::min(line0 + nBlockYSize, nRasterYSize);
    const int rowLo = nRasterYSize - line1;
    const int rowHi = nRasterYSize - 1 - line0;
    const GIntBig start = file.RowStart(rowLo);
    const auto count = static_cast<size_t>(file.RowStart(rowHi + 1) - start);
    if (count == 0)
        return CE_None;
    const auto *bins = poGDS->Bins(start, count);
    if (!bins)
        return CE_Failure;
    const std::vector<SumRecord> *sums = nullptr;
    if (m_eValue == Value::Sum || m_eValue == Value::SumSquared ||
        m_eValue == Value::Mean)
    {
        sums = poGDS->Sums(m_product, start, count);
        if (!sums)
            return CE_Failure;
    }

    for (int row = rowLo; row <= rowHi; ++row)
    {
        float *line =
            out + static_cast<size_t>(nRasterYSize - 1 - row - line0) *
                      nBlockXSize;
        const GIntBig first = grid.FirstCell(row);
        const GIntBig n = grid.CellsInRow(row);
        const GIntBig nx = nBlockXSize;
        for (GIntBig t = file.RowStart(row); t < file.RowStart(row + 1); ++t)
        {
            const auto i = static_cast<size_t>(t - start);
            const BinRecord &bin = (*bins)[i];
            float v = 0;
            switch (m_eValue)
            {
                case Value::Weights: v = bin.weights; break;
                case Value::NObs: v = bin.nobs; break;
                case Value::NScenes: v = bin.nscenes; break;
                case Value::Sum: v = (*sums)[i].sum; break;
                case Value::SumSquared: v = (*sums)[i].sum_squared; break;
                case Value::Mean:
                    v = static_cast<float>(
                        static_cast<double>((*sums)[i].sum) / bin.weights);
                    break;
            }
            // Pixels c whose centre is in cell k of n, in integers:
            // k / n <= (2c + 1) / 2nx < (k + 1) / n
            const GIntBig k = static_cast<GIntBig>(bin.bin_num) - first;
            if (k < 0 || k >= n)
            {
                CPLError(CE_Failure, CPLE_AppDefined,
                         "Bin %u is not in the row its index says",
                         bin.bin_num);
                return CE_Failure;
            }
            const auto edge = [n, nx](GIntBig j)
            { return (2 * nx * j + n - 1) / (2 * n); };
            for (GIntBig c = edge(k); c < edge(k + 1); ++c)
                line[c] = v;
        }
    }
    return CE_None;
}

int L3BinBand::IGetDataCoverageStatus(int, int nYOff, int, int nYSize, int,
                                      double *pdfDataPct)
{
    // From the row index alone: only rows with no bins at all are known empty.
    const L3BinFile &file = *static_cast<L3BinDataset *>(poDS)->m_file;
    const int rowLo = nRasterYSize - (nYOff + nYSize);
    const int rowHi = nRasterYSize - 1 - nYOff;
    const bool bEmpty = file.RowStart(rowLo) == file.RowStart(rowHi + 1);
    if (pdfDataPct)
        *pdfDataPct = bEmpty ? 0.0 : -1.0;
    return bEmpty ? GDAL_DATA_COVERAGE_STATUS_EMPTY
                  : GDAL_DATA_COVERAGE_STATUS_DATA |
                        GDAL_DATA_COVERAGE_STATUS_EMPTY;
}

GDALDataset *L3BinDataset::Open(GDALOpenInfo *poOpenInfo)
{
    if (!L3BinIdentify(poOpenInfo))
        return nullptr;
    if (poOpenInfo->eAccess == GA_Update)
    {
        ReportUpdateNotSupportedByDriver("L3BIN");
        return nullptr;
    }
    std::string osPath = poOpenInfo->pszFilename;
    if (STARTS_WITH_CI(osPath.c_str(), PREFIX))
        osPath = osPath.substr(strlen(PREFIX));

    const char *pszGeometry = CSLFetchNameValueDef(
        poOpenInfo->papszOpenOptions, "GEOMETRY", "POINT");
    const char *pszValues =
        CSLFetchNameValueDef(poOpenInfo->papszOpenOptions, "VALUES", "SUMS");
    Geometry eGeometry = Geometry::Point;
    if (EQUAL(pszGeometry, "POLYGON"))
        eGeometry = Geometry::Polygon;
    else if (EQUAL(pszGeometry, "NONE"))
        eGeometry = Geometry::None;
    else if (!EQUAL(pszGeometry, "POINT"))
    {
        CPLError(CE_Failure, CPLE_IllegalArg, "Invalid GEOMETRY=%s",
                 pszGeometry);
        return nullptr;
    }
    const bool bMean = EQUAL(pszValues, "MEAN");
    if (!bMean && !EQUAL(pszValues, "SUMS"))
    {
        CPLError(CE_Failure, CPLE_IllegalArg, "Invalid VALUES=%s", pszValues);
        return nullptr;
    }

    auto poDS = std::make_unique<L3BinDataset>();
    poDS->m_file = L3BinFile::Open(osPath);
    if (!poDS->m_file)
        return nullptr;
    const L3BinFile &file = *poDS->m_file;
    poDS->SetDescription(poOpenInfo->pszFilename);
    poDS->m_srs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    poDS->m_srs.importFromEPSG(4326);
    CPLStringList aosMetadata(file.Metadata());  // GDAL 3.12 wants it mutable
    poDS->SetMetadata(aosMetadata.List());
    poDS->m_sums.resize(file.Products().size());

    const int nKinds =
        poOpenInfo->nOpenFlags & (GDAL_OF_RASTER | GDAL_OF_VECTOR);
    if (nKinds != GDAL_OF_RASTER)
        poDS->m_poLayer =
            NewL3BinLayer(*poDS->m_file, poDS.get(),
                          CPLGetBasenameSafe(osPath.c_str()), eGeometry, bMean);
    if (nKinds != GDAL_OF_VECTOR)
    {
        poDS->nRasterYSize = file.Grid().Rows();
        poDS->nRasterXSize = 2 * file.Grid().Rows();
        const auto add =
            [&poDS](Value eValue, size_t product, const std::string &osName)
        {
            const int n = poDS->GetRasterCount() + 1;
            poDS->SetBand(
                n, new L3BinBand(poDS.get(), n, eValue, product, osName));
        };
        add(Value::Weights, 0, "weights");
        add(Value::NObs, 0, "nobs");
        add(Value::NScenes, 0, "nscenes");
        for (size_t p = 0; p < file.Products().size(); ++p)
        {
            const std::string &name = file.Products()[p];
            if (bMean)
            {
                add(Value::Mean, p, name);
                continue;
            }
            add(Value::Sum, p, name + "_sum");
            add(Value::SumSquared, p, name + "_sum_squared");
        }
    }
    return poDS.release();
}

}  // namespace

int L3BinIdentify(GDALOpenInfo *poOpenInfo)
{
    if (STARTS_WITH_CI(poOpenInfo->pszFilename, PREFIX))
        return TRUE;
    // Plain paths: only HDF5 files named as NASA names them, so that other
    // netCDF files go to the netCDF driver.
    static const char SIGNATURE[] = "\x89HDF\r\n\x1a\n";
    return poOpenInfo->nHeaderBytes >= 8 &&
           memcmp(poOpenInfo->pabyHeader, SIGNATURE, 8) == 0 &&
           strstr(CPLGetFilename(poOpenInfo->pszFilename), ".L3b") != nullptr;
}

GDALDataset *L3BinOpen(GDALOpenInfo *poOpenInfo)
{
    return L3BinDataset::Open(poOpenInfo);
}

const char *L3BinOpenOptionList()
{
    return "<OpenOptionList>"
           "  <Option name='GEOMETRY' type='string-select' default='POINT' "
           "scope='vector' description='Geometry of each bin'>"
           "    <Value>POINT</Value>"
           "    <Value>POLYGON</Value>"
           "    <Value>NONE</Value>"
           "  </Option>"
           "  <Option name='VALUES' type='string-select' default='SUMS' "
           "scope='raster,vector' description='Products as stored (sum and "
           "sum_squared) or as means (sum / weights)'>"
           "    <Value>SUMS</Value>"
           "    <Value>MEAN</Value>"
           "  </Option>"
           "</OpenOptionList>";
}

}  // namespace ragged
