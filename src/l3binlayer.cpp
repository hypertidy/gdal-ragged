// The bins as a vector layer: one feature per bin in the file, its geometry
// computed from the bin number. FID = bin number.
#include "l3bindataset.hpp"

#include <algorithm>

namespace ragged
{

namespace
{

constexpr GIntBig BATCH = 65536;

enum Field
{
    BIN_NUM,
    NOBS,
    NSCENES,
    WEIGHTS,
    TIME_REC,
    FIRST_PRODUCT
};

class L3BinLayer final : public OGRLayer,
                         public OGRGetNextFeatureThroughRaw<L3BinLayer>
{
  public:
    L3BinLayer(L3BinFile &file, GDALDataset *poDS, const std::string &osName,
               Geometry eGeometry, bool bMean);
    ~L3BinLayer() override { m_poDefn->Release(); }

    void ResetReading() override;
    DEFINE_GET_NEXT_FEATURE_THROUGH_RAW(L3BinLayer)
    OGRFeature *GetFeature(GIntBig nFID) override;
    OGRErr SetNextByIndex(GIntBig nIndex) override;
    GIntBig GetFeatureCount(int bForce) override;
    OGRErr IGetExtent(int iGeomField, OGREnvelope *psExtent,
                      bool bForce) override;
    Capability TestCapability(const char *pszCap) const override;
    GDALDataset *GetDataset() override { return m_poDS; }

    using OGRLayer::GetLayerDefn;
    const OGRFeatureDefn *GetLayerDefn() const override { return m_poDefn; }

  private:
    struct Batch
    {
        GIntBig start = 0;
        std::vector<BinRecord> bins{};
        std::vector<std::vector<SumRecord>> sums{};
    };

    OGRFeature *GetNextRawFeature();
    int FieldsPerProduct() const { return m_bMean ? 1 : 2; }
    bool Load(Batch &batch, GIntBig start, size_t count);
    std::unique_ptr<OGRFeature> Make(const Batch &batch, size_t i, int row);

    L3BinFile &m_file;
    GDALDataset *m_poDS;
    OGRFeatureDefn *m_poDefn;
    const Geometry m_eGeometry;
    const bool m_bMean;

    bool m_bStarted = false;
    GIntBig m_next = 0;  // table row
    GIntBig m_end = 0;
    int m_row = 0;  // grid row of m_next
    Batch m_batch{};
};

L3BinLayer::L3BinLayer(L3BinFile &file, GDALDataset *poDS,
                       const std::string &osName, Geometry eGeometry,
                       bool bMean)
    : m_file(file), m_poDS(poDS), m_poDefn(new OGRFeatureDefn(osName.c_str())),
      m_eGeometry(eGeometry), m_bMean(bMean)
{
    SetDescription(osName.c_str());
    m_poDefn->Reference();
    m_poDefn->SetGeomType(wkbNone);
    if (eGeometry != Geometry::None)
    {
        OGRGeomFieldDefn oGeom(
            "", eGeometry == Geometry::Point ? wkbPoint : wkbPolygon);
        // A reference-counted copy, as features and clones of the definition
        // can outlive the dataset's own.
        auto poSRS = new OGRSpatialReference(*poDS->GetSpatialRef());
        oGeom.SetSpatialRef(poSRS);
        poSRS->Release();
        m_poDefn->AddGeomFieldDefn(&oGeom);
    }
    const auto add = [this](const std::string &osField, OGRFieldType eType,
                            OGRFieldSubType eSubType)
    {
        OGRFieldDefn oField(osField.c_str(), eType);
        oField.SetSubType(eSubType);
        m_poDefn->AddFieldDefn(&oField);
    };
    add("bin_num", OFTInteger64, OFSTNone);
    add("nobs", OFTInteger, OFSTInt16);
    add("nscenes", OFTInteger, OFSTInt16);
    add("weights", OFTReal, OFSTFloat32);
    add("time_rec", OFTReal, OFSTFloat32);
    for (const auto &product : file.Products())
    {
        if (bMean)
        {
            add(product, OFTReal, OFSTNone);
            continue;
        }
        add(product + "_sum", OFTReal, OFSTFloat32);
        add(product + "_sum_squared", OFTReal, OFSTFloat32);
    }
}

void L3BinLayer::ResetReading()
{
    m_bStarted = false;
    m_batch = Batch();
}

bool L3BinLayer::Load(Batch &batch, GIntBig start, size_t count)
{
    batch.start = start;
    batch.sums.assign(m_file.Products().size(), {});
    if (!m_file.ReadBins(start, count, batch.bins))
        return false;
    const int nPer = FieldsPerProduct();
    for (size_t p = 0; p < batch.sums.size(); ++p)
    {
        // Read only the products someone asked for.
        bool bWanted = false;
        for (int k = 0; k < nPer; ++k)
            bWanted = bWanted || !m_poDefn
                                      ->GetFieldDefn(FIRST_PRODUCT +
                                                     static_cast<int>(p) * nPer +
                                                     k)
                                      ->IsIgnored();
        if (bWanted && !m_file.ReadSums(p, start, count, batch.sums[p]))
            return false;
    }
    return true;
}

std::unique_ptr<OGRFeature> L3BinLayer::Make(const Batch &batch, size_t i,
                                             int row)
{
    const BinRecord &bin = batch.bins[i];
    auto poFeature = std::make_unique<OGRFeature>(m_poDefn);
    poFeature->SetFID(bin.bin_num);
    const auto wanted = [this](int iField)
    { return !m_poDefn->GetFieldDefn(iField)->IsIgnored(); };
    if (wanted(BIN_NUM))
        poFeature->SetField(BIN_NUM, static_cast<GIntBig>(bin.bin_num));
    if (wanted(NOBS))
        poFeature->SetField(NOBS, bin.nobs);
    if (wanted(NSCENES))
        poFeature->SetField(NSCENES, bin.nscenes);
    if (wanted(WEIGHTS))
        poFeature->SetField(WEIGHTS, bin.weights);
    if (wanted(TIME_REC))
        poFeature->SetField(TIME_REC, bin.time_rec);
    const int nPer = FieldsPerProduct();
    for (size_t p = 0; p < batch.sums.size(); ++p)
    {
        if (batch.sums[p].empty())
            continue;
        const SumRecord &rec = batch.sums[p][i];
        const int iField = FIRST_PRODUCT + static_cast<int>(p) * nPer;
        if (m_bMean)
        {
            poFeature->SetField(iField,
                                static_cast<double>(rec.sum) / bin.weights);
            continue;
        }
        if (wanted(iField))
            poFeature->SetField(iField, rec.sum);
        if (wanted(iField + 1))
            poFeature->SetField(iField + 1, rec.sum_squared);
    }

    if (m_eGeometry == Geometry::None ||
        m_poDefn->GetGeomFieldDefn(0)->IsIgnored())
        return poFeature;
    const Cell cell = m_file.Grid().Bounds(bin.bin_num, row);
    std::unique_ptr<OGRGeometry> poGeom;
    if (m_eGeometry == Geometry::Point)
        poGeom = std::make_unique<OGRPoint>(cell.Lon(), cell.Lat());
    else
        poGeom = std::make_unique<OGRPolygon>(cell.west, cell.south, cell.east,
                                              cell.north);
    poGeom->assignSpatialReference(
        m_poDefn->GetGeomFieldDefn(0)->GetSpatialRef());
    poFeature->SetGeometryDirectly(poGeom.release());
    return poFeature;
}

OGRFeature *L3BinLayer::GetNextRawFeature()
{
    const RowGrid &grid = m_file.Grid();
    if (!m_bStarted)
    {
        m_bStarted = true;
        m_next = 0;
        m_end = m_file.Size();
        if (m_poFilterGeom)
        {
            // Latitude limits are a range of the table.
            if (m_sFilterEnvelope.MaxY < -90 || m_sFilterEnvelope.MinY > 90)
                m_end = 0;
            else
            {
                // One row wider, for polygons that touch the filter's edge.
                const int lo =
                    std::max(grid.RowOfLat(m_sFilterEnvelope.MinY) - 1, 0);
                const int hi = std::min(
                    grid.RowOfLat(m_sFilterEnvelope.MaxY) + 1, grid.Rows() - 1);
                m_next = m_file.RowStart(lo);
                m_end = m_file.RowStart(hi + 1);
            }
        }
        m_row = 0;
        m_batch = Batch();
    }
    while (m_next < m_end)
    {
        const GIntBig nBatchEnd =
            m_batch.start + static_cast<GIntBig>(m_batch.bins.size());
        if (m_batch.bins.empty() || m_next >= nBatchEnd ||
            m_next < m_batch.start)
        {
            if (!Load(m_batch, m_next,
                      static_cast<size_t>(std::min(BATCH, m_end - m_next))))
            {
                m_next = m_end;
                return nullptr;
            }
        }
        while (m_file.RowStart(m_row + 1) <= m_next)
            ++m_row;
        const size_t i = static_cast<size_t>(m_next - m_batch.start);
        ++m_next;
        if (m_poFilterGeom)
        {
            // Skip on longitude before building a feature.
            const Cell c = grid.Bounds(m_batch.bins[i].bin_num, m_row);
            if (c.east < m_sFilterEnvelope.MinX ||
                c.west > m_sFilterEnvelope.MaxX)
                continue;
        }
        return Make(m_batch, i, m_row).release();
    }
    return nullptr;
}

OGRErr L3BinLayer::SetNextByIndex(GIntBig nIndex)
{
    if (m_poFilterGeom || m_poAttrQuery)
        return OGRLayer::SetNextByIndex(nIndex);
    if (nIndex < 0 || nIndex >= m_file.Size())
        return OGRERR_NON_EXISTING_FEATURE;
    m_bStarted = true;
    m_next = nIndex;
    m_end = m_file.Size();
    m_row = 0;
    return OGRERR_NONE;
}

OGRFeature *L3BinLayer::GetFeature(GIntBig nFID)
{
    if (!m_file.Grid().Contains(nFID))
        return nullptr;
    const int row = m_file.Grid().RowOfCell(nFID);
    const GIntBig start = m_file.RowStart(row);
    std::vector<BinRecord> bins;
    if (!m_file.ReadBins(
            start, static_cast<size_t>(m_file.RowStart(row + 1) - start), bins))
        return nullptr;
    const auto it = std::lower_bound(bins.begin(), bins.end(), nFID,
                                     [](const BinRecord &b, GIntBig n)
                                     { return b.bin_num < n; });
    if (it == bins.end() || it->bin_num != nFID)
        return nullptr;
    Batch one;
    if (!Load(one, start + (it - bins.begin()), 1))
        return nullptr;
    return Make(one, 0, row).release();
}

GIntBig L3BinLayer::GetFeatureCount(int bForce)
{
    if (m_poFilterGeom || m_poAttrQuery)
        return OGRLayer::GetFeatureCount(bForce);
    return m_file.Size();
}

OGRErr L3BinLayer::IGetExtent(int, OGREnvelope *psExtent, bool bForce)
{
    if (!bForce || m_file.Size() == 0)
        return OGRERR_FAILURE;
    OGREnvelope env;
    std::vector<BinRecord> bins;
    int row = 0;
    for (GIntBig start = 0; start < m_file.Size(); start += BATCH)
    {
        const auto n =
            static_cast<size_t>(std::min(BATCH, m_file.Size() - start));
        if (!m_file.ReadBins(start, n, bins))
            return OGRERR_FAILURE;
        for (size_t i = 0; i < n; ++i)
        {
            while (m_file.RowStart(row + 1) <= start + static_cast<GIntBig>(i))
                ++row;
            const Cell c = m_file.Grid().Bounds(bins[i].bin_num, row);
            if (m_eGeometry == Geometry::Point)
                env.Merge(c.Lon(), c.Lat());
            else
            {
                env.Merge(c.west, c.south);
                env.Merge(c.east, c.north);
            }
        }
    }
    *psExtent = env;
    return OGRERR_NONE;
}

Capability L3BinLayer::TestCapability(const char *pszCap) const
{
    if (EQUAL(pszCap, OLCFastFeatureCount) ||
        EQUAL(pszCap, OLCFastSetNextByIndex))
        return !m_poFilterGeom && !m_poAttrQuery;
    return EQUAL(pszCap, OLCRandomRead) || EQUAL(pszCap, OLCIgnoreFields) ||
           EQUAL(pszCap, OLCFastSpatialFilter) ||
           EQUAL(pszCap, OLCStringsAsUTF8);
}

}  // namespace

std::unique_ptr<OGRLayer> NewL3BinLayer(L3BinFile &file, GDALDataset *poDS,
                                        const std::string &osName,
                                        Geometry eGeometry, bool bMean)
{
    return std::make_unique<L3BinLayer>(file, poDS, osName, eGeometry, bMean);
}

}  // namespace ragged
