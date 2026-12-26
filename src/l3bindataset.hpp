#ifndef GDAL_RAGGED_L3BINDATASET_HPP
#define GDAL_RAGGED_L3BINDATASET_HPP

#include "l3binfile.hpp"

#include "ogrsf_frmts.h"

#include <utility>

namespace ragged
{

// What TestCapability() returns: int up to GDAL 3.13, bool from 3.14.
using Capability =
    decltype(std::declval<const GDALDataset &>().TestCapability(""));

enum class Geometry
{
    Point,
    Polygon,
    None
};

std::unique_ptr<OGRLayer> NewL3BinLayer(L3BinFile &file, GDALDataset *poDS,
                                        const std::string &osName,
                                        Geometry eGeometry, bool bMean);

int L3BinIdentify(GDALOpenInfo *poOpenInfo);
GDALDataset *L3BinOpen(GDALOpenInfo *poOpenInfo);
const char *L3BinOpenOptionList();

}  // namespace ragged

#endif
