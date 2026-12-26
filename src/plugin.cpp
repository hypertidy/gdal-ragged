// Registers the L3BIN driver.
#include "l3bindataset.hpp"

extern "C" void CPL_DLL GDALRegisterMe();

void GDALRegisterMe()
{
    if (!GDAL_CHECK_VERSION("gdal-ragged"))
        return;
    if (GDALGetDriverByName("L3BIN") != nullptr)
        return;
    auto poDriver = new GDALDriver();
    poDriver->SetDescription("L3BIN");
    poDriver->SetMetadataItem(GDAL_DCAP_RASTER, "YES");
    poDriver->SetMetadataItem(GDAL_DCAP_VECTOR, "YES");
    poDriver->SetMetadataItem(GDAL_DCAP_VIRTUALIO, "YES");
    poDriver->SetMetadataItem(GDAL_DMD_LONGNAME,
                              "NASA ocean colour level 3 bins");
    poDriver->SetMetadataItem(GDAL_DMD_CONNECTION_PREFIX, "L3BIN:");
    poDriver->SetMetadataItem(GDAL_DMD_HELPTOPIC,
                              "https://github.com/hypertidy/gdal-ragged");
    poDriver->SetMetadataItem(GDAL_DMD_OPENOPTIONLIST,
                              ragged::L3BinOpenOptionList());
    poDriver->pfnIdentify = ragged::L3BinIdentify;
    poDriver->pfnOpen = ragged::L3BinOpen;
    GetGDALDriverManager()->RegisterDriver(poDriver);
}
