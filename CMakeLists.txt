cmake_minimum_required(VERSION 3.16)
project(gdal_ragged VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(GDAL 3.12 CONFIG REQUIRED)

# GDAL loads plugins named gdal_<NAME> from GDAL_DRIVER_PATH and calls
# GDALRegisterMe().
add_library(gdal_RAGGED MODULE
  src/plugin.cpp
  src/l3bindataset.cpp
  src/l3binlayer.cpp
  src/l3binfile.cpp)
set_target_properties(gdal_RAGGED PROPERTIES PREFIX "")
target_link_libraries(gdal_RAGGED PRIVATE GDAL::GDAL)
target_compile_options(gdal_RAGGED PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)

include(GNUInstallDirs)
set(GDAL_RAGGED_PLUGIN_DIR "${CMAKE_INSTALL_LIBDIR}/gdalplugins" CACHE STRING
    "Install directory for the plugin, relative to the install prefix or absolute (point GDAL_DRIVER_PATH at it)")
install(TARGETS gdal_RAGGED LIBRARY DESTINATION ${GDAL_RAGGED_PLUGIN_DIR}
        COMPONENT plugin)

enable_testing()
# Setting GDAL_DRIVER_PATH hides GDAL's own plugin directory (where
# conda-forge puts HDF5), so the tests list it too.
find_program(GDAL_RAGGED_GDAL_CONFIG gdal-config)
if(GDAL_RAGGED_GDAL_CONFIG)
  execute_process(COMMAND ${GDAL_RAGGED_GDAL_CONFIG} --plugindir
                  OUTPUT_VARIABLE GDAL_OWN_PLUGIN_DIR
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
add_test(NAME l3bin
  COMMAND ${CMAKE_COMMAND} -E env
          "GDAL_DRIVER_PATH=$<TARGET_FILE_DIR:gdal_RAGGED>:${GDAL_OWN_PLUGIN_DIR}"
          sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/l3bin.sh
          ${CMAKE_CURRENT_SOURCE_DIR}/tests/data
          ${CMAKE_CURRENT_BINARY_DIR}/test-l3bin)
