// Global grids made of latitude rows, each with its own number of cells
// ("ragged" rows). Knows nothing about files: cell number to position and back.
#ifndef GDAL_RAGGED_ROWGRID_HPP
#define GDAL_RAGGED_ROWGRID_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace ragged
{

struct Cell
{
    double west, south, east, north;
    double Lon() const { return (west + east) / 2; }
    double Lat() const { return (south + north) / 2; }
};

// Rows run south to north and have equal height; cells run west to east from
// 180W. Cell numbers are consecutive along rows, starting at FirstCell(0).
class RowGrid
{
  public:
    // The integerized sinusoidal grid of NASA's level 3 bins; bins from 1.
    static RowGrid IntegerizedSinusoidal(int nRows)
    {
        constexpr double PI = 3.14159265358979323846;
        RowGrid g;
        g.m_first.reserve(static_cast<size_t>(nRows) + 1);
        g.m_first.push_back(1);
        for (int r = 0; r < nRows; ++r)
        {
            const double lat = (r + 0.5) * 180.0 / nRows - 90.0;
            const auto n = static_cast<int64_t>(
                2.0 * nRows * std::cos(lat * PI / 180.0) + 0.5);
            g.m_first.push_back(g.m_first.back() + n);
        }
        return g;
    }

    int Rows() const { return static_cast<int>(m_first.size()) - 1; }
    int64_t FirstCell(int row) const { return m_first[row]; }
    int64_t CellsInRow(int row) const { return m_first[row + 1] - m_first[row]; }
    bool Contains(int64_t cell) const
    {
        return cell >= m_first.front() && cell < m_first.back();
    }

    int RowOfLat(double lat) const
    {
        const double r = std::floor((lat + 90.0) * Rows() / 180.0);
        return static_cast<int>(std::clamp(r, 0.0, Rows() - 1.0));
    }

    int RowOfCell(int64_t cell) const
    {
        return static_cast<int>(
            std::upper_bound(m_first.begin(), m_first.end(), cell) -
            m_first.begin() - 1);
    }

    int64_t CellAt(int row, double lon) const
    {
        const double n = static_cast<double>(CellsInRow(row));
        const double c = std::floor((lon + 180.0) * n / 360.0);
        return m_first[row] +
               static_cast<int64_t>(std::clamp(c, 0.0, n - 1.0));
    }

    Cell Bounds(int64_t cell, int row) const
    {
        const double n = static_cast<double>(CellsInRow(row));
        const double k = static_cast<double>(cell - m_first[row]);
        const double h = 180.0 / Rows();
        return {360.0 * k / n - 180.0, row * h - 90.0,
                360.0 * (k + 1) / n - 180.0, (row + 1) * h - 90.0};
    }

  private:
    std::vector<int64_t> m_first{};  // Rows() + 1 values
};

}  // namespace ragged

#endif
