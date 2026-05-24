#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace PhS {
  
template <typename T>
class Grid2D {
 private:
  std::vector<T> data;
  size_t nx, ny;

 public:
  Grid2D() : nx(0), ny(0) {}
  Grid2D(size_t nx, size_t ny) : data(nx * ny), nx(nx), ny(ny) {}

  Grid2D(const Grid2D&) = default;
  Grid2D(Grid2D&&) noexcept = default;
  Grid2D& operator=(const Grid2D&) = default;
  Grid2D& operator=(Grid2D&&) noexcept = default;
  ~Grid2D() = default;

  inline T& operator()(size_t x, size_t y) {
#ifndef NDEBUG
    if (x >= nx || y >= ny) throw std::out_of_range("Grid2D : index out of range");
#endif
    return data[y * ny + x];
  }

  inline const T& operator()(size_t x, size_t y) const {
#ifndef NDEBUG
    if (x >= nx || y >= ny) throw std::out_of_range("Grid2D : index out of range");
#endif
    return data[y * ny + x];
  }

  size_t size_x() const noexcept { return nx; }
  size_t size_y() const noexcept { return ny; }
  size_t size() const noexcept { return data.size(); }

  void swap(Grid2D& other) noexcept {
    data.swap(other.data);
    std::swap(nx, other.nx);
    std::swap(ny, other.ny);
  }

  auto begin() noexcept { return data.begin(); }
  auto end() noexcept { return data.end(); }
  auto begin() const noexcept { return data.begin(); }
  auto end() const noexcept { return data.end(); }
  auto cbegin() const noexcept { return data.cbegin(); }
  auto cend() const noexcept { return data.cend(); }
};

} // namespace PhS
