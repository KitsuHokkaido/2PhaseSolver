#pragma once 

#include <string>
#include <filesystem>

#include "mesh.hpp"
#include "cell.hpp" 
#include "grid.hpp"

namespace fs = std::filesystem;

namespace PhS {
namespace io {

  void create_env_export(const fs::path& output, const fs::path& output_step);
  void export_timestep_data(int step, const Grid2D<Cell>& grid, const Mesh& mesh);
  void export_pvd_series(const fs::path& output, const std::string& series_name, int nb_step, int write_step, double dt);

} // namespace io
} // namespace PhS
