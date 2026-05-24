#include "io.hpp"

#include <iostream>
#include <fstream>

namespace PhS {
namespace io {

void create_env_export(const fs::path& output, const fs::path& output_step) {
  try {
    if (!fs::exists(output)) fs::create_directories(output);

    if (fs::exists(output_step)) fs::remove_all(output_step);

    fs::create_directories(output_step);
  } catch (const fs::filesystem_error& e) {
    std::cerr << "Error creation folder: " << e.what() << "\n";
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << '\n';
  }
}

void export_timestep_data(int step, const Grid2D<Cell>& grid, const Mesh& mesh) {
  std::ostringstream filename;
  filename << "output/steps/step_" << std::setfill('0') << std::setw(6) << step << ".vts";

  std::ofstream file(filename.str());

  // Format VTS (Structured Grid XML)
  file << "<?xml version=\"1.0\"?>\n";
  file << "<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
  file << "  <StructuredGrid WholeExtent=\"0 " << mesh.get_nb_cells().x << " 0 "
       << mesh.get_nb_cells().y << " 0 0\">\n";

  file << "    <Piece Extent=\"0 " << mesh.get_nb_cells().x << " 0 " << mesh.get_nb_cells().y
       << " 0 0\">\n";

  // ===== GÉOMÉTRIE (points) =====
  file << "      <Points>\n";
  file << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";

  for (int j = 0; j <= mesh.get_nb_cells().y; ++j) {
    for (int i = 0; i <= mesh.get_nb_cells().x; ++i) {
      double x = i * mesh.get_cell_size().x;
      double y = j * mesh.get_cell_size().y;
      file << x << " " << y << " 0.0 \n";
    }
  }
  file << "\n        </DataArray>\n";
  file << "      </Points>\n";

  // ===== DONNÉES PAR CELLULE =====
  file << "      <CellData>\n";

  // Température phase fluide
  file << "        <DataArray type=\"Float64\" Name=\"temperature_fluid\" format=\"ascii\">\n";
  for (int j = 0; j < grid.size_y(); ++j) {
    for (int i = 0; i < grid.size_x(); ++i) {
      file << grid(i, j).get_temperature(Phase::PhaseType::FLUID) << " ";
    }
    file << "\n";
  }
  file << "\n        </DataArray>\n";

  // Température phase air
  file << "        <DataArray type=\"Float64\" Name=\"temperature_air\" format=\"ascii\">\n";
  for (int j = 0; j < grid.size_y(); ++j) {
    for (int i = 0; i < grid.size_x(); ++i) {
      file << grid(i, j).get_temperature(Phase::PhaseType::AIR) << " ";
    }
    file << "\n";
  }
  file << "\n        </DataArray>\n";

  // Vitesse
  file << "        <DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" "
          "format=\"ascii\">\n";
  for (int j = 0; j < mesh.get_nb_cells().y; ++j) {
    for (int i = 0; i < mesh.get_nb_cells().x; ++i) {
      vec2d vel = grid(i, j).get_velocity();
      file << vel.x << " " << vel.y << " 0.0  \n";
    }
  }
  file << "\n        </DataArray>\n";

  file << "      </CellData>\n";
  file << "    </Piece>\n";
  file << "  </StructuredGrid>\n";
  file << "</VTKFile>\n";

  file.close();
}

void export_pvd_series(const fs::path& output, const std::string& series_name, int nb_step, int write_step,
                               double dt) {
  std::ofstream pvd(output / (series_name + ".pvd"));

  pvd << "<?xml version=\"1.0\"?>\n";
  pvd << "<VTKFile type=\"Collection\" version=\"0.1\">\n";
  pvd << "  <Collection>\n";

  for (int step = 0; step < nb_step; step += write_step) {
    double time = step * dt;
    pvd << "    <DataSet timestep=\"" << time << "\" group=\"\" part=\"0\" " << "file=\"steps/step_"
        << std::setfill('0') << std::setw(6) << step << ".vts\"/>\n";
  }

  pvd << "  </Collection>\n";
  pvd << "</VTKFile>\n";

  pvd.close();
}

} // namespace io
} // namespace PhS
