#include "solver.hpp"

#include <filesystem>
#include <iostream>
#include <string>

#include "io.hpp"

namespace PhS {
  
Solver::Solver(const Mesh& mesh, const BoundaryCondition& bc, const InitialCondition& ic, const std::string& output_dir)
    : grid(std::move(generate_topological_cells(mesh, ic))),
      mesh(mesh),
      bc(bc),
      output(fs::path(output_dir)),
      output_step(fs::path(output_dir) / "steps") {
  set_boundary_conditions(bc);
}

Grid2D<Cell> Solver::generate_topological_cells(const Mesh& mesh, const InitialCondition& ic) {
  Grid2D<Cell> grid(mesh.get_nb_cells().x, mesh.get_nb_cells().y);
  for (int x = 0; x < mesh.get_nb_cells().x; ++x) {
    for (int y = 0; y < mesh.get_nb_cells().y; ++y) {
      grid(x, y) = std::move(Cell(vec2i(x, y), mesh, ic));
    }
  }

  return grid;
}

void Solver::set_boundary_conditions(const BoundaryCondition& bc) {
  // LEFT
  for (int i = 0; i < mesh.get_nb_cells().y; ++i) {
    grid(0, i).set_temperature(0, bc.left.value);
  }

  // RIGHT
  for (int i = 0; i < mesh.get_nb_cells().y; ++i) {
    grid(mesh.get_nb_cells().x - 1, i).set_temperature(0, bc.right.value);
  }

  // TOP
  for (int i = 0; i < mesh.get_nb_cells().x; ++i) {
    grid(i, 0).set_temperature(0, bc.top.value);
  }

  // BOTTOM
  for (int i = 0; i < mesh.get_nb_cells().x; ++i) {
    grid(i, mesh.get_nb_cells().y - 1).set_temperature(0, bc.bottom.value);
  }
}

void Solver::run(double T, double delta_t, int write_step, const std::string& filename) {
  std::cout << "Starting computing...\n";

  std::cout << "Creation of the work environnement...\n";
  io::create_env_export(output, output_step);
  std::cout << "Done !\n";

  int N_step = T / delta_t;

  using Step = void (Cell::*)(const Grid2D<Cell>&, double);
  std::array<Step, 4> compute_steps = {
      &Cell::compute_convection, &Cell::compute_convection_correction, &Cell::compute_diffusion,
      &Cell::compute_diffusion_correction};

  Grid2D<Cell> current_grid(grid);
  io::export_timestep_data(0, grid, mesh);

  for (unsigned int step = 0; step < N_step; ++step) {
    std::cout << "Step " << step << " :\n";
    std::cout << "¯¯¯¯¯¯¯¯¯\n";

    set_boundary_conditions(bc);

    for (auto compute_step : compute_steps) {
      for (size_t y = 1; y < grid.size_y() - 1; ++y) {
        for (size_t x = 1; x < grid.size_x() - 1; ++x)
          (current_grid(x, y).*compute_step)(grid, delta_t);
      }
      grid.swap(current_grid);
    }

    if (step % write_step == 0) {
      std::cout << "Writing datas... \n";
      io::export_timestep_data(step + write_step, grid, mesh);
    }
  }

  std::cout << "Computing done !\n";

  std::cout << "Writing final data !\n";
  io::export_pvd_series(output, filename, N_step, write_step, delta_t);
  std::cout << "Done !\n";
}

} // namespace PhS
