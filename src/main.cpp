#include <algorithm>
#include <iostream>

#include "mesh.hpp"
#include "solver.hpp"

int main() {
  Mesh mesh = Mesh(vec2d(0, 0), vec2i(1, 1), vec2d(0.025, 0.025), vec2d(0.5, 0.5), 0.2625);
  // Mesh mesh = Mesh(vec2d(0, 0), vec2i(1, 1), vec2d(0.025, 0.025), vec2d(0.5, 0.5), 0);
  mesh.export_to_vtk("mesh");

  BoundaryCondition bc = {.left = Side(Type::Dirichlet, 20),
                          .right = Side(Type::Dirichlet, 20),
                          .top = Side(Type::Dirichlet, 20),
                          .bottom = Side(Type::Dirichlet, 20)};

  FluidProperty water = {
      .T = 20,
      .lambda = 6.898e-1,
      .rho = 998.3,
      .cp = 6.019e3,
  };

  FluidProperty air = {
      .T = 30,
      .lambda = 2.210e-2,
      .rho = 210.5,
      .cp = 1200,
  };

  InitialCondition ic = {.intern_phase = air, .extern_phase = water, .velocity = {0.0, 0.0}};

  double kappa_air = air.lambda / (air.rho * air.cp);
  double kappa_water = water.lambda / (water.rho * water.cp);

  double min_cell_size = 0.1 * 0.025;
  double cfl_diffusif =
      (1.f / 4) * min_cell_size * min_cell_size / std::max(kappa_air, kappa_water);  // 2D, d = 2

  std::cout << "CFL = " << cfl_diffusif << "\n";

  Solver solver = Solver(mesh, bc, ic);

  solver.run(3600 * 12, 10, 60, "bulle_air");

  std::cout << "CFL = " << cfl_diffusif << "\n";
}
