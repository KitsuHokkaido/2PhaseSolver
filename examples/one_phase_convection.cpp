#include <2PhaseSolver/Core.hpp>

int main() {
  Mesh mesh = Mesh(vec2d(0, 0), vec2i(1, 1), vec2d(0.025, 0.025), vec2d(0.5, 0.5), 0);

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
  InitialCondition ic = {.intern_phase = air, .extern_phase = water, .velocity = {0.01, 0.0}};

  BoundaryCondition bc = {.left = Side(Type::Dirichlet, 40),
                          .right = Side(Type::Dirichlet, 20),
                          .top = Side(Type::Dirichlet, 20),
                          .bottom = Side(Type::Dirichlet, 20)};

  Solver solver = Solver(mesh, bc, ic);
  solver.run(100, 0.01, 100, "forced_convection");
}
