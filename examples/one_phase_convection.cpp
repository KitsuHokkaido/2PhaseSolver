#include <2PhaseSolver/Core.hpp>

int main() {
  PhS::Mesh mesh = PhS::Mesh(PhS::vec2d(0, 0), PhS::vec2i(1, 1), PhS::vec2d(0.025, 0.025), PhS::vec2d(0.5, 0.5), 0);

  PhS::FluidProperty water = {
      .T = 20,
      .lambda = 6.898e-1,
      .rho = 998.3,
      .cp = 6.019e3,
  };
  PhS::FluidProperty air = {
      .T = 30,
      .lambda = 2.210e-2,
      .rho = 210.5,
      .cp = 1200,
  };
  PhS::InitialCondition ic = {.intern_phase = air, .extern_phase = water, .velocity = {0.01, 0.0}};

  PhS::BoundaryCondition bc = {.left = PhS::Side(PhS::Type::Dirichlet, 40),
                          .right = PhS::Side(PhS::Type::Dirichlet, 20),
                          .top = PhS::Side(PhS::Type::Dirichlet, 20),
                          .bottom = PhS::Side(PhS::Type::Dirichlet, 20)};

  PhS::Solver solver = PhS::Solver(mesh, bc, ic);
  solver.run(100, 0.01, 100, "forced_convection");
}
