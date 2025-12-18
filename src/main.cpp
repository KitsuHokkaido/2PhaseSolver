#include "solver.hpp"
#include "mesh.hpp"

int main()
{
  Mesh mesh = Mesh(vec2<float>(0, 0), vec2<int>(1, 1), vec2<float>(0.025, 0.025), vec2<float>(0.5, 0.5), 0.2125);
  //Mesh mesh = Mesh(vec2<float>(0, 0), vec2<int>(1, 1), vec2<float>(0.025, 0.025), vec2<float>(0.5, 0.5), 0);
  mesh.export_to_vtk("mesh");
  
  BoundaryCondition bc = {
    .left = Side(Type::Dirichlet, 30),
    .right = Side(Type::Dirichlet, 30), 
    .top = Side(Type::Dirichlet, 30),
    .bottom = Side(Type::Dirichlet, 30)
  };

  InitialCondition ic = {
    .T_fluid = 20,
    .T_air = 60, 
    .lambda_air = 0.026,
    .rho_cp_air = 1.2e-3,
    .lambda_fluid = 0.6, 
    .rho_cp_fluid = 4.2e6,
    .velocity = vec2<float>(0.01, 0.0)
  };

  Solver solver = Solver(mesh, bc, ic);

  solver.run(0.01, 0.001, 1, "bulle_air");
}
