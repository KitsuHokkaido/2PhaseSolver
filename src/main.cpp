#include "solver.hpp"
#include "mesh.hpp"

int main()
{
  //Mesh mesh = Mesh(vec2<float>(0, 0), vec2<int>(11, 11), vec2<float>(0.25, 0.25), vec2<float>(5.5, 5.5), 2.6);
  Mesh mesh = Mesh(vec2<float>(0, 0), vec2<int>(11, 11), vec2<float>(0.25, 0.25), vec2<float>(5.5, 5.5), 0);
  //mesh.export_to_vtk("mesh");
  
  BoundaryCondition bc = {
    .left = Side(Type::Dirichlet, 10),
    .right = Side(Type::Dirichlet, 0), 
    .top = Side(Type::Dirichlet, 0),
    .bottom = Side(Type::Dirichlet, 0)
  };

  InitialCondition ic = {
    .T_fluid = 1,
    .T_air = 10, 
    .kappa_air = 0, 
    .kappa_fluid = 2.210e-2/2.526e5,
    .velocity = vec2<float>(1.0, 0.0)
  };

  Solver solver = Solver(mesh, bc, ic);

  solver.run(1, 0.01, 1, "bulle_air");
}
