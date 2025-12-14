#include "solver.hpp"

int main()
{
  Mesh mesh = Mesh(vec2<float>(0, 0), vec2<int>(11, 11), vec2<float>(0.25, 0.25), vec2<float>(5.5, 5.5), 2.6);
  mesh.export_to_vtk("mesh");
  
  //Solver solver = Solver(mesh);

  //solver.run(100, 10, "bulle_air");
}
