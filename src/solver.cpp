#include "solver.hpp"
#include <string>

Solver::Solver(const Mesh& mesh):
  grid(generate_topological_cells(mesh))
{}

Solver::Grid Solver::generate_topological_cells(const Mesh& mesh)
{
  Solver::Grid grid;
  for(int x = 0; x < mesh.get_domain_size().x; ++x)
  {
    for(int y = 0; y < mesh.get_domain_size().y; ++y)
    {
      grid[x][y] = Cell(vec2<int>(x, y), mesh.get_cell_size(), mesh.get_intersection_point(x, y));
    }
  }
  return grid;
}

void Solver::run(float T, int write_step, const std::string& filename)
{
  float t = 0;
  int step = 0;

  Grid current_grid(grid);

  while(t < T)
  {
    float delta_t = 1/grid.size();

    for(unsigned int i = 0; i < grid.size(); ++i)
    {
      for(unsigned int j = 0; j < grid.size(); ++j)
      {
         current_grid[i][j].compute(grid, delta_t); 
      }
    }

    grid = std::move(current_grid);

    if (step % write_step == 0)
    {
      std::string save_file = filename + "_t_" + std::to_string(step) + ".vtk";
      export_to_vtk(save_file);
    }
  }
}

void Solver::export_to_vtk(const std::string& filename)
{

}
