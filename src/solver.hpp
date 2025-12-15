#pragma once

#include <array>
#include <string>
#include <filesystem>

namespace fs = std::filesystem;

#include "cell.hpp"
#include "mesh.hpp"

struct Side 
{
  enum class Type {Dirichlet, Neuman};
  Type type;
  float value;

  Side(Type type, float value):
    type(type), value(value)
  {}
};

using Type = Side::Type;

struct BoundaryCondition
{
  Side left, right, top, bottom;
};

class Solver
{
  using Grid = std::array<std::array<Cell, 44>, 44>;
  private:
    Grid grid;
    const Mesh& mesh;
    const BoundaryCondition& bc;
    fs::path output, output_step;
    
  public:
    Solver(const Mesh &mesh, const BoundaryCondition& bc, const InitialCondition& ic);
    ~Solver() = default;

  public:
    void set_configuration();
    void run(float T, float delta_t, int write_step, const std::string& filename);

  private:
    Grid generate_topological_cells(const Mesh& mesh, const InitialCondition& ic);
    void set_boundary_conditions(const BoundaryCondition& bc);
   
    void create_env_export();
    void export_timestep_data(int step);
    void export_pvd_series(const std::string& series_name, int nb_step, int write_step, float dt);
};
