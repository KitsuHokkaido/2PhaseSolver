#pragma once

#include <filesystem>
#include <string>

namespace fs = std::filesystem;

#include "cell.hpp"
#include "grid.hpp"
#include "mesh.hpp"

struct Side {
  enum class Type { Dirichlet, Neuman };
  Type type;
  double value;

  Side(Type type, double value) : type(type), value(value) {}
};

using Type = Side::Type;

struct BoundaryCondition {
  Side left, right, top, bottom;
};

class Solver {
 private:
  Grid2D<Cell> grid;
  const Mesh& mesh;
  const BoundaryCondition& bc;
  fs::path output, output_step;

 public:
  Solver(const Mesh& mesh, const BoundaryCondition& bc, const InitialCondition& ic, const std::string& output_dir = "output");
  ~Solver() = default;

 public:
  void set_configuration();
  void run(double T, double delta_t, int write_step, const std::string& filename);

 private:
  Grid2D<Cell> generate_topological_cells(const Mesh& mesh, const InitialCondition& ic);
  void set_boundary_conditions(const BoundaryCondition& bc);

  void create_env_export();
  void export_timestep_data(int step);
  void export_pvd_series(const std::string& series_name, int nb_step, int write_step, double dt);
};
