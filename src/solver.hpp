#include <array>
#include <string>

#include "cell.hpp"
#include "mesh.hpp"

class Solver
{
  using Grid = std::array<std::array<Cell, 10>, 10>;
  private:
    Grid grid;

  public:
    Solver(const Mesh &mesh);
    ~Solver();

  public:
    void set_configuration();
    void run(float T, int write_step, const std::string& filename);
    void export_to_vtk(const std::string& filename);

  private:
    Grid generate_topological_cells(const Mesh& mesh);
};
