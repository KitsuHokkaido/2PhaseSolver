#include <iostream>

#include <2PhaseSolver/Core.hpp>
#include <stdexcept>

int main() {
  // m = 5, 8, 10, 16, 20
  double m = 30; 

  double d_p = 0.02 * 10;
  double L = 5*d_p;
  double delta_cart = d_p / m;
  double center_cirle = L / 2;

  std::cout << "Caractéristiques du domaine : \n" ;
  std::cout << "Taille particule D = " << d_p << "\n";
  std::cout << "Dimensions du domaine : (" << L << ", " << L << ")\n";
  std::cout << "Taille d'une cellule cartésienne : " << delta_cart << "\n";
  std::cout << "Position de la particule : (" << center_cirle << ", " << center_cirle << ")\n";

  //throw std::runtime_error("Hey");

  Mesh mesh = Mesh(vec2d(0, 0), vec2i(L, L), vec2d(delta_cart, delta_cart), vec2d(0.5, 0.5), d_p + delta_cart*0.3);
  mesh.export_to_vtk("mesh");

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

  BoundaryCondition bc = {.left = Side(Type::Dirichlet, 20),
                          .right = Side(Type::Dirichlet, 20),
                          .top = Side(Type::Dirichlet, 20),
                          .bottom = Side(Type::Dirichlet, 20)};

  Solver solver = Solver(mesh, bc, ic);
  solver.run(3600 * 24, 100, 60, "bulle_air");
}
