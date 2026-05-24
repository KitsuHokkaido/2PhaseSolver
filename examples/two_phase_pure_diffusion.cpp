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

  PhS::Mesh mesh = PhS::Mesh(PhS::vec2d(0, 0), PhS::vec2i(L, L), PhS::vec2d(delta_cart, delta_cart), 
                             PhS::vec2d(0.5, 0.5), d_p + delta_cart*0.3);
  mesh.export_to_vtk("mesh");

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
  PhS::InitialCondition ic = {.intern_phase = air, .extern_phase = water, .velocity = {0.0, 0.0}};

  PhS::BoundaryCondition bc = {.left = PhS::Side(PhS::Type::Dirichlet, 20),
                          .right = PhS::Side(PhS::Type::Dirichlet, 20),
                          .top = PhS::Side(PhS::Type::Dirichlet, 20),
                          .bottom = PhS::Side(PhS::Type::Dirichlet, 20)};

  PhS::Solver solver = PhS::Solver(mesh, bc, ic);
  solver.run(3600 * 24, 100, 60, "bulle_air");
}
