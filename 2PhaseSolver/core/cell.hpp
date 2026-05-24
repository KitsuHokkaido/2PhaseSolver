#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "grid.hpp"
#include "mesh.hpp"
#include "vec.hpp"

namespace PhS {
  
struct FluidProperty {
  double T, lambda, rho, cp;
};

struct InitialCondition {
  FluidProperty intern_phase, extern_phase;
  vec2d velocity;
};

struct Face {
  vec2d normal, barycenter;
  double surface;
  std::pair<vec2d, vec2d> nodes;

  Face() = default;
  ~Face() = default;
  Face(const Face&) = default;
  Face(Face&&) = default;
  Face& operator=(const Face&) = default;
  Face& operator=(Face&&) = default;

  Face(std::pair<vec2d, vec2d> nodes, vec2d normal) : normal(normal), nodes(nodes) {
    surface = vec2d(nodes.first - nodes.second).length();
    barycenter = vec2d(nodes.first + nodes.second) * 0.5;
  }
};

struct Phase {
  enum class PhaseType { AIR = 0, FLUID = 1 };
  PhaseType type;

  double V;
  double T, lambda, rho, cp, kappa;
  vec2d barycenter;

  std::vector<Face> faces;

  bool active;

  Phase(PhaseType phase_type, double temp, double lambda, double rho, double cp)
      : type(phase_type),
        T(temp),
        lambda(lambda),
        rho(rho),
        cp(cp),
        kappa(lambda / (rho * cp)),
        active(false) {}

  Phase() = default;
  Phase(const Phase&) = default;
  Phase(Phase&&) = default;
  Phase& operator=(const Phase&) = default;
  Phase& operator=(Phase&&) = default;
  ~Phase() = default;
};

class Cell {
 private:
  static constexpr uint8_t NB_FACE_CART = 4;

  vec2i centroid;
  vec2d dim;
  std::array<vec2d, 4> corners;

  vec2d velocity;

  Phase air_phase;
  Phase fluid_phase;

  std::optional<Face> interface;

  double NaN;

 public:
  Cell() = default;
  Cell(vec2i centroid, const Mesh& mesh, const InitialCondition& ic);
  Cell(const Cell&) = default;
  Cell(Cell&&) = default;
  Cell& operator=(const Cell&) = default;
  Cell& operator=(Cell&&) = default;
  ~Cell() = default;

 public:
  void compute_convection(const Grid2D<Cell>& former_grid, double delta_t);
  void compute_convection_correction(const Grid2D<Cell>& former_grid, double delta_t);
  void compute_diffusion(const Grid2D<Cell>& former_grid, double delta_t);
  void compute_diffusion_correction(const Grid2D<Cell>& former_grid, double delta_t);

  double get_temperature(Phase::PhaseType phase_type) const;
  const vec2d get_velocity() const;
  const vec2d get_barycenter(Phase::PhaseType phase_type) const;
  Phase::PhaseType get_activated_phase(vec2d pt) const;

  void set_temperature(double T_air, double T_fluid);

 private:
  double compute_diffusive_term(Phase& phase, const Grid2D<Cell>& former_grid);
  double compute_convective_term(Phase& phase, const Grid2D<Cell>& former_grid);
  double compute_corrective_diffusive_term(Phase& phase, const Grid2D<Cell>& former_grid);
  double compute_corrective_convective_term(Phase& phase, const Grid2D<Cell>& former_grid);
  double compute_interface_flux(const Grid2D<Cell>& former_grid);

  bool is_on_line(vec2d pt_intersection, vec2d extr1, vec2d extr2);
  Phase* get_phase_associated_face(vec2d extr1, vec2d extr2, const Mesh& mesh);

  void generate_faces_by_phase(const Mesh& mesh);
  void generate_faces_for_cartesian(const Mesh& mesh);
  void generate_faces_for_intersection_pt(const Mesh& mesh,
                                          std::pair<vec2d, vec2d> intersection_pt);

  vec2d compute_barycenter_polygon(std::vector<vec2d> pts, double surface);
  double compute_surface_polygon(std::vector<vec2d> pts);
  std::vector<vec2d> get_pts_from_phase(const Phase& phase) const;

  bool is_point_in_polygon(const Phase& phase, vec2d pt) const;

  double compute_interpolation_temperature(vec2d pt, const Grid2D<Cell>& former_grid);
  double triangle_interpolating(std::array<vec2d, 3> pts, std::array<double, 3> temperatures,
                                vec2d pt);
  bool is_point_in_triangle(vec2d pt, const std::array<vec2d, 3>& tri) const;
};

} // namespace PhS
