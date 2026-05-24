#include "cell.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace PhS {
  
Cell::Cell(vec2i centroid, const Mesh& mesh, const InitialCondition& ic)
    : centroid(centroid),
      dim(mesh.get_cell_size()),
      velocity(ic.velocity),
      air_phase(Phase::PhaseType::AIR, ic.intern_phase.T, ic.intern_phase.lambda,
                ic.intern_phase.rho, ic.intern_phase.cp),
      fluid_phase(Phase::PhaseType::FLUID, ic.extern_phase.T, ic.extern_phase.lambda,
                  ic.extern_phase.rho, ic.extern_phase.cp),
      NaN(std::numeric_limits<double>::quiet_NaN()) {
  vec2d origin = mesh.get_origin();
  corners = {vec2d((centroid.x - 0.5) * dim.x, (centroid.y + 0.5) * dim.y) + origin,
             vec2d((centroid.x + 0.5) * dim.x, (centroid.y + 0.5) * dim.y) + origin,
             vec2d((centroid.x + 0.5) * dim.x, (centroid.y - 0.5) * dim.y) + origin,
             vec2d((centroid.x - 0.5) * dim.x, (centroid.y - 0.5) * dim.y) + origin};

  generate_faces_by_phase(mesh);
}

void Cell::generate_faces_by_phase(const Mesh& mesh) {
  const auto& intersection_pt = mesh.get_intersection_points(centroid.x, centroid.y);

  if (!intersection_pt) {
    generate_faces_for_cartesian(mesh);
  } else {
    generate_faces_for_intersection_pt(mesh, intersection_pt.value());
  }
}

void Cell::generate_faces_for_cartesian(const Mesh& mesh) {
  std::array<vec2i, 4> normals = {vec2i(0, 1), vec2i(1, 0), vec2i(0, -1), vec2i(-1, 0)};

  Phase* current_phase = nullptr;
  vec2d center_cell = (corners[0] + corners[2]) * 0.5;
  vec2d distMC = center_cell - mesh.get_circle_center();

  if (distMC.length() <= mesh.get_circle_radius())
    current_phase = &air_phase;
  else
    current_phase = &fluid_phase;

  for (int i = 0; i < NB_FACE_CART; ++i) {
    int i_cycle = (i + 1) % NB_FACE_CART;
    current_phase->faces.emplace_back(Face({corners[i], corners[i_cycle]}, vec2d(normals[i])));
  }

  current_phase->active = true;
  current_phase->barycenter = center_cell;
  current_phase->V = current_phase->faces[0].surface * current_phase->faces[1].surface;
}

void Cell::generate_faces_for_intersection_pt(const Mesh& mesh,
                                              std::pair<vec2d, vec2d> intersection_pt) {
  std::array<vec2i, 4> normals = {vec2i(0, 1), vec2i(1, 0), vec2i(0, -1), vec2i(-1, 0)};

  air_phase.active = true;
  fluid_phase.active = true;

  vec2d normal_interface =
      vec2d(intersection_pt.first - intersection_pt.second).normal().normalized();
  vec2d barycenter_interface = (intersection_pt.first + intersection_pt.second) * 0.5;
  vec2d pt_probe = barycenter_interface + normal_interface * dim.x;

  vec2d AC = mesh.get_circle_center() - pt_probe;

  if (AC.length() < mesh.get_circle_radius()) normal_interface = normal_interface * (-1);

  interface = Face(intersection_pt, normal_interface);

  for (int i = 0; i < NB_FACE_CART; ++i) {
    int i_cycle = (i + 1) % NB_FACE_CART;

    std::array<vec2d, 2> pts = {intersection_pt.first, intersection_pt.second};

    bool on_line = false;
    vec2d point;
    for (const auto& pt : pts) {
      if (is_on_line(pt, corners[i], corners[i_cycle])) {
        on_line = true;
        point = pt;
        break;
      }
    }

    if (on_line) {
      Phase* phase1 = get_phase_associated_face(corners[i], point, mesh);
      phase1->faces.emplace_back(Face({corners[i], point}, vec2d(normals[i])));

      Phase* phase2 = get_phase_associated_face(point, corners[i_cycle], mesh);
      phase2->faces.emplace_back(Face({point, corners[i_cycle]}, vec2d(normals[i])));
    } else {
      Phase* current_phase = get_phase_associated_face(corners[i], corners[i_cycle], mesh);
      current_phase->faces.emplace_back(Face({corners[i], corners[i_cycle]}, vec2d(normals[i])));
    }
  }

  std::vector<vec2d> air_nodes = get_pts_from_phase(air_phase);
  std::vector<vec2d> fluid_nodes = get_pts_from_phase(fluid_phase);

  air_phase.V = compute_surface_polygon(air_nodes);
  air_phase.barycenter = compute_barycenter_polygon(air_nodes, air_phase.V);

  fluid_phase.V = compute_surface_polygon(fluid_nodes);
  fluid_phase.barycenter = compute_barycenter_polygon(fluid_nodes, fluid_phase.V);
}

std::vector<vec2d> Cell::get_pts_from_phase(const Phase& phase) const {
  std::vector<vec2d> points;

  for (const Face& face : phase.faces) {
    points.emplace_back(face.nodes.first);
    points.emplace_back(face.nodes.second);
  }

  points.erase(std::unique(points.begin(), points.end()), points.end());

  std::reverse(points.begin(), points.end());

  if (!(points.front() == points.back())) points.emplace_back(points.front());

  return points;
}

vec2d Cell::compute_barycenter_polygon(std::vector<vec2d> pts, double surface) {
  vec2d pt = {0, 0};
  for (size_t i = 0; i < pts.size() - 1; ++i) {
    pt += (pts[i] + pts[i + 1]) * (pts[i].x * pts[i + 1].y - pts[i + 1].x * pts[i].y);
  }

  pt = (1 / (6.f * surface)) * pt;

  return pt;
}

double Cell::compute_surface_polygon(std::vector<vec2d> pts) {
  double surface = 0;

  for (size_t i = 0; i < pts.size() - 1; ++i) {
    surface += pts[i].x * pts[i + 1].y - pts[i + 1].x * pts[i].y;
  }

  return surface / 2;
}

bool Cell::is_on_line(vec2d pt_intersection, vec2d extr1, vec2d extr2) {
  vec2d AB = extr1 - extr2;
  vec2d AM = pt_intersection - extr1;

  if ((AB ^ AM) != 0) {
    return false;
  }
  return true;
}

Phase* Cell::get_phase_associated_face(vec2d extr1, vec2d extr2, const Mesh& mesh) {
  Phase* selected_phase = &fluid_phase;

  vec2d barycenter = (extr1 + extr2) * 0.5;
  vec2d AC = barycenter - mesh.get_circle_center();

  if (AC.length() < mesh.get_circle_radius()) {
    selected_phase = &air_phase;
  }

  return selected_phase;
}

void Cell::compute_convection(const Grid2D<Cell>& former_grid, double delta_t) {
  if ((air_phase.active && fluid_phase.active) && (air_phase.V == 0 || fluid_phase.V == 0)) {
    std::cerr << "Cell : " << centroid.x << ", " << centroid.y << "\n";
    std::cerr << "Air V = " << air_phase.V << "\n";
    std::cerr << "Fluid V = " << fluid_phase.V << "\n";
    throw std::runtime_error("strange...");
  }

  if (air_phase.active) {
    air_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::AIR) -
                  (delta_t / air_phase.V) * compute_convective_term(air_phase, former_grid);
  }

  if (fluid_phase.active) {
    fluid_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::FLUID) -
                    (delta_t / fluid_phase.V) * compute_convective_term(fluid_phase, former_grid);
  }
}

void Cell::compute_convection_correction(const Grid2D<Cell>& former_grid, double delta_t) {
  if (air_phase.active) {
    air_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::AIR);

    if (air_phase.V < 0.025 * (dim.x * dim.y)) {
      std::cout << "Cell : (" << centroid.x << ", " << centroid.y
                << ") corrected in convection ! \n";
      air_phase.T +=
          (delta_t / air_phase.V) * compute_corrective_convective_term(air_phase, former_grid);
    }
  }

  if (fluid_phase.active) {
    fluid_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::FLUID);

    if (fluid_phase.V < 0.025 * (dim.x * dim.y)) {
      std::cout << "Cell : (" << centroid.x << ", " << centroid.y
                << ") corrected in convection ! \n";
      fluid_phase.T +=
          (delta_t / fluid_phase.V) * compute_corrective_convective_term(fluid_phase, former_grid);
    }
  }
}

void Cell::compute_diffusion(const Grid2D<Cell>& former_grid, double delta_t) {
  if (air_phase.active) {
    air_phase.T =
        former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::AIR) +
        (delta_t / air_phase.V) * air_phase.kappa * compute_diffusive_term(air_phase, former_grid);
  }

  if (fluid_phase.active) {
    fluid_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::FLUID) +
                    (delta_t / fluid_phase.V) * fluid_phase.kappa *
                        compute_diffusive_term(fluid_phase, former_grid);
  }

  if (air_phase.active && fluid_phase.active) {
    double E_air_before = air_phase.rho * air_phase.cp * air_phase.T * air_phase.V;
    double E_fluid_before = fluid_phase.rho * fluid_phase.cp * fluid_phase.T * fluid_phase.V;
    double E_total_before = E_air_before + E_fluid_before;

    double interface_flux = compute_interface_flux(former_grid);

    air_phase.T -= (delta_t / (air_phase.rho * air_phase.cp * air_phase.V)) * interface_flux;
    fluid_phase.T +=
        (delta_t / (fluid_phase.rho * fluid_phase.cp * fluid_phase.V)) * interface_flux;

    double E_air_after = air_phase.rho * air_phase.cp * air_phase.T * air_phase.V;
    double E_fluid_after = fluid_phase.rho * fluid_phase.cp * fluid_phase.T * fluid_phase.V;
    double E_total_after = E_air_after + E_fluid_after;

    double delta_E = E_total_after - E_total_before;

    if (std::abs(delta_E) > 1e-6) {
      std::cout << "⚠️  Non-conservation d'énergie : ΔE = " << delta_E << " J\n";
      std::cout << "    Cellule (" << centroid.x << ", " << centroid.y << ")\n";
      std::cout << "    Flux interface = " << interface_flux << " W\n";
      std::cout << "    V_air = " << air_phase.V << ", V_fluid = " << fluid_phase.V << "\n";
    }
  }
}

void Cell::compute_diffusion_correction(const Grid2D<Cell>& former_grid, double delta_t) {
  if (air_phase.active) {
    air_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::AIR);

    if (air_phase.V < 0.025 * (dim.x * dim.y)) {
      std::cout << "Cell : (" << centroid.x << ", " << centroid.y
                << ") corrected in diffusion ! \n";
      air_phase.T +=
          (delta_t / air_phase.V) * compute_corrective_diffusive_term(air_phase, former_grid);
    }
  }

  if (fluid_phase.active) {
    fluid_phase.T = former_grid(centroid.x, centroid.y).get_temperature(Phase::PhaseType::FLUID);
    if (fluid_phase.V < 0.025 * (dim.x * dim.y)) {
      std::cout << "Cell : (" << centroid.x << ", " << centroid.y << ") corrected in diffusion! \n";
      fluid_phase.T +=
          (delta_t / fluid_phase.V) * compute_corrective_diffusive_term(fluid_phase, former_grid);
    }
  }
}

double Cell::compute_corrective_diffusive_term(Phase& phase, const Grid2D<Cell>& former_grid) {
  // std::cout << "(x, y) : " << centroid.y << ", " << centroid.x << "\n";
  // throw std::runtime_error("Not yet implemented");
  return 0;
}

double Cell::compute_corrective_convective_term(Phase& phase, const Grid2D<Cell>& former_grid) {
  // std::cout << "(x, y) : " << centroid.x << ", " << centroid.y << "\n";
  // throw std::runtime_error("Not yet implemented");
  return 0;
}

double Cell::compute_interface_flux(const Grid2D<Cell>& former_grid) {
  if (!interface)
    throw std::runtime_error("This situation should necessarily lead to an interface !\n");

  vec2d pt_probe_internal = interface->barycenter - interface->normal * dim.x;
  vec2d pt_probe_external = interface->barycenter + interface->normal * dim.x;

  double lambda1 = air_phase.lambda;
  double lambda2 = fluid_phase.lambda;

  //std::cout << "At interface [x, y] : " << centroid.x << ", " << centroid.y << "\n";

  double T1 = compute_interpolation_temperature(pt_probe_internal, former_grid);
  double T2 = compute_interpolation_temperature(pt_probe_external, former_grid);

  //std::cout << "T1 = " << T1 << "\n";
  //std::cout << "T2 = " << T2 << "\n";

  double d1 = dim.x;
  double d2 = dim.x;

  double T_facette = (lambda1 * T1 / d1 + lambda2 * T2 / d2) / (lambda1 / d1 + lambda2 / d2);

  double interface_flux = lambda1 * (T1 - T_facette) / d1;

  double flux_surfacique_check = -lambda2 * (T2 - T_facette) / d2;

  if (std::abs(interface_flux - flux_surfacique_check) > 1e-5) {
    std::cerr << "Flux continuity error: " << interface_flux << " vs " << flux_surfacique_check
              << "\n";
  }

  double power = interface_flux * interface->surface;

  //std::cout << "  T_interface = " << T_facette << ", Flux surfacique = " << interface_flux
  //          << " W/m²" << ", Puissance = " << power << " W\n";

  return power;
}

double Cell::compute_diffusive_term(Phase& phase, const Grid2D<Cell>& former_grid) {
  double diff_term = 0;

  for (const Face& face : phase.faces) {
    vec2i pos_neighbourg = vec2i(centroid.x + face.normal.x, centroid.y + face.normal.y);

    const Cell& cell_neighbourg = former_grid(pos_neighbourg.x, pos_neighbourg.y);

    double d = vec2d(cell_neighbourg.get_barycenter(phase.type) - phase.barycenter).length();

    double gradT = (cell_neighbourg.get_temperature(phase.type) - phase.T) / d;

    diff_term += gradT * face.surface;
  }

  return diff_term;
}

double Cell::compute_convective_term(Phase& phase, const Grid2D<Cell>& former_grid) {
  double conv_term = 0;

  for (const Face& face : phase.faces) {
    vec2i pos_neighbourg = vec2i(centroid.x + face.normal.x, centroid.y + face.normal.y);

    const Cell& cell_neighbourg = former_grid(pos_neighbourg.x, pos_neighbourg.y);

    double face_flux = velocity * face.normal * face.surface;

    double Tf_upwind = (face_flux > 0) ? phase.T : cell_neighbourg.get_temperature(phase.type);
    conv_term += Tf_upwind * face_flux;
  }

  return conv_term;
}

double Cell::get_temperature(Phase::PhaseType phase_type) const {
  switch (phase_type) {
    case Phase::PhaseType::AIR:
      return (air_phase.active) ? air_phase.T : NaN;
    case Phase::PhaseType::FLUID:
      return (fluid_phase.active) ? fluid_phase.T : NaN;
    default:
      throw std::runtime_error("Phase type does not exist");
  }
}

const vec2d Cell::get_barycenter(Phase::PhaseType phase_type) const {
  switch (phase_type) {
    case Phase::PhaseType::AIR:
      return air_phase.barycenter;
    case Phase::PhaseType::FLUID:
      return fluid_phase.barycenter;
    default:
      throw std::runtime_error("Phase type does not exist");
  }
}

const vec2d Cell::get_velocity() const {
  return velocity;
}

void Cell::set_temperature(double T_air, double T_fluid) {
  air_phase.T = T_air;
  fluid_phase.T = T_fluid;
}

Phase::PhaseType Cell::get_activated_phase(vec2d pt) const {
  if (air_phase.active && is_point_in_polygon(air_phase, pt)) {
    return Phase::PhaseType::AIR;
  } else if (fluid_phase.active && is_point_in_polygon(fluid_phase, pt)) {
    return Phase::PhaseType::FLUID;
  } else
    throw std::runtime_error("Pb ici hihi");
}

template <typename T>
int sgn(T val) {
  return (T(0) < val) - (val < T(0));
}

bool Cell::is_point_in_polygon(const Phase& phase, vec2d pt) const {
  std::vector<vec2d> pts = get_pts_from_phase(phase);

  vec2d AB = pts[0] - pts[1];
  vec2d AP = pts[0] - pt;

  double sign = sgn(AB ^ AP);

  for (int i = 0; i < pts.size() - 1; ++i) {
    vec2d AB = pts[i] - pts[i + 1];
    vec2d AP = pts[i] - pt;

    if (sgn(AB ^ AP) != sign) return false;
  }
  return true;
}

double Cell::compute_interpolation_temperature(vec2d pt, const Grid2D<Cell>& former_grid) {
  vec2i pos_cell(static_cast<int>(std::floor(pt.x / dim.x)),
                 static_cast<int>(std::floor(pt.y / dim.y)));

  const Cell& current_cell = former_grid(pos_cell.x, pos_cell.y);
  Phase::PhaseType phase_type = current_cell.get_activated_phase(pt);

  const std::array<vec2i, 12> neighbourg_offset = {{
      {-1, 1},
      {0, 1},
      {1, 1},
      {1, 0},
      {1, -1},
      {0, -1},
      {-1, -1},
      {-1, 0},
      {0, 1},
      {1, 0},
      {0, -1},
      {-1, 0},
  }};

  for (size_t i = 0; i < neighbourg_offset.size(); ++i) {
    int i_cycle = (i + 1) % neighbourg_offset.size();
    vec2i pos1 = pos_cell + neighbourg_offset[i];
    vec2i pos2 = pos_cell + neighbourg_offset[i_cycle];

    const Cell& cell1 = former_grid(pos1.x, pos1.y);
    const Cell& cell2 = former_grid(pos2.x, pos2.y);

    std::array<vec2d, 3> triangle = {
        current_cell.get_barycenter(phase_type),
        cell1.get_barycenter(phase_type),
        cell2.get_barycenter(phase_type),
    };

    if (is_point_in_triangle(pt, triangle)) {
      std::array<double, 3> temperatures = {current_cell.get_temperature(phase_type),
                                            cell1.get_temperature(phase_type),
                                            cell2.get_temperature(phase_type)};

      return triangle_interpolating(triangle, temperatures, pt);
    }
  }

  throw std::runtime_error("This situation should not happend");
}

double Cell::triangle_interpolating(std::array<vec2d, 3> pts, std::array<double, 3> temperatures,
                                    vec2d pt) {
  double denom = ((pts[1].y - pts[2].y) * (pts[0].x - pts[2].x) +
                  (pts[2].x - pts[1].x) * (pts[0].y - pts[2].y));

  double w1 =
      ((pts[1].y - pts[2].y) * (pt.x - pts[2].x) + (pts[2].x - pts[1].x) * (pt.y - pts[2].y)) /
      denom;

  double w2 =
      ((pts[2].y - pts[0].y) * (pt.x - pts[2].x) + (pts[0].x - pts[2].x) * (pt.y - pts[2].y)) /
      denom;

  double w3 = 1.f - w1 - w2;

  return w1 * temperatures[0] + w2 * temperatures[1] + w3 * temperatures[2];
}

bool Cell::is_point_in_triangle(vec2d pt, const std::array<vec2d, 3>& tri) const {
  vec2d v0 = tri[2] - tri[0];
  vec2d v1 = tri[1] - tri[0];
  vec2d v2 = pt - tri[0];

  double dot00 = v0 * v0;
  double dot01 = v0 * v1;
  double dot02 = v0 * v2;
  double dot11 = v1 * v1;
  double dot12 = v1 * v2;

  double inv_denom = 1.0f / (dot00 * dot11 - dot01 * dot01);
  double u = (dot11 * dot02 - dot01 * dot12) * inv_denom;
  double v = (dot00 * dot12 - dot01 * dot02) * inv_denom;

  return (u >= 0) && (v >= 0) && (u + v <= 1);
}

} // namespace PhS
