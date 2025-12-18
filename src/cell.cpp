#include "cell.hpp"

#include <iostream>
#include <limits>
#include <algorithm>
#include <stdexcept>
#include <cassert>

Cell::Cell(vec2<int> centroid, const Mesh& mesh, const InitialCondition& ic):
  centroid(centroid), 
  dim(mesh.get_cell_size()), 
  air_phase(Phase::PhaseType::AIR, ic.T_air, ic.lambda_air, ic.rho_cp_air), 
  fluid_phase(Phase::PhaseType::FLUID, ic.T_fluid, ic.lambda_fluid, ic.rho_cp_fluid), 
  velocity(ic.velocity), 
  NaN(std::numeric_limits<float>::quiet_NaN())
{
  vec2<float> origin = mesh.get_origin();
  corners = {
    vec2<float>((centroid.x - 0.5) * dim.x, (centroid.y + 0.5) * dim.y) + origin, 
    vec2<float>((centroid.x + 0.5) * dim.x, (centroid.y + 0.5) * dim.y) + origin, 
    vec2<float>((centroid.x + 0.5) * dim.x, (centroid.y - 0.5) * dim.y) + origin, 
    vec2<float>((centroid.x - 0.5) * dim.x, (centroid.y - 0.5) * dim.y) + origin 
  };

  generate_faces_by_phase(mesh);
}

void Cell::generate_faces_by_phase(const Mesh& mesh)
{
  const auto& intersection_pt = mesh.get_intersection_points(centroid.y, centroid.x);

  if(!intersection_pt)
  {
    generate_faces_for_cartesian(mesh);
  }
  else 
  {
    generate_faces_for_intersection_pt(mesh, intersection_pt.value());
  }
}


void Cell::generate_faces_for_cartesian(const Mesh& mesh)
{
  std::array<vec2<int>, 4> normals = {
    vec2<int>(0, 1), 
    vec2<int>(1, 0), 
    vec2<int>(0, -1),
    vec2<int>(-1, 0)
  };

  Phase* current_phase = nullptr;
  vec2<float> center_cell = (corners[0] + corners[2]) * 0.5;
  vec2<float> distMC = center_cell - mesh.get_circle_center();
  
  if (distMC.length() <= mesh.get_circle_radius())
    current_phase = &air_phase;
  else
    current_phase = &fluid_phase;

  for(int i = 0; i < NB_FACE_CART; ++i)
  {
    int i_cycle = (i + 1) % NB_FACE_CART;
    current_phase->faces.emplace_back(Face({corners[i], corners[i_cycle]}, vec2<float>(normals[i])));
  }
  
  current_phase->active = true;
  current_phase->barycenter = center_cell;
  current_phase->V = current_phase->faces[0].surface *  current_phase->faces[1].surface;
}


void Cell::generate_faces_for_intersection_pt(const Mesh& mesh, std::pair<vec2<float>, vec2<float>> intersection_pt)
{
  std::array<vec2<int>, 4> normals = {
    vec2<int>(0, 1), 
    vec2<int>(1, 0), 
    vec2<int>(0, -1),
    vec2<int>(-1, 0)
  };

  air_phase.active = true;
  fluid_phase.active = true;

  vec2<float> normal_interface = vec2<float>(intersection_pt.first - intersection_pt.second).normal().normalized();
  interface = Face(intersection_pt, normal_interface);

  for(int i = 0; i < NB_FACE_CART; ++i)
  { 
    int i_cycle = (i + 1) % NB_FACE_CART;

    std::array<vec2<float>, 2> pts = {intersection_pt.first, intersection_pt.second};

    bool on_line = false;
    vec2<float> point;
    for (const auto& pt: pts)
    {
      if (is_on_line(pt, corners[i], corners[i_cycle]))
      {
        on_line = true;
        point = pt;
        break;
      }
    }

    if (on_line)
    {
      Phase* phase1 = get_phase_associated_face(corners[i], point, mesh); 
      phase1->faces.emplace_back(Face({corners[i], point}, vec2<float>(normals[i])));

      Phase* phase2 = get_phase_associated_face(point, corners[i_cycle], mesh);
      phase2->faces.emplace_back(Face({point, corners[i_cycle]}, vec2<float>(normals[i])));
    }
    else
    {
      Phase* current_phase = get_phase_associated_face(corners[i], corners[i_cycle], mesh);
      current_phase->faces.emplace_back(Face({corners[i], corners[i_cycle]}, vec2<float>(normals[i])));
    }
  } 

  std::vector<vec2<float>> air_nodes = get_pts_from_phase(air_phase);
  std::vector<vec2<float>> fluid_nodes = get_pts_from_phase(fluid_phase);
 
  air_phase.V = compute_surface_polygon(air_nodes); 
  air_phase.barycenter = compute_barycenter_polygon(air_nodes, air_phase.V);

  fluid_phase.V = compute_surface_polygon(fluid_nodes);
  fluid_phase.barycenter = compute_barycenter_polygon(fluid_nodes, fluid_phase.V);
}

std::vector<vec2<float>> Cell::get_pts_from_phase(const Phase& phase) const
{
  std::vector<vec2<float>> points;

  for (const Face& face: phase.faces)
  {
    points.emplace_back(face.nodes.first);
    points.emplace_back(face.nodes.second);
  }

  points.erase(std::unique(points.begin(), points.end()), points.end());

  std::reverse(points.begin(), points.end());

  if(!(points.front() == points.back()))
    points.emplace_back(points.front());

  return points;
}


vec2<float> Cell::compute_barycenter_polygon(std::vector<vec2<float>> pts, float surface)
{
  vec2<float> pt = {0, 0};
  for(size_t i = 0; i < pts.size() - 1; ++i)
  {
    pt += (pts[i] + pts[i+1]) * (pts[i].x * pts[i + 1].y - pts[i + 1].x * pts[i].y);
  }

  pt = (1/(6.f * surface)) * pt;

  return pt;
}

float Cell::compute_surface_polygon(std::vector<vec2<float>> pts)
{
  float surface = 0;

  for(size_t i = 0; i < pts.size() - 1; ++i)
  {
    surface += pts[i].x * pts[i+1].y - pts[i+1].x*pts[i].y;
  }

  return surface/2;
}

bool Cell::is_on_line(vec2<float> pt_intersection, vec2<float> extr1, vec2<float> extr2)
{
  vec2<float> AB = extr1 - extr2;
  vec2<float> AM = pt_intersection - extr1;

  if ((AB ^ AM) != 0)
  {
    return false;
  }
  return true;
}

Phase* Cell::get_phase_associated_face(vec2<float> extr1, vec2<float> extr2, const Mesh& mesh)
{
  Phase* selected_phase = &fluid_phase;
  
  vec2<float> AC = mesh.get_circle_center() - extr1; 
  vec2<float> BC = mesh.get_circle_center() - extr2; 

  if (AC.length() <= mesh.get_circle_radius() && BC.length() <= mesh.get_circle_radius())
    selected_phase = &air_phase;

  return selected_phase;
}

void Cell::compute(const Grid& former_grid, float delta_t)
{
  if (air_phase.active)
  {
    air_phase.T = former_grid[centroid.y][centroid.x].get_temperature(Phase::PhaseType::AIR) 
      + (delta_t / air_phase.V) 
      * (air_phase.kappa * compute_diffusive_term(air_phase, former_grid) - compute_convective_term(air_phase, former_grid));  
  }

  if (fluid_phase.active)
  {
    fluid_phase.T = former_grid[centroid.y][centroid.x].get_temperature(Phase::PhaseType::FLUID) 
      + (delta_t / fluid_phase.V)
      * (fluid_phase.kappa * compute_diffusive_term(fluid_phase, former_grid) - compute_convective_term(fluid_phase, former_grid)); 
  }

  if (fluid_phase.active && air_phase.active)
  {
    float flux_interface = compute_interface_flux(former_grid);
    
    fluid_phase.T += (delta_t / fluid_phase.V) * flux_interface;
    air_phase.T += (delta_t / air_phase.V) * flux_interface;

    if (fluid_phase.V < 0.025 * dim.x)
    {
      throw std::runtime_error("A correction need to be applied for air phase");
    }
    if (air_phase.V < 0.025 * dim.x)
    {
      throw std::runtime_error("A correction need to be applied for fluid phase");
    }
  }
}

float Cell::compute_interface_flux(const Grid& former_grid)
{
  if (!interface)
    throw std::runtime_error("This situation should necessarily lead to an interface !\n");

  float interface_flux = 0;

  vec2<float> pt_probe_internal = interface->barycenter - interface->normal * dim.x;
  vec2<float> pt_probe_external = interface->barycenter + interface->normal * dim.x;
  
  vec2<int> internal_pos(pt_probe_internal * (1/dim.x));
  vec2<int> external_pos(pt_probe_external * (1/dim.x));

  std::cout << centroid.x << ", " << centroid.y << "\n";
  std::cout << internal_pos.x << " " << internal_pos.y << "\n";
  std::cout << external_pos.x << " " << external_pos.y << "\n";

  const Cell& internal_cell = former_grid[internal_pos.y][internal_pos.x]; 
  const Cell& external_cell = former_grid[external_pos.y][external_pos.x];
  
  /*
  if (centroid == vec2<int>(22, 12))
  {
    std::cerr << "Error occured : \n";
    std::cout << pt_probe_internal.x << ", " << pt_probe_internal.y << "\n";
    std::cout << pt_probe_external.x << ", " << pt_probe_external.y << "\n";

    std::cout << ((internal_cell.get_activated_phase(pt_probe_internal) == Phase::PhaseType::AIR) ? "air" : "fluid") << "\n";
    std::cout << ((external_cell.get_activated_phase(pt_probe_external) == Phase::PhaseType::AIR) ? "air" : "fluid") << "\n";

    throw std::runtime_error("Impossible !!!!");
  }*/

  float lambda1 = (internal_cell.get_activated_phase(pt_probe_internal) == Phase::PhaseType::AIR) ? air_phase.lambda : fluid_phase.lambda;
  float lambda2 = (external_cell.get_activated_phase(pt_probe_external) == Phase::PhaseType::AIR) ? air_phase.lambda : fluid_phase.lambda;

  std::cout << "here\n";
  float T1 = internal_cell.get_temperature(internal_cell.get_activated_phase(pt_probe_internal)); 
  float T2 = external_cell.get_temperature(external_cell.get_activated_phase(pt_probe_external));

  float d1 = dim.x;
  float d2 = dim.y;

  float T_facette = (lambda1 * T1 / d1 + lambda2 * T2 / d2) / (lambda1/d1 + lambda2/d2);

  interface_flux = lambda1 * (T1 - T_facette) / d1; 

  return interface_flux * interface->surface;
}

float Cell::compute_diffusive_term(Phase& phase, const Grid& former_grid)
{
  float diff_term = 0;

  for(const Face& face: phase.faces)
  {
    vec2<int> pos_neighbourg = vec2<int>(centroid.x + face.normal.x, centroid.y + face.normal.y);

    const Cell& cell_neighbourg = former_grid[pos_neighbourg.y][pos_neighbourg.x];
    
    float d = vec2<float>(cell_neighbourg.get_barycenter(phase.type) - phase.barycenter).length(); 
    
    float gradT = (cell_neighbourg.get_temperature(phase.type) - phase.T) / d;

    diff_term += gradT * face.surface;
  }

  return diff_term;
}

float Cell::compute_convective_term(Phase& phase, const Grid& former_grid)
{
  float conv_term = 0;

  for(const Face& face: phase.faces)
  {
    vec2<int> pos_neighbourg = vec2<int>(centroid.x + face.normal.x, centroid.y + face.normal.y);

    const Cell& cell_neighbourg = former_grid[pos_neighbourg.y][pos_neighbourg.x];

    float face_flux = velocity * face.normal * face.surface;
    
    float Tf_upwind = (face_flux > 0) ? phase.T : cell_neighbourg.get_temperature(phase.type);
    conv_term += Tf_upwind * face_flux;
  }

  return conv_term;
}

const float Cell::get_temperature(Phase::PhaseType phase_type) const
{
  switch (phase_type) 
  {
    case Phase::PhaseType::AIR:
      return (air_phase.active) ? air_phase.T : NaN;
    case Phase::PhaseType::FLUID:
      return (fluid_phase.active) ? fluid_phase.T : NaN;
    default:
      throw std::runtime_error("Phase type does not exist");
  }    
}

const vec2<float> Cell::get_barycenter(Phase::PhaseType phase_type) const
{
  switch (phase_type) 
  {
    case Phase::PhaseType::AIR:
      return air_phase.barycenter;
    case Phase::PhaseType::FLUID:
      return fluid_phase.barycenter;
    default:
      throw std::runtime_error("Phase type does not exist"); 
  }    
}

const vec2<float> Cell::get_velocity() const
{
  return velocity;
}


void Cell::set_temperature(float T_air, float T_fluid)
{
  air_phase.T = T_air;
  fluid_phase.T = T_fluid;
}

const Phase::PhaseType Cell::get_activated_phase(vec2<float> pt) const
{
  if (air_phase.active && is_point_in_polygon(air_phase, pt))
  {
    std::cout << "air\n";
    return Phase::PhaseType::AIR;
  }
  else if(fluid_phase.active && is_point_in_polygon(fluid_phase, pt))
  {
    std::cout << "fluid\n";
    return Phase::PhaseType::FLUID;
  }
  else
    throw std::runtime_error("Pb ici hihi");
}

template <typename T> 
int sgn(T val) 
{
  return (T(0) < val) - (val < T(0));
}

bool Cell::is_point_in_polygon(const Phase& phase, vec2<float> pt) const
{
  std::vector<vec2<float>> pts = get_pts_from_phase(phase);

  vec2<float> AB = pts[0] - pts[1];
  vec2<float> AP = pts[0] - pt;

  float sign = sgn(AB^AP);

  for(int i = 0; i < pts.size() - 1; ++i)
  {
    vec2<float> AB = pts[i] - pts[i + 1];
    vec2<float> AP = pts[i] - pt;

    if(sgn(AB ^ AP) != sign)
      return false;
  }
  return true;
}

