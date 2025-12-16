#include "cell.hpp"

#include <iostream>

Cell::Cell(vec2<int> centroid, const Mesh& mesh, const InitialCondition& ic):
  centroid(centroid), 
  dim(mesh.get_cell_size()), 
  air_phase(Phase::PhaseType::AIR, ic.T_air, ic.kappa_air), 
  fluid_phase(Phase::PhaseType::FLUID, ic.T_fluid, ic.kappa_fluid), 
  velocity(ic.velocity)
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
  std::array<vec2<int>, 4> normals = {
    vec2<int>(0, 1), 
    vec2<int>(1, 0), 
    vec2<int>(0, -1),
    vec2<int>(-1, 0)
  };

  auto& intersection_pt = mesh.get_intersection_points(centroid.x, centroid.y);

  if(!intersection_pt)
  {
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
  else 
  {
    air_phase.active = true;
    fluid_phase.active = true;

    for(int i = 0; i < NB_FACE_CART; ++i)
    {
      std::array<vec2<float>, 2> pts = {intersection_pt.value().first, intersection_pt.value().second};
      for (const auto& pt: pts)
      {
        if (is_on_line(pt, corners[i], corners[i + 1]))
        {  
          Phase& phase1 = get_phase_associated_face(corners[i], pt, mesh);
          phase1.faces.emplace_back(Face({corners[i], pt}, vec2<float>(normals[i])));

          Phase& phase2 = get_phase_associated_face(pt, corners[i+1], mesh);
          phase2.faces.emplace_back(Face({pt, corners[i+1]}, vec2<float>(normals[i])));
        }
        else
        {
          Phase& current_phase = get_phase_associated_face(corners[i], corners[i + 1], mesh);
          current_phase.faces.emplace_back(Face({corners[i], corners[i + 1]}, vec2<float>(normals[i])));
        }
      }
    } 
  }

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

Phase& Cell::get_phase_associated_face(vec2<float> extr1, vec2<float> extr2, const Mesh& mesh)
{
  Phase& selected_phase = fluid_phase;
  
  vec2<float> AC = mesh.get_circle_center() - extr1; 
  vec2<float> BC = mesh.get_circle_center() - extr2; 

  if (AC.length() <= mesh.get_circle_radius() && BC.length() <= mesh.get_circle_radius())
    selected_phase = air_phase;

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
      return air_phase.T;
    case Phase::PhaseType::FLUID:
      return fluid_phase.T;
    default:
      std::cerr << "Phase type does not exist";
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
      std::cerr << "Phase type does not exist"; 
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

