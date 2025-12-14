#include "cell.hpp"
#include <iostream>

Cell::Cell(vec2<int> centroid, vec2<float> dim, const std::array<vec2<float>, 2>& intersection_pt):
  centroid(centroid), 
  dim(dim), 
  NB_FACE_CART(4), 
  air_phase(Phase::PhaseType::AIR), 
  fluid_phase(Phase::PhaseType::FLUID)
{
  corners = {
    vec2<float>((centroid.x - 0.5) * dim.x, (centroid.y + 0.5) * dim.y), 
    vec2<float>((centroid.x + 0.5) * dim.x, (centroid.y + 0.5) * dim.y), 
    vec2<float>((centroid.x + 0.5) * dim.x, (centroid.y - 0.5) * dim.y), 
    vec2<float>((centroid.x - 0.5) * dim.x, (centroid.y - 0.5) * dim.y) 
  };

  generate_faces_by_phase(intersection_pt);
}

void Cell::generate_faces_by_phase(const std::array<vec2<float>, 2>& intersection_pt)
{
  std::array<vec2<int>, 4> normals = {
    vec2<int>(0, 1), 
    vec2<int>(1, 0), 
    vec2<int>(0, -1),
    vec2<int>(-1, 0)
  }; 

  for(uint8_t i = 0; i < NB_FACE_CART; ++i)
  {
    if (is_on_line(intersection_pt[0], corners[i], corners[i + 1]))
    {  
      Phase& phase1 = get_phase_associated_face(corners[i], intersection_pt[0]);
      phase1.faces.emplace_back(Face({corners[i], intersection_pt[0]}, vec2<float>(normals[i])));

      Phase& phase2 = get_phase_associated_face(intersection_pt[0], corners[i+1]);
      phase2.faces.emplace_back(Face({intersection_pt[0], corners[i+1]}, vec2<float>(normals[i])));
    }
    else
    {
      Phase& current_phase = get_phase_associated_face(corners[i], corners[i + 1]);
      current_phase.faces.emplace_back(Face({corners[i], corners[i + 1]}, vec2<float>(normals[i])));
    }
  }
}

bool Cell::is_on_line(vec2<float> pt_intersection, vec2<float> extr1, vec2<float> extr2)
{
  vec2<float> diff = extr1 - extr2;

  if (diff.x == 0 && (extr1.y < pt_intersection.y && pt_intersection.y < extr2.y))
  {
    return true;
  }
  else if(diff.y == 0 && (extr1.x < pt_intersection.x && pt_intersection.x < extr2.x)) 
  {
    return true;
  }

  return false;
}

Phase& Cell::get_phase_associated_face(vec2<float> extr1, vec2<float> extr2)
{
  Phase& phase_selected = air_phase;
  return phase_selected;
}

Cell::Cell(Cell&& other):
  NB_FACE_CART(std::move(other.NB_FACE_CART)), dim(std::move(other.dim)), centroid(std::move(other.centroid)),
  fluid_phase(std::move(other.fluid_phase)), air_phase(std::move(other.air_phase)), 
  interface(std::move(other.interface)), velocity(std::move(velocity)), corners(std::move(other.corners))  

{}

void Cell::compute(const Grid& former_grid, float delta_t)
{
  air_phase.T = former_grid[centroid.x][centroid.y].get_temperature(Phase::PhaseType::AIR) +
    delta_t * (air_phase.kappa * compute_diffusive_term(air_phase, former_grid) - compute_convective_term(air_phase, former_grid));

  fluid_phase.T = former_grid[centroid.x][centroid.y].get_temperature(Phase::PhaseType::FLUID) + 
    delta_t * (fluid_phase.kappa * compute_diffusive_term(fluid_phase, former_grid) - compute_convective_term(fluid_phase, former_grid)); 
}

float Cell::compute_diffusive_term(Phase& phase, const std::array<std::array<Cell, 10>, 10>& former_grid)
{
  return 0;
}

float Cell::compute_convective_term(Phase& phase, const std::array<std::array<Cell, 10>, 10>& former_grid)
{
  float conv_term = 0;

  for(const Face& face: phase.faces)
  {
    vec2<int> pos_neighbourg = vec2<int>(centroid.x + face.normal.x, centroid.y + face.normal.y);

    const Cell& cell_neighbourg = former_grid[pos_neighbourg.x][pos_neighbourg.y];
    
    vec2<float> Tv_neighbourg = cell_neighbourg.get_temperature(phase.type) * cell_neighbourg.get_velocity(phase.type);
    float Tv_f = (phase.T * velocity + Tv_neighbourg) * face.normal / 2;

    conv_term += Tv_f * face.surface;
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
  }
    
}

