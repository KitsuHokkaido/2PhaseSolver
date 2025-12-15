#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "vec.hpp"
#include "mesh.hpp"

struct InitialCondition
{
  float T_fluid, T_air, kappa_air, kappa_fluid;
  vec2<float> velocity;
};

struct Face 
{
  vec2<float> normal;
  float surface;
  
  Face() = default;
  ~Face() = default;
  Face(const Face&) = default;
  Face(Face&&) = default;
  Face& operator=(const Face&) = default;
  Face& operator=(Face&&) = default;
 
  Face(std::array<vec2<float>, 2> nodes, vec2<float> normal):
    normal(std::move(normal))
  {
    surface = vec2<float>(nodes[0] - nodes[1]).length();
  }
};


struct Phase 
{
  enum class PhaseType {AIR=0, FLUID=1};
  PhaseType type;

  float T, kappa, V;
  vec2<float> barycenter;

  std::vector<Face> faces;

  bool active;

  Phase(PhaseType phase_type, float temp, float kappa):
    type(phase_type), T(temp), kappa(kappa), active(false)
  {}

  Phase()=default;
  Phase(const Phase&) = default;
  Phase(Phase&&) = default;
  Phase& operator=(const Phase&)=default;
  Phase& operator=(Phase&&)=default;
  ~Phase() = default;
}; 


class Cell 
{
  using Grid = std::array<std::array<Cell, 44>, 44>;

  private:
    static constexpr uint8_t NB_FACE_CART = 4;

    vec2<float> dim;
    vec2<int> centroid;
    std::array<vec2<float>, 4> corners;
    
    vec2<float> velocity;
    
    Phase air_phase;
    Phase fluid_phase;

    Face interface;

  public:
    Cell() = default;
    Cell(vec2<int> centroid, const Mesh& mesh, const InitialCondition& ic);
    Cell(const Cell&) = default;
    Cell(Cell&&) = default;
    Cell& operator=(const Cell&) = default;
    Cell& operator=(Cell&&) = default; 
    ~Cell() = default;

  public:
    void compute(const Grid& former_grid, float delta_t);

    const float get_temperature(Phase::PhaseType phase_type) const;
    const vec2<float> get_velocity() const;
    const vec2<float> get_barycenter(Phase::PhaseType phase_type) const;

    void set_temperature(float T_air, float T_fluid);

  private:
    float compute_diffusive_term(Phase& phase, const Grid& former_grid);
    float compute_convective_term(Phase& phase, const Grid& former_grid);

    bool is_on_line(vec2<float> pt_intersection, vec2<float> extr1, vec2<float> extr2);
    Phase& get_phase_associated_face(vec2<float> extr1, vec2<float> extr2, const Mesh& mesh);

    void generate_faces_by_phase(const Mesh& mesh);

};


