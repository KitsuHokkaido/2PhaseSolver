#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "vec.hpp"
#include "mesh.hpp"

struct InitialCondition
{
  float T_fluid, T_air;
  float lambda_air, rho_cp_air; 
  float lambda_fluid, rho_cp_fluid;
  vec2<float> velocity;
};

struct Face 
{
  vec2<float> normal, barycenter;
  float surface;
  std::pair<vec2<float>, vec2<float>> nodes;
  
  Face() = default;
  ~Face() = default;
  Face(const Face&) = default;
  Face(Face&&) = default;
  Face& operator=(const Face&) = default;
  Face& operator=(Face&&) = default;
 
  Face(std::pair<vec2<float>, vec2<float>> nodes, vec2<float> normal):
    normal(normal), nodes(nodes)
  {
    surface = vec2<float>(nodes.first - nodes.second).length();
    barycenter = vec2<float>(nodes.first + nodes.second) * 0.5 ;
  }
};


struct Phase 
{
  enum class PhaseType {AIR=0, FLUID=1};
  PhaseType type;

  float T, lambda, rho_cp, kappa, V;
  vec2<float> barycenter;

  std::vector<Face> faces;

  bool active;

  Phase(PhaseType phase_type, float temp, float lambda, float rho_cp):
    type(phase_type), T(temp), kappa(lambda/rho_cp), active(false), lambda(lambda), rho_cp(rho_cp)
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
  using Grid = std::array<std::array<Cell, 40>, 40>;

  private:
    static constexpr uint8_t NB_FACE_CART = 4;

    vec2<float> dim;
    vec2<int> centroid;
    std::array<vec2<float>, 4> corners;
    
    vec2<float> velocity;
    
    Phase air_phase;
    Phase fluid_phase;

    std::optional<Face> interface;

    float NaN;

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
    const Phase::PhaseType get_activated_phase(vec2<float> pt) const;

    void set_temperature(float T_air, float T_fluid);

  private:
    float compute_diffusive_term(Phase& phase, const Grid& former_grid);
    float compute_convective_term(Phase& phase, const Grid& former_grid);
    float compute_corrective_diffusive_term(Phase& phase, const Grid& former_grid);
    float compute_corrective_convective_term(Phase& phase, const Grid& former_grid);
    float compute_interface_flux(const Grid& former_grid);

    bool is_on_line(vec2<float> pt_intersection, vec2<float> extr1, vec2<float> extr2);
    Phase* get_phase_associated_face(vec2<float> extr1, vec2<float> extr2, const Mesh& mesh);

    void generate_faces_by_phase(const Mesh& mesh);
    void generate_faces_for_cartesian(const Mesh& mesh);
    void generate_faces_for_intersection_pt(const Mesh& mesh, std::pair<vec2<float>, vec2<float>> intersection_pt);

    vec2<float> compute_barycenter_polygon(std::vector<vec2<float>> pts, float surface);
    float compute_surface_polygon(std::vector<vec2<float>> pts);
    std::vector<vec2<float>> get_pts_from_phase(const Phase& phase) const;

    bool is_point_in_polygon(const Phase& phase, vec2<float> pt) const;

};


