#include <array>
#include <cstdint>
#include <vector>

#include "vec.hpp"

struct Face 
{
  vec2<float> normal;
  float surface;
  
  Face() = default;
  Face(std::array<vec2<float>, 2> nodes, vec2<float> normal):
    normal(std::move(normal))
  {
    surface = vec2<float>(nodes[0] - nodes[1]).length();
  }
  ~Face() = default;
};


struct Phase 
{
  enum class PhaseType {AIR=0, FLUID=1};
  PhaseType type;

  float T, kappa;
  vec2<float> barycenter;

  std::vector<Face> faces;

  Phase(PhaseType phase_type):
    type(phase_type)
  {}
  ~Phase();
}; 


class Cell 
{
  using Grid = std::array<std::array<Cell, 10>, 10>;

  private:
    const uint8_t NB_FACE_CART;

    vec2<float> dim;
    vec2<int> centroid;
    std::array<vec2<float>, 4> corners;
    
    vec2<float> velocity;
    
    Phase air_phase;
    Phase fluid_phase;

    Face interface;

  public:
    Cell();
    Cell(vec2<int> centroid, vec2<float> dim, const std::array<vec2<float>, 2>& intersection_pt);
    Cell(const Cell&) = default;
    Cell(Cell&&) = default;
    Cell& operator=(const Cell&) = default;
    Cell& operator=(Cell&& other); 
    ~Cell();

  public:
    void compute(const Grid& former_grid, float delta_t);

    const float get_temperature(Phase::PhaseType phase_type) const;
    const vec2<float> get_velocity(Phase::PhaseType phase_type) const;

  private:
    float compute_diffusive_term(Phase& phase, const Grid& former_grid);
    float compute_convective_term(Phase& phase, const Grid& former_grid);

    bool is_on_line(vec2<float> pt_intersection, vec2<float> extr1, vec2<float> extr2);
    Phase& get_phase_associated_face(vec2<float> extr1, vec2<float> extr2);

    void generate_faces_by_phase(const std::array<vec2<float>, 2>& intersection_pt);

};


