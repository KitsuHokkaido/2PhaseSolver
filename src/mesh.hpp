#pragma once

#include <array>
#include <optional>
#include <string>

#include"vec.hpp"

class Mesh
{
  private:
    vec2<int> domain_size, nb_cells;
    vec2<float> cell_size, center_circle, origin;
    float radius;

    std::array<std::array<std::optional<std::pair<vec2<float>, vec2<float>>>, 40>, 40> grid_intersection;

  public:
    Mesh(vec2<float> origin, vec2<int> domain_size, vec2<float> cell_size, vec2<float> center_circle, float radius);
    ~Mesh();
    
  public:
    const std::optional<std::pair<vec2<float>, vec2<float>>> get_intersection_points(int x, int y) const;
    const vec2<int> get_nb_cells() const;
    const vec2<float> get_cell_size() const;
    void export_to_vtk(const std::string& filename);
    const vec2<float> get_circle_center() const;
    const float get_circle_radius() const;
    const vec2<float> get_origin() const;

  private:
    void generate_intersection_pt();
    std::optional<std::pair<vec2<float>, vec2<float>>> get_point_intersection_cell(int x, int y);
    std::optional<vec2<float>> pt_intersected_by_circle(vec2<float> pt1, vec2<float> pt2);

    void export_circle_mesh(const std::string& filename);
};
