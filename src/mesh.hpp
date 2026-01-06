#pragma once

#include <optional>
#include <string>

#include "vec.hpp"
#include "grid.hpp"

class Mesh
{
  private:
    const vec2i domain_size;
    vec2i nb_cells;
    const vec2d cell_size, center_circle, origin;
    const double radius;

    Grid2D<std::optional<std::pair<vec2d, vec2d>>> grid_intersection;

  public:
    Mesh(vec2d origin, vec2i domain_size, vec2d cell_size, vec2d center_circle, double radius);
    ~Mesh();
    
  public:
    const std::optional<std::pair<vec2d, vec2d>> get_intersection_points(int x, int y) const;
    const vec2i get_nb_cells() const;
    const vec2d get_cell_size() const;
    void export_to_vtk(const std::string& filename);
    const vec2d get_circle_center() const;
    double get_circle_radius() const;
    const vec2d get_origin() const;

  private:
    void generate_intersection_pt();
    std::optional<std::pair<vec2d, vec2d>> get_point_intersection_cell(int x, int y);
    std::optional<vec2d> pt_intersected_by_circle(vec2d pt1, vec2d pt2);

    void export_circle_mesh(const std::string& filename);
};
