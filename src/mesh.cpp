#include "mesh.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <iostream>
#include <fstream>
#include <vector>
#include <filesystem>

namespace fs = std::filesystem;

Mesh::Mesh(vec2d origin, vec2i domain_size, vec2d cell_size, vec2d center_circle, double radius):
  domain_size(domain_size), cell_size(cell_size), center_circle(center_circle), origin(origin + cell_size*0.5), radius(radius),
  grid_intersection(domain_size.x / cell_size.x, domain_size.y / cell_size.y)
{
  nb_cells = vec2i(grid_intersection.size_x(), grid_intersection.size_y());
  
  if(radius != 0)
    generate_intersection_pt();
}

Mesh::~Mesh()
{}

void Mesh::generate_intersection_pt()
{
  for (int x = 0; x < nb_cells.x; ++x)
  {
    for (int y = 0; y < nb_cells.y; ++y)
    {
      grid_intersection(x, y) = get_point_intersection_cell(x, y);
    }
  }
}


std::optional<std::pair<vec2d, vec2d>> Mesh::get_point_intersection_cell(int x, int y)
{
  std::array<vec2d, 4> corners = {{
    origin + vec2d((x - 0.5) * cell_size.x, (y + 0.5) * cell_size.y), 
    origin + vec2d((x + 0.5) * cell_size.x, (y + 0.5) * cell_size.y), 
    origin + vec2d((x + 0.5) * cell_size.x, (y - 0.5) * cell_size.y), 
    origin + vec2d((x - 0.5) * cell_size.x, (y - 0.5) * cell_size.y) 
  }};

  std::array<std::pair<vec2d, vec2d>, 4> faces = {{
    {corners[0], corners[1]}, 
    {corners[1], corners[2]}, 
    {corners[2], corners[3]}, 
    {corners[3], corners[0]}, 
  }};

  std::array<vec2d, 2> pts_intersect;
  int i = 0;

  for (const auto& face: faces)
  {
    auto pt_intersect = pt_intersected_by_circle(face.first, face.second);

    if (pt_intersect)
    {
      pts_intersect[i] = pt_intersect.value();
      i++;
      if (i > 2)
      {
        throw std::runtime_error("Can't have more than 1 interface by cell, nb pt intersections > 2 !\n");
      }
    }
  }
  if (i != 2)
  {
    return {};
  }

  return std::pair<vec2d, vec2d>(pts_intersect[0], pts_intersect[1]);
}

std::optional<vec2d> Mesh::pt_intersected_by_circle(vec2d pt1, vec2d pt2)
{
  vec2d f = pt1 - center_circle;
  vec2d d = pt2 - pt1;

  double a = d*d;
  double b = 2 * (f*d);
  double c = f*f - radius * radius;

  double discriminant = b*b - 4*a*c;

  if (discriminant < 0)
  {
    return {};
  }

  double t1 = (-b + std::sqrt(discriminant)) / (2 * a); 
  double t2 = (-b - std::sqrt(discriminant)) / (2 * a);

  if (t1 >= 0 && t1 <= 1)
  {
    return pt1 + t1 * d;  
  }
  else if (t2 >= 0 && t2 <= 1)
  {
    return pt1 + t2 * d;  
  }

  return {};
}

void Mesh::export_to_vtk(const std::string& filename)
{
  fs::path output = fs::path("output");

  if(!fs::exists(output))
    fs::create_directories(output);
  
  fs::path output_path = output / (filename + ".vtk");

  std::ofstream file(output_path);

  file << "# vtk DataFile Version 3.0\n";
  file << "Structured Cartesian Mesh\n";
  file << "ASCII\n";
  file << "DATASET STRUCTURED_GRID\n\n";

  file << "DIMENSIONS " << nb_cells.x + 1 << " " << nb_cells.y + 1 << " 1\n\n"; 

  int total_points = (nb_cells.x + 1) * (nb_cells.y + 1);
  file << "POINTS " << total_points << " double\n";

  for (int j = 0; j <= nb_cells.y; ++j) 
  {
    for (int i = 0; i <= nb_cells.x; ++i) 
    {
        double x = i * cell_size.x;
        double y = j * cell_size.y;
        file << x << " " << y << " 0.0\n";
    }
  }

  file.close();

  export_circle_mesh(output / filename);
}

void Mesh::export_circle_mesh(const std::string& filename)
{
  std::ofstream file(filename + "_circle.vtk");

  file << "# vtk DataFile Version 3.0\n";
  file << "Circle intersection segments\n";
  file << "ASCII\n";
  file << "DATASET POLYDATA\n\n";

  std::vector<vec2d> points;
  std::vector<std::pair<int, int>> segments;
    
  for (int i = 0; i < nb_cells.x; ++i) 
  {
    for (int j = 0; j < nb_cells.y; ++j) 
    {
      if (grid_intersection(i, j)) 
      {
        auto [pt1, pt2] = grid_intersection(i, j).value();
        
        int id1 = points.size();
        points.push_back(pt1);
        
        int id2 = points.size();
        points.push_back(pt2);
        
        segments.push_back({id1, id2});
      }
    }
  }
    
  file << "POINTS " << points.size() << " double\n";
  for (const auto& pt : points) 
  {
    file << pt.x << " " << pt.y << " 0.0\n";
  }
  file << "\n";
  
  file << "LINES " << segments.size() << " " << (segments.size() * 3) << "\n";
  for (const auto& [id1, id2] : segments) 
  {
    file << "2 " << id1 << " " << id2 << "\n";
  }
  
  file.close();
}

const std::optional<std::pair<vec2d, vec2d>> Mesh::get_intersection_points(int x, int y) const
{
  return grid_intersection(x, y);
}

const vec2i Mesh::get_nb_cells() const
{
  return nb_cells;
}
const vec2d Mesh::get_cell_size() const
{
  return cell_size;
}

const vec2d Mesh::get_circle_center() const
{
  return center_circle;
}

double Mesh::get_circle_radius() const
{
  return radius;
}

const vec2d Mesh::get_origin() const
{
  return origin;
}
