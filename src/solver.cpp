#include "solver.hpp"

#include <string>
#include <fstream>
#include <iostream>

Solver::Solver(const Mesh& mesh, const BoundaryCondition& bc, const InitialCondition& ic):
  grid(std::move(generate_topological_cells(mesh, ic))), mesh(mesh), bc(bc), 
  output(fs::path("output")), output_step(fs::path("output") / "steps")
{
  set_boundary_conditions(bc);

  //create_env_export();
  //export_timestep_data(0);
  //export_pvd_series("test", 1, 1, 1);
}

Solver::Grid Solver::generate_topological_cells(const Mesh& mesh, const InitialCondition& ic)
{

  Solver::Grid grid;
  for(int x = 0; x < mesh.get_nb_cells().x; ++x)
  {
    for(int y = 0; y < mesh.get_nb_cells().y; ++y)
    {
      grid[x][y] = std::move(Cell(vec2<int>(y, x), mesh, ic));
    }
  }

  return grid;
}

void Solver::set_boundary_conditions(const BoundaryCondition& bc)
{
  //LEFT
  for (int i = 0; i < mesh.get_nb_cells().y; ++i)
  {
    grid[i][0].set_temperature(0, bc.left.value);
  }

  //RIGHT
  for (int i = 0; i < mesh.get_nb_cells().y; ++i)
  {
    grid[i][mesh.get_nb_cells().x - 1].set_temperature(0, bc.right.value);
  }

  //TOP
  for (int i = 0; i < mesh.get_nb_cells().x; ++i)
  {
    grid[0][i].set_temperature(0, bc.top.value);
  }

  //BOTTOM
  for (int i = 0; i < mesh.get_nb_cells().x; ++i)
  {
    grid[mesh.get_nb_cells().y - 1][i].set_temperature(0, bc.bottom.value);
  }

}

void Solver::run(float T, float delta_t, int write_step, const std::string& filename)
{
  std::cout << "Starting computing...\n";

  std::cout << "Creation of the work environnement...\n";
  create_env_export();
  std::cout << "Done !\n";
  
  int N_step = T / delta_t;

  Grid current_grid(grid);
  export_timestep_data(0);

  for (unsigned int step = 0; step < N_step; ++step)
  {
    std::cout << "Step " << step << " :\n";
    std::cout << "¯¯¯¯¯¯¯¯¯\n";

    set_boundary_conditions(bc);
    
    for(unsigned int i = 1; i < grid.size() - 1; ++i)
    {
      for(unsigned int j = 1; j < grid.size() - 1; ++j)
      {
        current_grid[i][j].compute(grid, delta_t);
      }
    }

    grid = current_grid;

    if (step % write_step == 0)
    {
      std::cout << "Writing datas... \n";
      export_timestep_data(step + write_step);
    }
  }

  std::cout << "Computing done !\n";

  std::cout << "Writing final data !\n";
  export_pvd_series(filename, N_step, write_step, delta_t);
  std::cout << "Done !\n";
}

void Solver::create_env_export()
{
  try 
  {
    if(!fs::exists(output))
      fs::create_directories(output);

    if(!fs::exists(output_step))
    {
      fs::create_directories(output_step);
    }
  }
  catch (const fs::filesystem_error& e) 
  {
    std::cerr << "Error creation folder: " << e.what() << "\n";
  }
  catch (const std::exception& e) 
  {
    std::cerr << "Error: " << e.what() << '\n';
  }
}

void Solver::export_timestep_data(int step)
{
  std::ostringstream filename;
  filename << "output/steps/step_" << std::setfill('0') << std::setw(6) << step << ".vts";

  std::ofstream file(filename.str());
    
  // Format VTS (Structured Grid XML)
  file << "<?xml version=\"1.0\"?>\n";
  file << "<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
  file << "  <StructuredGrid WholeExtent=\"0 " << mesh.get_nb_cells().x 
       << " 0 " << mesh.get_nb_cells().y << " 0 0\">\n";
  
  file << "    <Piece Extent=\"0 " << mesh.get_nb_cells().x 
       << " 0 " << mesh.get_nb_cells().y << " 0 0\">\n";
  
  // ===== GÉOMÉTRIE (points) =====
  file << "      <Points>\n";
  file << "        <DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  
  for (int j = 0; j <= mesh.get_nb_cells().y; ++j) 
  {
    for (int i = 0; i <= mesh.get_nb_cells().x; ++i) 
    {
      float x = i * mesh.get_cell_size().x;
      float y = j * mesh.get_cell_size().y;
      file << x << " " << y << " 0.0 \n";
    }
  }
  file << "\n        </DataArray>\n";
  file << "      </Points>\n";
  
  // ===== DONNÉES PAR CELLULE =====
  file << "      <CellData>\n";
  
  // Température phase fluide
  file << "        <DataArray type=\"Float32\" Name=\"temperature_fluid\" format=\"ascii\">\n";
  for (int j = 0; j < grid.size(); ++j) 
  {
    for (int i = 0; i < grid.size(); ++i) 
    {
      file << grid[j][i].get_temperature(Phase::PhaseType::FLUID) << " ";
    }
    file << "\n";
  }
  file << "\n        </DataArray>\n";
  
  // Température phase air
  file << "        <DataArray type=\"Float32\" Name=\"temperature_air\" format=\"ascii\">\n";
  for (int j = 0; j < grid.size(); ++j) {
    for (int i = 0; i < grid.size(); ++i) {
      file << grid[j][i].get_temperature(Phase::PhaseType::AIR) << " ";
    }
    file << "\n";
  }
  file << "\n        </DataArray>\n";

  // Vitesse
  file << "        <DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (int j = 0; j < mesh.get_nb_cells().y; ++j) 
  {
    for (int i = 0; i < mesh.get_nb_cells().x; ++i) 
    {
      vec2<float> vel = grid[j][i].get_velocity();
      file << vel.x << " " << vel.y << " 0.0  \n";
    }
  }
  file << "\n        </DataArray>\n";
   
  file << "      </CellData>\n";
  file << "    </Piece>\n";
  file << "  </StructuredGrid>\n";
  file << "</VTKFile>\n";
  
  file.close();
}

void Solver::export_pvd_series(const std::string& series_name, int nb_step, int write_step, float dt)
{

  std::ofstream pvd(output / (series_name + ".pvd"));
    
  pvd << "<?xml version=\"1.0\"?>\n";
  pvd << "<VTKFile type=\"Collection\" version=\"0.1\">\n";
  pvd << "  <Collection>\n";
  
  for (int step = 0; step < nb_step; step+=write_step) 
  {
    double time = step * dt;
    pvd << "    <DataSet timestep=\"" << time 
        << "\" group=\"\" part=\"0\" "
        << "file=\"steps/step_" << std::setfill('0') << std::setw(6) 
        << step << ".vts\"/>\n";
  }
  
  pvd << "  </Collection>\n";
  pvd << "</VTKFile>\n";
  
  pvd.close();
}
