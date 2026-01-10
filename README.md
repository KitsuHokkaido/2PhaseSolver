<div align="center">

# 2PhaseSolver

**A high-performance finite volume solver for two-phase flow simulations**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C++-17-blue.svg)](https://isocpp.org/)
[![CMake](https://img.shields.io/badge/CMake-3.15+-blue.svg)](https://cmake.org/)

[Features](#features) • [Installation](#installation) • [Quick Start](#quick-start) • [Documentation](#documentation) • [Examples](#examples)

</div>

---

## Overview

2PhaseSolver is a 2D finite volume solver designed for two-phase flow simulations on Cartesian grids. The implementation is based on the cut-cell method with modified Arbitrary Lagrangian-Eulerian (ALE) formulation, as described in Dupuy et al. [1].

### Comparison

<div align="center">

| Two-Phase Flow | Single-Phase Flow |
|:--------------:|:-----------------:|
| ![Two Phase](docs/img/two_phase.png) | ![One Phase](docs/img/one_phase.png) |

</div>

## Features

- **2D two-phase flow simulation** on structured Cartesian grids
- **Cut-cell method** with modified ALE for improved accuracy and performance
- **Easy integration** via CMake with multiple usage options
- **VTK output** for visualization with ParaView
- **Ready-to-use templates** for quick project setup

## Requirements

- C++17 compatible compiler (GCC 7+, Clang 5+, MSVC 2017+)
- CMake 3.15 or higher
- Standard library with filesystem support

## Installation

### Quick Start with Templates

The easiest way to get started is using the provided templates in `templates/`:
```bash
# Copy a template to your project
cp -r templates/using_subdirectory my_project
cd my_project
# Follow the template's documentation
```

See [Templates Documentation](docs/templates.md) for details.

### Option 1: As a Subdirectory (Recommended for Development)

Add 2PhaseSolver directly to your project:
```cmake
# CMakeLists.txt
add_subdirectory(path/to/2PhaseSolver)
target_link_libraries(your_app PRIVATE 2PhaseSolver::2PhaseSolver)
```

**With Git submodule:**
```bash
git submodule add https://github.com/KitsuHokkaido/2PhaseSolver.git deps/2PhaseSolver
```

### Option 2: Pre-compiled Library (Recommended for Production)

**Build and install:**
```bash
git clone https://github.com/KitsuHokkaido/2PhaseSolver.git
cd 2PhaseSolver
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/path/to/install
cmake --build build
cmake --install build
```

**Use in your project:**
```cmake
# CMakeLists.txt
find_package(2PhaseSolver REQUIRED)
target_link_libraries(your_app PRIVATE 2PhaseSolver::2PhaseSolver)
```

Or manually:
```cmake
target_include_directories(your_app PRIVATE /path/to/install/include)
target_link_libraries(your_app PRIVATE /path/to/install/lib/lib2PhaseSolver.a)
```

### Build Options

| Option | Description | Default |
|--------|-------------|---------|
| `BUILD_SHARED_LIBS` | Build shared library instead of static | `OFF` |
| `BUILD_EXAMPLES` | Build example programs | `OFF` |

**Example:**
```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_EXAMPLES=ON
```

## Quick Start

### Basic Example
```cpp
#include <2PhaseSolver/Core.hpp>

int main() {
    // Define mesh
    Mesh mesh(vec2d(0, 0), vec2i(40, 40), vec2d(0.025, 0.025), 
              vec2d(0.5, 0.5), 0.2625);
    
    // Fluid properties
    FluidProperty water = {
        .T = 20.0,
        .lambda = 0.6898,
        .rho = 998.3,
        .cp = 6019.0
    };
    
    FluidProperty air = {
        .T = 30.0,
        .lambda = 0.02210,
        .rho = 210.5,
        .cp = 1200.0
    };
    
    // Initial and boundary conditions
    InitialCondition ic = {
        .intern_phase = air,
        .extern_phase = water,
        .velocity = {0.0, 0.0}
    };
    
    BoundaryCondition bc = {
        .left   = Side(Type::Dirichlet, 20.0),
        .right  = Side(Type::Dirichlet, 20.0),
        .top    = Side(Type::Dirichlet, 20.0),
        .bottom = Side(Type::Dirichlet, 20.0)
    };
    
    // Create solver and run
    Solver solver(mesh, bc, ic, "output");
    solver.run(3600.0 * 12, 10.0, 60, "bubble_simulation");
    
    return 0;
}
```

### Output Configuration

By default, results are written to `output/` in the current working directory:
```cpp
// Default: creates ./output/
Solver solver(mesh, bc, ic);

// Custom relative path: creates ./my_results/
Solver solver(mesh, bc, ic, "my_results");

// Absolute path
Solver solver(mesh, bc, ic, "/absolute/path/to/output");
```

Results are saved in VTK format and can be visualized with [ParaView](https://www.paraview.org/).

## Examples

The `examples/` directory contains several demonstration cases:

- `one_phase_convection.cpp` - Single-phase convection-diffusion
- `two_phase_bubble.cpp` - Heat transfer between two phases, e.g., heat transfer from the compressed air bubble to the surrounding environment (water)

**Build and run examples:**
```bash
cmake -B build -DBUILD_EXAMPLES=ON
cmake --build build
./examples/two_phase
```

## Documentation

See [Full Documentation](docs/index.md)

## Reference

[1] Dorian Dupuy, Adrien Toutant, Antoine Bittard Du Cluzeau, Guillaume Bois. *Time integration of cut-cell surfaces for geometric conservation, applied to scalar transport with moving interfaces*. Computers and Fluids, 2025, 295, pp.106627. [DOI:10.1016/j.compfluid.2025.106627](https://doi.org/10.1016/j.compfluid.2025.106627)

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

---

<div align="center">

[Back to top](#2phasesolver)

</div>
