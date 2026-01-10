# Using Pre-compiled 2PhaseSolver

This template shows how to use a pre-compiled version of 2PhaseSolver.

## Prerequisites

You need to have 2PhaseSolver built and installed first:
```bash
# Clone and build 2PhaseSolver
git clone https://github.com/KitsuHokkaido/2PhaseSolver.git
cd 2PhaseSolver

# Build and install
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/path/to/install
cmake --build build
cmake --install build
```

## Setup Your Project

Copy this template to your project:
```bash
cp -r templates/using_precompiled MyProject
cd MyProject
```

## Build

### Method 1: Specify path during cmake configuration
```bash
cmake -B build -D2PhaseSolver_DIR=/path/to/install/lib/cmake/2PhaseSolver
cmake --build build
./build/my_simulation
```

### Method 2: System-wide installation

If you installed to a standard location (e.g., `/usr/local`):
```bash
cmake -B build
cmake --build build
./build/my_simulation
```

### Method 3: Manual setup

If `find_package` fails, uncomment the manual setup section in `CMakeLists.txt` (Option 3) and adjust paths.

