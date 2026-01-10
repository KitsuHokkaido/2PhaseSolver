# Using 2PhaseSolver as Subdirectory

This template shows how to integrate 2PhaseSolver directly into your project.

## Setup

### Method 1: Git Submodule (Recommended)
```bash
# In your project root
git submodule add https://github.com/KitsuHokkaido/2PhaseSolver.git deps/2PhaseSolver
git submodule update --init --recursive
```

### Method 2: Direct Copy
```bash
# Copy 2PhaseSolver directory to your project
cp -r /path/to/2PhaseSolver ./
```

## Build
```bash
cmake -B build
cmake --build build
./build/my_simulation
```

