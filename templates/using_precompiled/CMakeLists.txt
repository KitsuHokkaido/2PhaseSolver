cmake_minimum_required(VERSION 3.15)
project(MySimulation LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ============================================
# Find pre-compiled 2PhaseSolver
# ============================================

# Option 1: Installed system-wide (e.g., /usr/local)
# find_package(2PhaseSolver REQUIRED)

# Option 2: Custom installation path
# Specify path via: cmake .. -D2PhaseSolver_DIR=/path/to/install/lib/cmake/2PhaseSolver
#find_package(2PhaseSolver REQUIRED)

# Option 3: Manual setup (if find_package doesn't work)
set(2PhaseSolver_INCLUDE_DIR "/path/to/install/include")
set(2PhaseSolver_LIBRARY "/path/to/install/lib/lib2PhaseSolver.a")
 
add_library(2PhaseSolver::2PhaseSolver STATIC IMPORTED)
set_target_properties(2PhaseSolver::2PhaseSolver PROPERTIES
    IMPORTED_LOCATION "${2PhaseSolver_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${2PhaseSolver_INCLUDE_DIR}"
)

# ============================================
# Your executable
# ============================================
add_executable(my_simulation main.cpp)

target_link_libraries(my_simulation PRIVATE 2PhaseSolver::2PhaseSolver)

# Optional: Add your own compile flags
target_compile_options(my_simulation PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra>
)
