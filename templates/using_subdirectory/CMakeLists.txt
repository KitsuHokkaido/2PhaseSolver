cmake_minimum_required(VERSION 3.15)
project(MySimulation LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ============================================
# Option 1: 2PhaseSolver as git submodule
# ============================================
# Run first: git submodule add https://github.com/your/2PhaseSolver deps/2PhaseSolver
add_subdirectory(deps/2PhaseSolver)

# ============================================
# Option 2: 2PhaseSolver copied locally
# ============================================
# Just copy the 2PhaseSolver directory here and use:
# add_subdirectory(deps/2PhaseSolver)

# ============================================
# Your executable
# ============================================
add_executable(my_simulation main.cpp)

target_link_libraries(my_simulation PRIVATE 2PhaseSolver::2PhaseSolver)

# Optional: Add your own compile flags
target_compile_options(my_simulation PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra>
)
