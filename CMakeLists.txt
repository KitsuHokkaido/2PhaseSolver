cmake_minimum_required(VERSION 3.16)
project(solver VERSION 1.0 LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)

set(SOURCES 
  src/mesh.cpp
  src/solver.cpp 
  src/cell.cpp
)

add_executable(solver ${SOURCES} src/main.cpp)
