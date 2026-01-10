cmake_minimum_required(VERSION 3.15)
project(2PhaseSolver VERSION 1.0.0 LANGUAGES CXX C)

option(BUILD_SHARED_LIBS "Build static libraries" OFF)
option(BUILD_EXAMPLES "Build examples" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_subdirectory(2PhaseSolver)

if(BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()
