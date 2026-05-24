set(SOURCES 
  core/mesh.cpp
  core/solver.cpp 
  core/cell.cpp
  core/io.cpp
)

set(PUBLIC_HEADERS 
  Core.hpp
)

set(CORE_HEADERS
  core/solver.hpp 
  core/grid.hpp 
  core/cell.hpp
  core/mesh.hpp
  core/vec.hpp
  core/io.hpp
)

add_library(2PhaseSolver ${SOURCES})

add_library(2PhaseSolver::2PhaseSolver ALIAS 2PhaseSolver)

target_include_directories(2PhaseSolver
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
        $<INSTALL_INTERFACE:include>
)


target_compile_options(2PhaseSolver PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra -Wpedantic -O3 -march=native -fno-omit-frame-pointer>
    $<$<CXX_COMPILER_ID:MSVC>:/W4>
)

include(GNUInstallDirs)

install(TARGETS 2PhaseSolver
        EXPORT 2PhaseSolverTargets
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})

install(FILES ${PUBLIC_HEADERS}
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/2PhaseSolver)

install(FILES ${CORE_HEADERS}
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/2PhaseSolver/core)

install(EXPORT 2PhaseSolverTargets
        FILE 2PhaseSolverTargets.cmake
        NAMESPACE 2PhaseSolver::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/2PhaseSolver)
