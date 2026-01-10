set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(one_phase one_phase_convection.cpp)
target_link_libraries(one_phase PRIVATE 2PhaseSolver::2PhaseSolver)

add_executable(two_phase two_phase_pure_diffusion.cpp)
target_link_libraries(two_phase PRIVATE 2PhaseSolver::2PhaseSolver)


