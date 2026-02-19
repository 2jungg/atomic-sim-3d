cmake_minimum_required(VERSION 3.20)
project(atomic_sim_3d LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)

# Raylib (builds its own GLFW on desktop)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_GAMES OFF CACHE BOOL "" FORCE)
set(RAYLIB_FORCE_INTERNAL_GLFW ON CACHE BOOL "" FORCE)
FetchContent_Declare(
  raylib
  GIT_REPOSITORY https://github.com/raysan5/raylib.git
  GIT_TAG 5.0
)
FetchContent_MakeAvailable(raylib)

add_executable(atomic-sim-3d
  src/main.cpp
  src/md_sim.cpp
)

add_executable(atomic-reaction-demo
  src/reaction_demo.cpp
)

target_include_directories(atomic-sim-3d PRIVATE src)
target_include_directories(atomic-reaction-demo PRIVATE src)

target_link_libraries(atomic-sim-3d PRIVATE raylib)
target_link_libraries(atomic-reaction-demo PRIVATE raylib)

# Linux: link extras if needed
if(UNIX AND NOT APPLE)
  target_link_libraries(atomic-sim-3d PRIVATE m pthread dl)
  target_link_libraries(atomic-reaction-demo PRIVATE m pthread dl)
endif()
