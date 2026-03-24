cmake_minimum_required(VERSION 3.20)

project(ailette LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(ailette.x ailette.cpp)

# Prefer system Eigen3 if available; allow manual override.
set(EIGEN3_INCLUDE_DIR "" CACHE PATH "Path to Eigen3 headers")
find_package(Eigen3 QUIET NO_MODULE)

if(Eigen3_FOUND)
  target_link_libraries(ailette.x PRIVATE Eigen3::Eigen)
elseif(EIGEN3_INCLUDE_DIR)
  target_include_directories(ailette.x PRIVATE ${EIGEN3_INCLUDE_DIR})
else()
  target_include_directories(ailette.x PRIVATE /opt/homebrew/Cellar/eigen/5.0.1/include/eigen3)
endif()
