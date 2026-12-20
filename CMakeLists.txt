cmake_minimum_required(VERSION 3.16)
project(rocketsim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_compile_options(-Wall -Wextra -Wpedantic)

add_library(rocketsim_headers INTERFACE)
target_include_directories(rocketsim_headers INTERFACE include)

# Main program
add_executable(rocketsim src/main.cpp)
target_link_libraries(rocketsim PRIVATE rocketsim_headers)

# Tests
enable_testing()
add_executable(test_math tests/test_math.cpp)
target_link_libraries(test_math PRIVATE rocketsim_headers)
add_test(NAME math COMMAND test_math)

add_executable(test_dynamics tests/test_dynamics.cpp)
target_link_libraries(test_dynamics PRIVATE rocketsim_headers)
add_test(NAME dynamics COMMAND test_dynamics)

add_executable(test_flight tests/test_flight.cpp)
target_link_libraries(test_flight PRIVATE rocketsim_headers)
add_test(NAME flight COMMAND test_flight)

add_executable(test_estimation tests/test_estimation.cpp)
target_link_libraries(test_estimation PRIVATE rocketsim_headers)
add_test(NAME estimation COMMAND test_estimation)

add_executable(montecarlo src/montecarlo.cpp)
target_link_libraries(montecarlo PRIVATE rocketsim_headers)

add_executable(test_monte_carlo tests/test_monte_carlo.cpp)
target_link_libraries(test_monte_carlo PRIVATE rocketsim_headers)
add_test(NAME monte_carlo COMMAND test_monte_carlo)
