cmake_minimum_required(VERSION 3.20)
project(relativity_sim VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(relativity_core INTERFACE)
target_include_directories(relativity_core INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_compile_features(relativity_core INTERFACE cxx_std_20)

find_package(Eigen3 QUIET CONFIG)
if(Eigen3_FOUND)
    target_link_libraries(relativity_core INTERFACE Eigen3::Eigen)
    target_compile_definitions(relativity_core INTERFACE REL_HAS_EIGEN3=1)
endif()

find_package(GSL QUIET)
if(GSL_FOUND)
    target_link_libraries(relativity_core INTERFACE GSL::gsl GSL::gslcblas)
    target_compile_definitions(relativity_core INTERFACE REL_HAS_GSL=1)
endif()

enable_testing()
add_executable(test_cpp_relativity tests/test_cpp_relativity.cpp)
target_link_libraries(test_cpp_relativity PRIVATE relativity_core)
add_test(NAME cpp_relativity_suite COMMAND test_cpp_relativity)
