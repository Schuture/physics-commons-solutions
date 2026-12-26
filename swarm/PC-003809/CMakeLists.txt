cmake_minimum_required(VERSION 3.10)
project(PC003809_SEVN_Driver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

find_package(OpenMP REQUIRED)
find_package(SEVN REQUIRED)

add_executable(sevn_pop_driver sevn_pop_driver.cpp)
target_link_libraries(sevn_pop_driver PRIVATE SEVNLIBS::sevn_lib_static OpenMP::OpenMP_CXX)
