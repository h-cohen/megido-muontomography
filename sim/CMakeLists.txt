cmake_minimum_required(VERSION 3.16)
project(megiddo_muography CXX)

find_package(Geant4 11.4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(megiddo_sim megiddo_sim.cc ${sources})
target_include_directories(megiddo_sim PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_compile_features(megiddo_sim PRIVATE cxx_std_17)
target_link_libraries(megiddo_sim ${Geant4_LIBRARIES})

foreach(m production.mac vis.mac)
  configure_file(${PROJECT_SOURCE_DIR}/macros/${m} ${PROJECT_BINARY_DIR}/${m} COPYONLY)
endforeach()
