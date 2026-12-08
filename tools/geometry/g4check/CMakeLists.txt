cmake_minimum_required(VERSION 3.16)
project(megiddo_g4check CXX)

find_package(Geant4 11.4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

# reuse the config reader of the simulation (sim/)
set(FULLCHAIN ${PROJECT_SOURCE_DIR}/../../../sim CACHE PATH "simulation directory")
add_executable(g4check g4check.cc ${FULLCHAIN}/src/Config.cc)
target_include_directories(g4check PRIVATE ${FULLCHAIN}/include)
target_compile_features(g4check PRIVATE cxx_std_17)
target_link_libraries(g4check ${Geant4_LIBRARIES})
configure_file(${PROJECT_SOURCE_DIR}/vis.mac ${PROJECT_BINARY_DIR}/vis.mac COPYONLY)
