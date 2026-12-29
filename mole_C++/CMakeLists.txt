# The library. Every .cpp and .h of this folder belongs to it: a new one needs
# no entry here

file(GLOB MOLE_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
file(GLOB MOLE_HEADERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.h")

add_library(mole ${MOLE_SOURCES})
add_library(MOLE::mole ALIAS mole)

set_target_properties(mole PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION})

# The recent versions of Armadillo need C++14
target_compile_features(mole PUBLIC cxx_std_14)

target_include_directories(mole PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/mole>")

target_link_libraries(mole PUBLIC MOLE::Armadillo)
if(OpenMP_CXX_FOUND)
  target_link_libraries(mole PUBLIC OpenMP::OpenMP_CXX)
endif()

# The operators check their arguments with assertions, and an optimized build
# would leave them out: keep them, as the Makefiles do
target_compile_options(mole PRIVATE
  "$<IF:$<CXX_COMPILER_ID:MSVC>,/UNDEBUG,-UNDEBUG>")

if(MOLE_EIGEN)
  target_compile_definitions(mole PUBLIC EIGEN)
  # utils.cpp includes <eigen3/Eigen/SparseLU>, so it needs the folder that
  # holds eigen3: one above the folder that Eigen's own target gives
  get_target_property(MOLE_EIGEN_DIRS Eigen3::Eigen
    INTERFACE_INCLUDE_DIRECTORIES)
  foreach(MOLE_DIR IN LISTS MOLE_EIGEN_DIRS)
    get_filename_component(MOLE_DIR "${MOLE_DIR}" DIRECTORY)
    target_include_directories(mole SYSTEM PRIVATE "${MOLE_DIR}")
  endforeach()
endif()

if(MOLE_INSTALL)
  include(CMakePackageConfigHelpers)
  set(MOLE_CMAKE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/MOLE")

  install(TARGETS mole EXPORT MOLETargets)
  install(FILES ${MOLE_HEADERS}
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/mole")

  # What find_package(MOLE) reads in another project
  install(EXPORT MOLETargets NAMESPACE MOLE:: DESTINATION "${MOLE_CMAKE_DIR}")
  configure_package_config_file(
    "${PROJECT_SOURCE_DIR}/cmake/MOLEConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/MOLEConfig.cmake"
    INSTALL_DESTINATION "${MOLE_CMAKE_DIR}")
  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/MOLEConfigVersion.cmake"
    COMPATIBILITY SameMajorVersion)
  install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/MOLEConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/MOLEConfigVersion.cmake"
    DESTINATION "${MOLE_CMAKE_DIR}")
endif()
