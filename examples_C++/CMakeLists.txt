# The examples. Every .cpp of this folder is one: a new one needs no entry here

file(GLOB MOLE_EXAMPLES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

foreach(MOLE_SOURCE IN LISTS MOLE_EXAMPLES)
  get_filename_component(MOLE_NAME "${MOLE_SOURCE}" NAME_WE)
  add_executable(${MOLE_NAME} "${MOLE_SOURCE}")
  target_link_libraries(${MOLE_NAME} PRIVATE MOLE::mole)
endforeach()
