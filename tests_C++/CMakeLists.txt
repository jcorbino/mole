# The tests. Every test*.cpp of this folder is one: a new one needs no entry
# here. They are run with ctest

file(GLOB MOLE_TESTS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/test*.cpp")
list(SORT MOLE_TESTS COMPARE NATURAL)

foreach(MOLE_SOURCE IN LISTS MOLE_TESTS)
  get_filename_component(MOLE_NAME "${MOLE_SOURCE}" NAME_WE)
  add_executable(${MOLE_NAME} "${MOLE_SOURCE}")
  target_link_libraries(${MOLE_NAME} PRIVATE MOLE::mole)
  add_test(NAME ${MOLE_NAME} COMMAND ${MOLE_NAME})
endforeach()
