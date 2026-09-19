project(inciterhex CXX)

### InciterHex executables build configuration ##################################

add_library(Config ${PROJECT_BINARY_DIR}/QuinoaConfig.cpp)

set_target_properties(Config PROPERTIES LIBRARY_OUTPUT_NAME quinoa_config)

target_include_directories(Config PUBLIC
                           ${QUINOA_SOURCE_DIR}
                           ${QUINOA_SOURCE_DIR}/Base
                           ${QUINOA_SOURCE_DIR}/Control
                           ${PROJECT_BINARY_DIR}/../Main)

INSTALL(TARGETS Config
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Development)

### InciterHex executable ########################################################

# inciterhex is a plain executable, not a Charm++ module: link it with the
# regular compiler instead of the charmc wrapper set up for the other
# executables in src/Main. This override is scoped to this subdirectory only
# and does not affect the other executables.
set(CMAKE_CXX_LINK_EXECUTABLE
    "<CMAKE_CXX_COMPILER> <FLAGS> <CMAKE_CXX_LINK_FLAGS> <LINK_FLAGS> <OBJECTS> -o <TARGET> <LINK_LIBRARIES>")

add_executable(${INCITERHEX_EXECUTABLE}
               InciterHex.cpp)

# AMReX headers require C++20 (concepts), overriding the project default
set_target_properties(${INCITERHEX_EXECUTABLE} PROPERTIES CXX_STANDARD 20)

target_include_directories(${INCITERHEX_EXECUTABLE} PRIVATE
                           ${AMREX_INCLUDE_DIRS}
                           ${QUINOA_SOURCE_DIR}
                           ${QUINOA_SOURCE_DIR}/Base
                           ${QUINOA_SOURCE_DIR}/Control
                           ${QUINOA_SOURCE_DIR}/InciterHex
                           ${BRIGAND_INCLUDE_DIRS}
                           ${LUA_INCLUDE_DIR}
                           ${SOL2_INCLUDE_DIRS}
                           ${PROJECT_BINARY_DIR}/../Main)

target_compile_definitions(${INCITERHEX_EXECUTABLE} PRIVATE QUINOA_DISABLE_CHARM)

target_link_libraries(${INCITERHEX_EXECUTABLE}
                      InciterHexControl
                      InciterHex
                      Config
                      ${AMREX_LIBRARIES}
                      ${LUA_LIBRARIES})

install(TARGETS ${INCITERHEX_EXECUTABLE}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime)

message(STATUS "Executable '${INCITERHEX_EXECUTABLE}' configured")
