project(InciterHex CXX)

add_library(InciterHex
            TransporterHex.cpp
            DGIMEX.cpp
            HexScheme.cpp
            ${QUINOA_SOURCE_DIR}/Base/Timer.cpp
            ${QUINOA_SOURCE_DIR}/IO/DiagWriter.cpp
            ${QUINOA_SOURCE_DIR}/IO/FieldWriter.cpp)

# AMReX headers require C++20 (concepts), overriding the project default
set_target_properties(InciterHex PROPERTIES CXX_STANDARD 20)

target_include_directories(InciterHex PUBLIC
                           ${AMREX_INCLUDE_DIRS}
                           ${QUINOA_SOURCE_DIR}
                           ${QUINOA_SOURCE_DIR}/Base
                           ${QUINOA_SOURCE_DIR}/Control
                           ${QUINOA_SOURCE_DIR}/InciterHex
                           ${QUINOA_SOURCE_DIR}/PDE
                           ${QUINOA_SOURCE_DIR}/IO
                           ${BRIGAND_INCLUDE_DIRS}
                           ${LUA_INCLUDE_DIR}
                           ${SOL2_INCLUDE_DIRS}
                           ${PROJECT_BINARY_DIR}/../Main)

target_compile_definitions(InciterHex PUBLIC QUINOA_DISABLE_CHARM)

target_link_libraries(InciterHex PUBLIC PDE)

set_target_properties(InciterHex PROPERTIES
                      LIBRARY_OUTPUT_NAME quinoa_inciterhex)

INSTALL(TARGETS InciterHex
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Development)
