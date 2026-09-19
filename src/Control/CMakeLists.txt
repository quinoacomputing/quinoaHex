project(InciterHexControl CXX)

add_library(InciterHexControl
            ${QUINOA_SOURCE_DIR}/Base/PrintUtil.cpp
            ${QUINOA_SOURCE_DIR}/Base/Exception.cpp
            ${QUINOA_SOURCE_DIR}/Base/Writer.cpp
            InciterHex/InputDeck/LuaParser.cpp
            InciterHex/CmdLine/Parser.cpp)

target_include_directories(InciterHexControl PUBLIC
                           ${QUINOA_SOURCE_DIR}
                           ${QUINOA_SOURCE_DIR}/Base
                           ${QUINOA_SOURCE_DIR}/Control
                           ${QUINOA_SOURCE_DIR}/IO
                           ${BRIGAND_INCLUDE_DIRS}
                           ${LUA_INCLUDE_DIR}
                           ${SOL2_INCLUDE_DIRS}
                           ${PROJECT_BINARY_DIR}/../Main)

target_link_libraries(InciterHexControl PUBLIC
                      ${BACKWARD_LIBRARIES}
                      ${CBLAS_LIBRARIES}
                      ${LAPACKE_LIBRARIES})

target_compile_definitions(InciterHexControl PUBLIC QUINOA_DISABLE_CHARM)

set_target_properties(InciterHexControl PROPERTIES
                      LIBRARY_OUTPUT_NAME quinoa_inciterhexcontrol)

INSTALL(TARGETS InciterHexControl
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Development)
