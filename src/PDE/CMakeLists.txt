project(PDE CXX)

add_library(PDE
            PDE.cpp
            EOS/EOS.cpp
            EOS/StiffenedGas.cpp
            EOS/JWL.cpp
            EOS/LinearMieGruneisen.cpp
            EOS/WilkinsAluminum.cpp
            EOS/GodunovRomenski.cpp)

# AMReX headers require C++20 (concepts), overriding the project default
set_target_properties(PDE PROPERTIES CXX_STANDARD 20)

target_include_directories(PDE PUBLIC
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
                           ${CBLAS_INCLUDE_DIRS}
                           ${PROJECT_BINARY_DIR}/../Main)

target_link_libraries(PDE PUBLIC
                      ${CBLAS_LIBRARIES}
                      ${LAPACKE_LIBRARIES})

target_compile_definitions(PDE PUBLIC QUINOA_DISABLE_CHARM)

set_target_properties(PDE PROPERTIES
                      LIBRARY_OUTPUT_NAME quinoa_pde)

INSTALL(TARGETS PDE
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Development)
