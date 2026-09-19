project(Base CXX)

add_library(Base
            Exception.cpp
            Timer.cpp
            Writer.cpp
            PrintUtil.cpp
)

target_include_directories(Base PUBLIC
                           ${QUINOA_SOURCE_DIR}
                           ${QUINOA_SOURCE_DIR}/Base
                           ${QUINOA_SOURCE_DIR}/Control
                           ${PROJECT_BINARY_DIR}/../Main
                           ${BACKWARD_INCLUDE_DIRS}
                           ${BRIGAND_INCLUDE_DIRS}
                           ${CBLAS_INCLUDE_DIRS})

target_link_libraries(Base PUBLIC
                      ${BACKWARD_LIBRARIES}
                      ${CBLAS_LIBRARIES}
                      ${LAPACKE_LIBRARIES})

target_compile_definitions(Base PUBLIC QUINOA_DISABLE_CHARM)

set_target_properties(Base PROPERTIES LIBRARY_OUTPUT_NAME quinoa_base)

INSTALL(TARGETS Base
       RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Runtime
       LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime
       ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Development
)
