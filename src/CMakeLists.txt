################################################################################
#
# \file      src/CMakeLists.txt
# \copyright 2026-     Triad National Security, LLC.
#            All rights reserved. See the LICENSE file for details.
# \brief     Build InciterHex
#
################################################################################

cmake_minimum_required(VERSION 3.1)

project(QUINOA C CXX)

set(CMAKE_VERBOSE_MAKEFILE 1)

# QuinoaHex cmake modules directory
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../cmake")

# Disallow in-source builds
include(DisallowInSourceBuilds)
disallow_in_source_builds()

# Set version number: major.minor
set(MAJOR_VER 0)
set(MINOR_VER 1)

# Sets CMAKE_INSTALL_{BIN,LIB}DIR needed for multilib support
include(GNUInstallDirs)

# Set CMAKE_BUILD_TYPE
include(BuildType)

# Set BUILD_SHARED_LIBS
set(BUILD_SHARED_LIBS ON CACHE BOOL "Build shared libraries. Possible value: ON")
message(STATUS "BUILD_SHARED_LIBS: ${BUILD_SHARED_LIBS}")

# Determine number of CPUs available
if (DEFINED ENV{SLURM_NPROCS})
  set(PROCESSOR_COUNT $ENV{SLURM_NPROCS})
elseif (DEFINED PROCESSOR_COUNT)
  # use the specified number of CPUs
else()
  include(ProcessorCount)
  ProcessorCount(PROCESSOR_COUNT)
  if(PROCESSOR_COUNT EQUAL 0)     # if ncpus could not be determined, assign 1
    set(PROCESSOR_COUNT "1")
  endif()
endif()
message(STATUS "Found ${PROCESSOR_COUNT} PEs")

# Convert CMAKE_BUILD_TYPE
string(TOUPPER ${CMAKE_BUILD_TYPE} CMAKE_BUILD_TYPE)

# Set build type (will be exported to the source)
set(BUILD_TYPE ${CMAKE_BUILD_TYPE})

# Query target architecture
include(TargetArch)
target_architecture(ARCH)
message(STATUS "Target architecture: ${ARCH}")

# Echo install dir
message(STATUS "CMAKE_INSTALL_PREFIX: " ${CMAKE_INSTALL_PREFIX})

# If not specified on the command-line, set default third-party libraries
# directory based on cmake-supplied compiler ID
if (NOT TPL_DIR)
  string(TOLOWER "${CMAKE_CXX_COMPILER_ID}" COMP)
  set(REL_TPL_DIR ${PROJECT_SOURCE_DIR}/../../quinoa-tpl/install/${COMP}-${ARCH})
  get_filename_component(ABS_TPL_DIR ${REL_TPL_DIR} ABSOLUTE)
  set(TPL_DIR ${ABS_TPL_DIR} CACHE STRING "Third-party libraries directory.")
endif()

if (EXISTS ${TPL_DIR}/include)
  set(TPL_INCLUDE_DIR ${TPL_DIR}/include)
endif()
message(STATUS "Third-party library dir: " ${TPL_DIR})

# Detect compiler version
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR
    CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  include(DetectCompilerVersion)
endif()

# Save contents of license file and copyright info in cmake variables
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/../LICENSE" LICENSE)
string(REGEX REPLACE "All rights reserved\.*" "All rights reserved. See --license for details." COPYRIGHT "${LICENSE}")
string(REGEX REPLACE ";" "\\\\n" COPYRIGHT "${COPYRIGHT}")
string(REGEX REPLACE ";" "\\\\n" LICENSE "${LICENSE}")
string(APPEND LICENSE "\\n\\nFor third-party licenses, see https://quinoacomputing.org/licenses.html")

# Include third-party libraries configuration
include(TPLsQHex)

# Find LAPACK (and BLAS implicitly)
set(lapack "lapack")
find_package(LAPACKE)
if(LAPACKE_FOUND)
  set(lapack "")
endif()
message(STATUS "LAPACK found: " ${LAPACKE_LIBRARIES})

# Find CBLAS
set(cblas "cblas")
find_package(CBLAS)
if(CBLAS_FOUND)
  set(cblas "")
endif()
message(STATUS "CBLAS found: " ${CBLAS_LIBRARIES})

# Set the requirement for the C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
message(STATUS "Required language standard: C++${CMAKE_CXX_STANDARD}")

# Get git revision
include(GetGitRevisionDescription)
git_describe(GIT_SHA1 --tags)
git_rev_parse(GIT_SHA1_ONLY)
message(STATUS "git sha1: ${GIT_SHA1}")

# Macro to add C++ compiler flags
macro (add_compiler_flag flag)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${flag}")
endmacro (add_compiler_flag)

# Macro to add C compiler flags
macro (add_c_compiler_flag flag)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${flag}")
endmacro (add_c_compiler_flag)

# Compiler-specific settings
if ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")  # clang-specific settings

  # Include function that allows to set standard C++ library
  include(libstdcxx)

  # Offer switch between libc++ and libstdc++, using libc++ as default
  if (LIBCXX_FOUND)
    set_libstdcpp_vs_libcpp(CMAKE_CXX_FLAGS "libc++")
  endif()

  # Compiler flags for clang
  add_compiler_flag("-fcolor-diagnostics")

  add_compiler_flag("-Weverything")
  add_compiler_flag("-Wno-c++98-compat")
  add_compiler_flag("-Wno-c++98-compat-pedantic")
  add_compiler_flag("-Wno-padded")
  add_compiler_flag("-Wno-exit-time-destructors")
  add_compiler_flag("-Wno-global-constructors")
  add_compiler_flag("-Wno-weak-vtables")
  add_compiler_flag("-Wno-unknown-pragmas")
  add_compiler_flag("-Wno-unknown-warning-option")
  add_compiler_flag("-Wno-unused-command-line-argument")
  add_compiler_flag("-Wno-disabled-macro-expansion")
  add_compiler_flag("-Wno-reserved-id-macro")
  add_compiler_flag("-Wno-unknown-warning-option")
  add_compiler_flag("-Wno-unknown-pragmas")
  add_compiler_flag("-Wno-source-uses-openmp")
  add_compiler_flag("-Wno-reserved-identifier")

  # Linker flags for clang
  set(CMAKE_SHARED_LIBRARY_LINK_CXX_FLAGS)      # clear link flags
  set(CMAKE_EXE_LINKER_FLAGS
    "${CMAKE_EXE_LINKER_FLAGS} -Wno-missing-prototypes -Wno-unused-parameter")

  # Using clang on mac in release mode, use -O1, otherwise we get a runtime
  # error: auxlhs_complete() not found referenced by libquinoa_inciter.dylib
  if(CMAKE_SYSTEM_NAME MATCHES "Darwin" AND CMAKE_BUILD_TYPE MATCHES "REL")
    set(CMAKE_CXX_FLAGS_RELEASE "-O1 -DNDEBUG" CACHE STRING
        "CMAKE_CXX_FLAGS_RELEASE: Flags used by the compiler during release builds."
        FORCE)
    set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O1 -g -DNDEBUG" CACHE STRING
        "CMAKE_CXX_FLAGS_RELWITHDEBINFO: Flags used by the compiler during release builds with debug info."
        FORCE)
  endif()

elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")  # gcc-specific settings

  # Gnu will use libstdc++ by default. We do not offer libc++.

  # Compiler flags for gcc
  add_compiler_flag("-fdiagnostics-color")

  add_compiler_flag("-Wall")
  add_compiler_flag("-Wextra")
  add_compiler_flag("-Wcast-align")
  add_compiler_flag("-Wcast-qual")
  add_compiler_flag("-Wdisabled-optimization")
  add_compiler_flag("-Wfloat-equal")
  add_compiler_flag("-Wformat=2")
  add_compiler_flag("-Wformat-nonliteral")
  add_compiler_flag("-Wformat-security")
  add_compiler_flag("-Wformat-y2k")
  add_compiler_flag("-Wimport")
  add_compiler_flag("-Winit-self")
  add_compiler_flag("-Winvalid-pch")
  add_compiler_flag("-Wmissing-field-initializers")
  add_compiler_flag("-Wmissing-format-attribute")
  add_compiler_flag("-Wmissing-noreturn")
  add_compiler_flag("-Wpacked")
  add_compiler_flag("-Wpointer-arith")
  add_compiler_flag("-Wredundant-decls")
  add_compiler_flag("-Wshadow")
  add_compiler_flag("-Wstack-protector")
  add_compiler_flag("-Wstrict-aliasing=2")
  add_compiler_flag("-Wunreachable-code")
  add_compiler_flag("-Wunused")
  add_compiler_flag("-Wunused-parameter")
  add_compiler_flag("-Wvariadic-macros")
  add_compiler_flag("-Wwrite-strings")
  add_compiler_flag("-Wno-sign-compare")
  add_compiler_flag("-Wno-unused-function")
  add_compiler_flag("-Wno-stack-protector")
  add_compiler_flag("-Wno-expansion-to-defined")
  add_compiler_flag("-Wno-int-in-bool-context")
  add_compiler_flag("-Wno-cast-function-type")
  add_compiler_flag("-Wno-format-overflow")
  add_compiler_flag("-Wno-pragmas")
  add_compiler_flag("-Wno-unknown-pragmas")
  add_compiler_flag("-Wno-class-memaccess")

  # For vectorization:
  #add_compiler_flag("-march=native")
  #add_compiler_flag("-ftree-vectorize")
  #add_compiler_flag("-fopenmp-simd")
  #add_compiler_flag("-Wopenmp-simd")
  #add_compiler_flag("-ftree-vectorizer-verbose=5")
  #add_compiler_flag("-fopt-info-vec-missed")

  # Linker flags for gcc
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -Wno-unused-parameter")

else()

  message(WARNING "Compiler '${CMAKE_CXX_COMPILER_ID}' could not be identified.")

endif()

# Defaults for runner, used to run regression tests
set(RUNNER_REQUIRED false)
set(RUNNER "${CHARM_RUN}" CACHE STRING
    "Parallel/serial job runner, used to run regression tests")
set(RUNNER_NCPUS_ARG "+p" CACHE STRING
    "The argument used to specify the number of PEs for the runner")
set(RUNNER_ARGS "" CACHE STRING
    "Arguments to pass to the parallel/serial job runner, e.g., to mpirun.")
set(POSTFIX_RUNNER_ARGS "" CACHE STRING
    "Arguments to pass to the parallel/serial job runner at the end of the command line.")

# Host-, and/or architecture-specifc runner configuration
if (DEFINED ENV{NERSC_HOST})

  set(RUNNER "srun")
  set(RUNNER_NCPUS_ARG "-n")
  set(RUNNER_REQUIRED true)

elseif(DEFINED ENV{CRAY_PRGENVPGI} OR
       DEFINED ENV{CRAY_PRGENVGNU} OR
       DEFINED ENV{CRAY_PRGENVCRAY} OR
       DEFINED ENV{CRAY_PRGENVINTEL})

  set(RUNNER_ARGS "")

endif()

# Echo runner configuration
message(STATUS "Parallel/serial job runner required: ${RUNNER_REQUIRED}")
message(STATUS "Parallel/serial job runner: ${RUNNER}")
message(STATUS "Parallel job runner ncpus arg: ${RUNNER_NCPUS_ARG}")
message(STATUS "Parallel/serial job runner args: ${RUNNER_ARGS}")
message(STATUS "Parallel/serial job runner postfix args: ${POSTFIX_RUNNER_ARGS}")

# Query build hostname
site_name(HOSTNAME)

# Grab current date to stick into the executables (footer)
execute_process(COMMAND "date" OUTPUT_VARIABLE BUILD_DATE)
string(REGEX REPLACE "[\r\n]" "" BUILD_DATE "${BUILD_DATE}")

# Set compilers
set(COMPILER ${CMAKE_CXX_COMPILER})
set(MPI_COMPILER ${CMAKE_CXX_COMPILER})

# Mac OS X specifics
if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")

  # On Mac OS X, set RPATH
  set(CMAKE_MACOSX_RPATH ON)

  # On Mac OS X, do not to resolve symbols when creating a shared library and
  # only resolve the symbols when linking executables. This behavior is
  # consistent with gcc, intel, and clang on linux.
  set(CMAKE_SHARED_LINKER_FLAGS
      "${CMAKE_SHARED_LINKER_FLAGS} -undefined dynamic_lookup")

  # On Mac OS X, due to changes in SnowLeopard (darwin10) linker changes, we add
  # "-no_compact_unwind" to the link line. This tells the linker to not produce
  # compact unwind information from the dwarf unwind info in .o files. Then at
  # runtime the darwin unwinder will fallback and use the slow dwarf unwind
  # info.
  set(CMAKE_EXE_LINKER_FLAGS
      "${CMAKE_EXE_LINKER_FLAGS} -Wl,-no_compact_unwind" )

endif()

# Decide if the Exception class will write to std::cerr.
if (NOT EXCEPTIONS_WRITE_TO_CERR)     # set default if not set
  set(EXCEPTIONS_WRITE_TO_CERR true CACHE BOOL "Exceptions write std::cerr.")
endif()
message(STATUS "Exceptions write to cerr: ${EXCEPTIONS_WRITE_TO_CERR}")

# Configure data layout for mesh field data
set(FIELD_DATA_LAYOUT_AS_FIELD_MAJOR on)

# Configure cmake variables to pass to the build
configure_file( "${PROJECT_SOURCE_DIR}/Main/QuinoaConfig.hpp.in"
                "${PROJECT_BINARY_DIR}/Main/QuinoaConfig.hpp" )
configure_file( "${PROJECT_SOURCE_DIR}/Main/QuinoaBuildConfig.hpp.in"
                "${PROJECT_BINARY_DIR}/Main/QuinoaBuildConfig.hpp" )
configure_file( "${PROJECT_SOURCE_DIR}/Main/QuinoaConfig.cpp.in"
                "${PROJECT_BINARY_DIR}/Main/QuinoaConfig.cpp" ESCAPE_QUOTES)

# Remove build hostname from cmake cache
unset(HOSTNAME CACHE)

### Set RPATH so that shared libs paths stay in the binary after install ###
# Don't skip the full RPATH for the build tree
set(CMAKE_SKIP_BUILD_RPATH false)

# When building, don't use the install RPATH
# (use later on when installing)
set(CMAKE_BUILD_WITH_INSTALL_RPATH false)

# Add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH true)

# the RPATH to be used when installing, but only if it's not a system directory
list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES
     "${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}" isSystemDir)
if("${isSystemDir}" STREQUAL "-1")
   set(CMAKE_INSTALL_RPATH
     "${CMAKE_INSTALL_RPATH};${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}")
endif("${isSystemDir}" STREQUAL "-1")

# Components
add_subdirectory(Base)
add_subdirectory(Control)
add_subdirectory(PDE)
add_subdirectory(InciterHex)
add_subdirectory(Main)
