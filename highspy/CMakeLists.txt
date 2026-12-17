# CMakeLists.txt for highspy wheel
# Builds python bindings for HiGHS library
#
# We use static linking for easier distribution, but using a shared library can simplify 
# debugging and development, i.e., can simply update libhighs without rebuilding the wheel. 
# NOTE: HiGHS library can statically link to highs_extras if built with BUILD_SHARED_EXTRAS_LIB=OFF
cmake_minimum_required(VERSION 3.15...3.27)

project(_core LANGUAGES CXX)

# Find Python 3
find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
find_package(pybind11 CONFIG)

# libhighs is configured before this directory is added, so whether it is linked
# statically is decided by BUILD_SHARED_LIBS in the top-level CMakeLists.txt
set(BUILD_SHARED_EXTRAS_LIB ON)
set(BUILD_CXX ON)
set(BUILD_TESTING OFF)
set(BUILD_SAMPLES OFF)
set(BUILD_EXAMPLES OFF)
set(BUILD_CXX_EXE OFF)

# build highs library with output into build/highs directory
# add_subdirectory(
#     "${CMAKE_CURRENT_LIST_DIR}/../"
#     "${CMAKE_CURRENT_BINARY_DIR}/highs")

python_add_library(_core MODULE highs_bindings.cpp WITH_SOABI)
target_link_libraries(_core PRIVATE pybind11::headers highs ${CMAKE_DL_LIBS})

if (APPLE)
  set_target_properties(_core PROPERTIES INSTALL_RPATH "@loader_path")
else()
  set_target_properties(_core PROPERTIES INSTALL_RPATH "$ORIGIN")
endif()

set_target_properties(_core PROPERTIES
    BUILD_WITH_INSTALL_RPATH TRUE
)

target_compile_definitions(_core PRIVATE VERSION_INFO=${PROJECT_VERSION})

# Hidden visibility still leaves weak std:: template instantiations over HiGHS
# types exported, so with HiGHS linked statically export only the entry point
if (NOT BUILD_SHARED_LIBS)
  if (APPLE)
    target_link_options(_core PRIVATE "LINKER:-exported_symbol,_PyInit__core")
  elseif (UNIX)
    set(_core_map "${CMAKE_CURRENT_BINARY_DIR}/_core.map")
    file(WRITE "${_core_map}" "{ global: PyInit__core; local: *; };\n")
    target_link_options(_core PRIVATE "LINKER:--version-script=${_core_map}")
  endif()
endif()


target_include_directories(_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/../highs>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/../extern>)

if(MSVC)
  target_compile_options(_core PRIVATE "/bigobj")
endif()

if (NOT MSVC)
  target_compile_options(_core PRIVATE "-ftemplate-depth=2048")
endif()

if(CUPDLP_GPU)
  target_link_libraries(_core PRIVATE cudalin ${CUDA_LIBRARY})
endif()

# The install directory is the output (wheel) directory
install(TARGETS _core
        RUNTIME DESTINATION highspy
        LIBRARY DESTINATION highspy
        COMPONENT python)

if (CUPDLP_GPU)
  # Use install(FILES) to avoid CMake 4.x cross-directory install(TARGETS)
  # restrictions (silently ignored for targets owned by other directories).
  if (WIN32)
    install(FILES $<TARGET_FILE:highs>
            DESTINATION highspy
            COMPONENT python)
  else()
    install(FILES $<TARGET_FILE:highs>
            DESTINATION highspy
            RENAME $<TARGET_SONAME_FILE_NAME:highs>
            COMPONENT python)
    # install(FILES) does not update RPATH (unlike install(TARGETS)).
    # Without this, the embedded build-tree RPATH prevents libhighs from
    # finding libcudalin at $ORIGIN after installation.
    install(CODE "
      file(RPATH_SET
        FILE \"\${CMAKE_INSTALL_PREFIX}/highspy/$<TARGET_SONAME_FILE_NAME:highs>\"
        NEW_RPATH \"\$ORIGIN\")
    " COMPONENT python)
  endif()
  if (NOT HIGHS_GPU_LIB)
    install(FILES $<TARGET_FILE:cudalin>
            DESTINATION highspy
            COMPONENT python)
  endif()
else()
  install(TARGETS highs
          RUNTIME DESTINATION highspy
          LIBRARY DESTINATION highspy
          NAMELINK_SKIP
          COMPONENT python)
endif()
