# The top-level CMake file is there to bring all modules into scope. That
# means, adding the subdirectories for all CMake projects in this tree, and
# finding external libraries and turning them into imported targets.

# Require CMake 3.15+ (matching scikit-build-core) Use new versions of all
# policies up to CMake 3.27
cmake_minimum_required(VERSION 3.15...3.27)

# set preference for clang compiler and intel compiler over gcc and other compilers
include(Platform/${CMAKE_SYSTEM_NAME}-Determine-C OPTIONAL)
include(Platform/${CMAKE_SYSTEM_NAME}-C OPTIONAL)
set(CMAKE_C_COMPILER_NAMES clang gcc icx cc ${CMAKE_C_COMPILER_NAMES})

include(Platform/${CMAKE_SYSTEM_NAME}-Determine-CXX OPTIONAL)
include(Platform/${CMAKE_SYSTEM_NAME}-CXX OPTIONAL)
set(CMAKE_CXX_COMPILER_NAMES clang++ g++ icpx c++ ${CMAKE_CXX_COMPILER_NAMES})

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

option(HIGHS_VCPKG "Vcpkg integration: " OFF)
message(STATUS "HIGHS_VCPKG: ${HIGHS_VCPKG}")
include(vcpkg)
include(set-version)
set_version(VERSION ${CMAKE_CURRENT_SOURCE_DIR})

project(HIGHS VERSION ${VERSION} LANGUAGES CXX C)

set(PROJECT_NAMESPACE highs)
message(STATUS "${PROJECT_NAME} version: ${PROJECT_VERSION}")

# use C++11 standard
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Require out-of-source builds
file(TO_CMAKE_PATH "${PROJECT_BINARY_DIR}/CMakeLists.txt" LOC_PATH)
if(EXISTS "${LOC_PATH}")
  message(FATAL_ERROR "You cannot build in a source directory (or any directory with a CMakeLists.txt file).
    Please make a build subdirectory. Feel free to remove CMakeCache.txt and CMakeFiles.")
endif()
option(FAST_BUILD "Fast build: " ON)

find_program(GIT git)

if((GIT) AND(EXISTS ${PROJECT_SOURCE_DIR}/.git))
    execute_process(
    COMMAND ${GIT} status
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} OUTPUT_QUIET)

    execute_process(
    COMMAND ${GIT} describe --always
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE GITHASH OUTPUT_STRIP_TRAILING_WHITESPACE)
  # string(REGEX REPLACE "^.*-g" "" GITHASH ${GITHASH})
  if(DEFINED HIGHS_BUILD_GITHASH)
    message(STATUS "Ignoring HIGHS_BUILD_GITHASH=${HIGHS_BUILD_GITHASH}: using git describe from ${PROJECT_SOURCE_DIR}/.git")
  endif()
elseif(NOT "${HIGHS_BUILD_GITHASH}" STREQUAL "")
  # Source archives have no .git, so packagers can pass the revision in
  set(GITHASH "${HIGHS_BUILD_GITHASH}")
else()
  set(GITHASH "n/a")
endif()

# message("CMAKE_CXX_COMPILER_ID is ${CMAKE_CXX_COMPILER_ID}")
if (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(STATUS "Compiler is IntelLLVM")
  if (CMAKE_HOST_WIN32 AND CMAKE_VERSION VERSION_LESS "3.23.0")
      message(FATAL_ERROR "Need at least CMake 3.23 for IntelLLVM support of IntelDPCPP package on Windows")
  elseif(CMAKE_VERSION VERSION_LESS "3.23.0")
      message(FATAL_ERROR "CMake 3.20.5 is the minimum recommended for IntelLLVM on Linux")
  endif()

  find_package(IntelSYCL REQUIRED)

  # IntelLLVM defaults to a fast floating-point model that allows
  # reassociation, which breaks the error terms in HighsCDouble.
  if (MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/fp:precise>")
  else()
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:-fp-model=precise>")
  endif()
endif()

# The error terms in HighsCDouble require that double arithmetic is exactly
# IEEE double arithmetic. The third-party code in extern (e.g. OpenBLAS)
# removes these options again.
set(HIGHS_FLOATING_POINT_OPTIONS "")
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # GCC and Clang contract multiplications and additions into fused
  # multiply-adds when the target supports them (e.g. gcc 15 enables FMA by
  # default on some x86-64 platforms). GCC ignores
  # "#pragma STDC FP_CONTRACT OFF", so the flag is required. clang-cl ignores
  # a bare -ffp-contract=off and contracts even under /fp:precise.
  if (CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
    set(HIGHS_FP_CONTRACT_OFF "/clang:-ffp-contract=off")
  else()
    set(HIGHS_FP_CONTRACT_OFF "-ffp-contract=off")
  endif()
  list(APPEND HIGHS_FLOATING_POINT_OPTIONS
       "$<$<COMPILE_LANGUAGE:C,CXX>:${HIGHS_FP_CONTRACT_OFF}>")

  # on 32-bit x86, GCC and Clang use the x87 unit with 80-bit intermediate
  # results by default. SSE2 gives double arithmetic as on x86-64 (and as
  # MSVC uses by default for 32-bit x86).
  if (CMAKE_SIZEOF_VOID_P EQUAL 4 AND
      CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86|i[3-6]86|x86_64|AMD64|amd64)$" AND
      NOT CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
    list(APPEND HIGHS_FLOATING_POINT_OPTIONS
         "$<$<COMPILE_LANGUAGE:C,CXX>:-msse2>"
         "$<$<COMPILE_LANGUAGE:C,CXX>:-mfpmath=sse>")
  endif()

  add_compile_options(${HIGHS_FLOATING_POINT_OPTIONS})
endif()

# MSVC
# set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")

message(STATUS "Git hash: " ${GITHASH})
# By default only build the C++ library.
option(BUILD_CXX "Build C++ library" ON)
message(STATUS "Build C++ library: ${BUILD_CXX}")

option(BUILD_CXX_EXE "Build C++ executable" ON)
message(STATUS "Build C++ executable: ${BUILD_CXX_EXE}")

option(BUILD_TESTING "Build Tests" ON)
option(BUILD_SHARED_EXTRAS_LIB "Build shared extras library" ON)
message(STATUS "Build shared extras library: ${BUILD_SHARED_EXTRAS_LIB}")

option(BUILD_STATIC_EXE "Build static executable" OFF)
if (BUILD_STATIC_EXE)
  set (BUILD_SHARED_EXTRAS_LIB OFF)
endif()

set(HIGHS_SHARED_EXTRAS_LIBRARY ${BUILD_SHARED_EXTRAS_LIB})

option(FORTRAN "Build Fortran interface" OFF)
message(STATUS "Build Fortran: ${FORTRAN}")
option(CSHARP "Build CSharp interface" OFF)
message(STATUS "Build CSharp: ${CSHARP}")

if (FORTRAN OR CSHARP)
  set(BUILD_SHARED_LIBS ON)
endif()

option(HIPO "Build HIPO" OFF)
message(STATUS "Build HIPO: ${HIPO}")

option(HIPO_PYTHON OFF)
if (HIPO_PYTHON)
  set(HIPO ON)
  message(STATUS "Build HIPO in Python: ON, setting HIPO=ON")
endif()

include(CMakeDependentOption)

CMAKE_DEPENDENT_OPTION(ALL_TESTS "Build all tests" OFF "BUILD_TESTING;BUILD_CXX" OFF)
message(STATUS "Build all tests: ${ALL_TESTS}")

option(BUILD_EXTRA_UNIT_TESTS "Build extra unit tests" OFF)
if (BUILD_EXTRA_UNIT_TESTS)
  message(STATUS "Build extra unit tests: ON")
endif()

CMAKE_DEPENDENT_OPTION(BUILD_EXTRA_UNIT_ONLY "Build extra unit tests ONLY" OFF "BUILD_EXTRA_UNIT_TESTS" OFF)
if (BUILD_EXTRA_UNIT_ONLY)
  message(STATUS "Build only extra unit tests: ON")
endif()

CMAKE_DEPENDENT_OPTION(BUILD_EXTRA_PROBLEM_SET "Build extra instance tests" OFF "BUILD_TESTING" OFF)
if (BUILD_EXTRA_PROBLEM_SET)
  message(STATUS "Build extra instance tests: ON")
endif()

option(ZLIB "ZLIB" ON)
message(STATUS "ZLIB: ${ZLIB}")

option(BUILD_EXAMPLES "Build examples" ON)
message(STATUS "Build examples: ${BUILD_EXAMPLES}")

option(HIGHS_COVERAGE "Activate the code coverage compilation" OFF)

# Address | Thread | Leak
# Linux atm
# Only Debug atm
# See below for RelWithDeb info, todo test wip
set(DEBUG_MEMORY "Off" CACHE STRING "Sanitizers")

if (NOT DEBUG_MEMORY STREQUAL "Off" AND BUILD_SHARED_EXTRAS_LIB)
  # On Apple platforms, sanitizer runtimes interpose dlopen() such that the
  # "@loader_path" token used to locate the highs_extras plugin resolves
  # relative to the sanitizer runtime itself rather than libhighs, so the
  # dynamic load fails. On Linux, HighsDynamicLibrary::load() dlopen()s
  # "libhighs_extras.so" by bare filename, and dlopen() never consults the
  # calling executable's own DT_RUNPATH (that only applies to resolving its
  # own DT_NEEDED entries), so the plugin isn't found unless it happens to
  # already be on LD_LIBRARY_PATH or a system library path. Statically link
  # highs_extras instead to avoid the dlopen path entirely when sanitizers
  # are enabled.
  message(STATUS "DEBUG_MEMORY=${DEBUG_MEMORY}: forcing BUILD_SHARED_EXTRAS_LIB=OFF")
  set (BUILD_SHARED_EXTRAS_LIB OFF)
  set(HIGHS_SHARED_EXTRAS_LIBRARY ${BUILD_SHARED_EXTRAS_LIB})
endif()

# emscripten
option(EMSCRIPTEN_HTML "Emscripten HTML output" OFF)


option(CUPDLP_GPU "Build pdlp with GPU" OFF)
message(STATUS "Build pdlp with GPU: ${CUPDLP_GPU}")

option(CUPDLP_FIND_CUDA "Build pdlp with GPU" OFF)
message(STATUS "Use FindCUDAConf: ${CUPDLP_FIND_CUDA}")

option(HIGHS_GPU_LIB "Build highs GPU as a single lib" OFF)
message(STATUS "Build GPU with delayed loading: ${HIGHS_GPU_LIB}")

option(HIPDLP_HIP "Build HiPDLP with AMD HIP (ROCm)" OFF)
message(STATUS "Build HiPDLP with HIP: ${HIPDLP_HIP}")

# For now
if (HIGHS_GPU_LIB)
  set(CUPDLP_GPU ON)
endif()

if (HIPDLP_HIP)
  set(HIPDLP_GPU ON)
endif()

# HiPDLP on the Apple GPU through Metal (highs/pdlp/metal/), Apple only and
# mutually exclusive with the CUDA and HIP builds. METAL_GPU is AUTO, ON or
# OFF. AUTO (the default) builds it on Apple with FAST_BUILD and neither
# CUDA nor HIP requested; ON requires those and fails otherwise. On a Mac
# whose Metal finds no GPU, HiPDLP reports "no device" and returns an error.
# Two more conditions come from CI: HIGHSINT64=ON builds get the CPU HiPDLP
# (the shim asserts a 32-bit HighsInt), and so does a non-Clang toolchain --
# the macOS gcc job's g++ cannot compile Objective-C++ at all (-fobjc-arc is
# unknown to it).
set(METAL_GPU "AUTO" CACHE STRING "Build HiPDLP with Apple Metal: AUTO, ON or OFF")
set_property(CACHE METAL_GPU PROPERTY STRINGS AUTO ON OFF)
string(TOUPPER "${METAL_GPU}" METAL_GPU_MODE)
set(METALDLP_GPU OFF)
if (METAL_GPU_MODE STREQUAL "AUTO")
  if (APPLE AND FAST_BUILD AND NOT CUPDLP_GPU AND NOT HIPDLP_GPU
      AND NOT HIGHSINT64
      AND CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang")
    set(METALDLP_GPU ON)
  endif()
elseif (METAL_GPU)
  if (NOT APPLE)
    message(FATAL_ERROR "METAL_GPU=ON needs an Apple platform")
  endif()
  if (CUPDLP_GPU OR HIPDLP_GPU)
    message(FATAL_ERROR "METAL_GPU=ON cannot be combined with CUPDLP_GPU or HIPDLP_HIP")
  endif()
  if (NOT FAST_BUILD)
    message(FATAL_ERROR "METAL_GPU=ON needs FAST_BUILD=ON")
  endif()
  if (HIGHSINT64)
    message(FATAL_ERROR "METAL_GPU=ON needs 32-bit HighsInt (HIGHSINT64=OFF)")
  endif()
  if (NOT CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang")
    message(FATAL_ERROR "METAL_GPU=ON needs Clang: the shim is Objective-C++ (-fobjc-arc)")
  endif()
  set(METALDLP_GPU ON)
endif()
message(STATUS "Build HiPDLP with Metal: ${METALDLP_GPU} (METAL_GPU=${METAL_GPU})")

if(CUPDLP_GPU AND CMAKE_VERSION VERSION_LESS "3.25.0")
    message("CUPDLP FindCUDAConf requires CMake version minimum 3.24. Please use a higher version of CMake.")
endif()

# if (NOT LINUX)
  # set (CUPDLP_GPU OFF)
  # message(STATUS "CUPLDP with Nvidia is only supported on Linux at the moment. Using CPU version.")
# endif()

option(BUILD_OPENBLAS "Build OpenBLAS" OFF)
message(STATUS "Build OpenBLAS: ${BUILD_OPENBLAS}")
option(NO_AVX512 "Build OpenBLAS without AVX512" OFF)

if (HIPO_PYTHON OR BUILD_STATIC_EXE)
  set(NO_AVX512 ON)
endif()

if (NO_AVX512)
  message(STATUS "Build OpenBLAS without AVX512: ON")
endif()

if (HIPO AND FORTRAN)
  message(ERROR "HIPO is only available in C++. Not yet supported in FORTRAN")
endif()
if (HIPO AND NOT FAST_BUILD)
  message(ERROR "HIPO is only available with FAST_BUILD=ON.")
endif()

if (CUPDLP_GPU OR HIPDLP_GPU)
  if (WIN32)
    set(BUILD_SHARED_LIBS ON)
  endif()

  set(CUPDLP_CPU OFF)

  if (HIPDLP_HIP)
    message(NOTICE "Set build HiPDLP with HIP (AMD ROCm)")

    # ROCm/HIP requires CMake 3.21+
    if(CMAKE_VERSION VERSION_LESS "3.21.0")
      message(FATAL_ERROR "HIP support requires CMake >= 3.21")
    endif()

    # Allow the user to point to a non-standard ROCm install
    if(DEFINED ENV{ROCM_PATH})
      set(CMAKE_PREFIX_PATH "$ENV{ROCM_PATH}" ${CMAKE_PREFIX_PATH})
    elseif(EXISTS "/opt/rocm")
      set(CMAKE_PREFIX_PATH "/opt/rocm" ${CMAKE_PREFIX_PATH})
    endif()

    enable_language(HIP)

    # Clang adds the ROCm include directory with -idirafter, i.e. after
    # /usr/include, so a system HIP package in /usr/include/hip would shadow
    # the headers of the ROCm install matching the compiler. CMake drops it
    # from -I since it is an implicit include directory, so force it first.
    if (CMAKE_HIP_COMPILER_ROCM_ROOT AND
        EXISTS "${CMAKE_HIP_COMPILER_ROCM_ROOT}/include/hip/hip_runtime.h")
      set(CMAKE_HIP_FLAGS
        "-isystem ${CMAKE_HIP_COMPILER_ROCM_ROOT}/include ${CMAKE_HIP_FLAGS}")
    endif()

    find_package(hipblas REQUIRED)
    find_package(hipsparse REQUIRED)

    # The default bfd linker is slow and memory-hungry with the ROCm toolchain
    # and can stall on memory-constrained machines.
    # The ROCm clang bundles lld and we use it if it is available. Only a
    # Clang host compiler finds it. GCC looks for ld.lld in the PATH and
    # fails to link, so GCC builds keep the default linker.
    find_program(HIGHS_LLD_LINKER NAMES ld.lld lld
      HINTS ENV ROCM_PATH /opt/rocm
      PATH_SUFFIXES lib/llvm/bin bin llvm/bin)
    if (HIGHS_LLD_LINKER AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
      set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fuse-ld=lld")
      message(STATUS "HIP: linking with lld (${HIGHS_LLD_LINKER})")
    else()
      message(STATUS "HIP: using the default linker")
    endif()

    set(GPU_LIBRARY roc::hipblas roc::hipsparse)
    set(GPU_COMPILE_DEFINITIONS USE_HIP)

  else()
    message(NOTICE "Set build cuPDLP with CUDA")

    if (CUPDLP_FIND_CUDA)
      # With FindCUDAConf.cmake
      # Need to have the CUDA_HOME environment variable set.
      include(FindCUDAConf)
    else()
      # Without FindCUDAConf.cmake
      enable_language(CUDA)
      find_package(CUDAToolkit REQUIRED)

      set(CUDA_LIBRARY-NOTFOUND, OFF)
      set(CUDA_LIBRARY CUDA::cudart CUDA::cublas CUDA::cusparse)
    endif()

    set(GPU_LIBRARY ${CUDA_LIBRARY})
    set(GPU_COMPILE_DEFINITIONS "")
  endif()

else()
  set(CUPDLP_CPU ON)
  set(CUDA_LIBRARY-NOTFOUND true)
  set(HIPDLP_GPU OFF)
endif()

# Link HiGHS statically into the highspy extension module by default. A
# separate libhighs in the wheel shares its SONAME / install name with any other
# libhighs in the process, e.g. the one bundled by OR-Tools, so the dynamic
# loader can give one package the other's copy. GPU wheels still need libhighs.
if (HIPO_PYTHON AND NOT DEFINED BUILD_SHARED_LIBS AND NOT (CUPDLP_GPU OR HIPDLP_GPU))
  set(BUILD_SHARED_LIBS OFF)
endif()

# With HiGHS linked statically, export only the module's entry point. Otherwise
# another libhighs in the process (OR-Tools ships one) can take over highspy's
# weak or interposable HiGHS symbols, e.g. HighsTaskExecutor::run_worker (#3797)
if (HIPO_PYTHON AND DEFINED BUILD_SHARED_LIBS AND NOT BUILD_SHARED_LIBS)
  set(CMAKE_CXX_VISIBILITY_PRESET hidden)
  set(CMAKE_C_VISIBILITY_PRESET hidden)
  set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
endif()

if(BUILD_STATIC_EXE)
  set(BUILD_SHARED_LIBS OFF)

  # Link statically on Linux
  if(UNIX AND NOT APPLE)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
  endif()

  # Windows: link runtime statically
  # if(MSVC)
  #   set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  # endif()
endif()


if (BUILD_CXX)
  # Default build type to Release, only when HiGHS is the top-level project:
  # as a subproject, leave the parent's build type alone
  get_property(isMultiConfig GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  if(isMultiConfig)
    if(NOT CMAKE_CONFIGURATION_TYPES AND CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
      set(CMAKE_CONFIGURATION_TYPES "Release;Debug" CACHE STRING
      "Choose the type of builds, options are: Debug Release RelWithDebInfo MinSizeRel. (default: Release;Debug)"
      FORCE)
    endif()
    message(STATUS "Configuration types: ${CMAKE_CONFIGURATION_TYPES}")
  else()
    if (CMAKE_BUILD_TYPE STREQUAL Release)
      set(HiGHSRELEASE ON)
      add_compile_definitions("NDEBUG")# whether to use shared or static libraries
    else()
      if(NOT CMAKE_BUILD_TYPE AND CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
        set(CMAKE_BUILD_TYPE "Release" CACHE STRING
        "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel. (default: Release)"
        FORCE)
        set(HiGHSRELEASE ON)
        add_compile_definitions("NDEBUG")
      endif()
    endif()
    message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
  endif()

  include(GNUInstallDirs)

  if(UNIX)
    option(BUILD_SHARED_LIBS "Build shared libraries (.so or .dyld)." ON)
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
    set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})
    # for multi-config build system (e.g. xcode)
    foreach(OutputConfig IN LISTS CMAKE_CONFIGURATION_TYPES)
      string(TOUPPER ${OutputConfig} OUTPUTCONFIG)
      set(CMAKE_LIBRARY_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_LIBDIR})
      set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_LIBDIR})
      set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_BINDIR})
    endforeach()
  else()
    option(BUILD_SHARED_LIBS "Build shared libraries (.dll)." OFF)
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})
    set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})
    # for multi-config builds (e.g. msvc)
    foreach(OutputConfig IN LISTS CMAKE_CONFIGURATION_TYPES)
      string(TOUPPER ${OutputConfig} OUTPUTCONFIG)
      set(CMAKE_LIBRARY_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_BINDIR})
      set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_BINDIR})
      set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_BINARY_DIR}/${OutputConfig}/${CMAKE_INSTALL_BINDIR})
    endforeach()
  endif()

  if(BUILD_SHARED_LIBS AND MSVC)
    set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
  endif()

  if (BUILD_TESTING)
    include(CTest)
  endif()

  if(MSVC)
    # This option is only available when building with MSVC. By default, highs
    # is build using the cdecl calling convention, which is useful if you're
    # writing C. However, the CLR and Win32 API both expect stdcall.
    #
    # If you are writing a CLR program and want to link to highs, you'll want
    # to turn this on by invoking CMake with the "-DSTDCALL=ON" argument.
    option(STDCALL "Build highs with the __stdcall convention" OFF)
  endif()

  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR
    CMAKE_CXX_COMPILER_ID STREQUAL "Clang" OR
    CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11")
  # elseif (CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
  # not recognised by cl
  #   set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /std:c++11")
  endif()

  # Basic type
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_EXTRA_INCLUDE_FILES "cstdint")
  include(CheckTypeSize)
  check_type_size("long" SIZEOF_LONG LANGUAGE CXX)
  message(STATUS "Found long size: ${SIZEOF_LONG}")
  check_type_size("long long" SIZEOF_LONG_LONG LANGUAGE CXX)
  message(STATUS "Found long long size: ${SIZEOF_LONG_LONG}")
  check_type_size("int64_t" SIZEOF_INT64_T LANGUAGE CXX)
  message(STATUS "Found int64_t size: ${SIZEOF_INT64_T}")

  check_type_size("unsigned long" SIZEOF_ULONG LANGUAGE CXX)
  message(STATUS "Found unsigned long size: ${SIZEOF_ULONG}")
  check_type_size("unsigned long long" SIZEOF_ULONG_LONG LANGUAGE CXX)
  message(STATUS "Found unsigned long long size: ${SIZEOF_ULONG_LONG}")
  check_type_size("uint64_t" SIZEOF_UINT64_T LANGUAGE CXX)
  message(STATUS "Found uint64_t size: ${SIZEOF_UINT64_T}")

  check_type_size("int *" SIZEOF_INT_P LANGUAGE CXX)
  message(STATUS "Found int * size: ${SIZEOF_INT_P}")
  cmake_pop_check_state()

  # Use current CMAKE_C_FLAGS and CMAKE_CXX_FLAGS when checking for IPO support,
  # instead of defaults: https://cmake.org/cmake/help/latest/policy/CMP0138.html
  if(MSVC AND BUILD_SHARED_LIBS)
    # MSVC does support LTO, but WINDOWS_EXPORT_ALL_SYMBOLS does not work if
    # LTO is enabled.
    set(ipo_supported NO)
    message(STATUS "IPO / LTO not supported on MSVC when building a shared library")
  elseif(MINGW AND NOT CLANG)
    # MinGW supports LTO, but it causes tests to fail at runtime like this:
    #
    #   Mingw-w64 runtime failure:
    #   32 bit pseudo relocation at 00007FF779C9D070 out of range, targeting 00007FFAAC101400, yielding the value 000000033246438C.
    #
    # TODO Figure out and fix the root cause of that, then remove this section.
    set(ipo_supported NO)
    message(STATUS "IPO / LTO not currently supported building HiGHS on MinGW")
  else()
    if(CMAKE_VERSION VERSION_GREATER_EQUAL  "3.24.0")
      cmake_policy(SET CMP0138 NEW)
    endif()

    include(CheckIPOSupported)
    check_ipo_supported(RESULT ipo_supported OUTPUT check_ipo_support_output)
    message(STATUS "IPO / LTO supported by compiler: ${ipo_supported}")
  endif()

  if(DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION)
    # The user explicitly requested IPO. If it's not supported, CMake *should*
    # produce an error: https://cmake.org/cmake/help/latest/policy/CMP0069.html
    # However, we can give a more helpful error message ourselves.
    message(STATUS "IPO / LTO: ${CMAKE_INTERPROCEDURAL_OPTIMIZATION} as requested by user")
    if(CMAKE_INTERPROCEDURAL_OPTIMIZATION AND NOT ipo_supported)
      message(SEND_ERROR
              "IPO / LTO was requested through CMAKE_INTERPROCEDURAL_OPTIMIZATION, "
              "but it is not supported by the compiler. The check failed with this output:\n"
              "${check_ipo_support_output}")
    endif()
  elseif(NOT ipo_supported OR (APPLE AND FORTRAN))
    message(STATUS "IPO / LTO: disabled because it is not supported")
  elseif(NOT BUILD_SHARED_LIBS)
    # For a static library, we can't be sure whether the final linking will
    # happen with IPO enabled, so we err on the side of caution. A better
    # approach would be to request "fat LTO" in this case (for gcc/clang), to
    # make the static library usable whether or not LTO is enabled at link
    # time. Unfortunately CMake makes that impossible:
    # https://gitlab.kitware.com/cmake/cmake/-/issues/23136
    message(STATUS
            "IPO / LTO: disabled by default when building a static library; "
            "set CMAKE_INTERPROCEDURAL_OPTIMIZATION=ON to enable")
  else()
    if(EXISTS "/etc/alpine-release")
      # LTO is known to cause issues with fortified functions on Alpine (musl)
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
      message(STATUS "IPO / LTO: disabled on Alpine to avoid conflicts with fortified functions")
    else()
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
      message(STATUS "IPO / LTO: enabled")
    endif()
  endif()
  if ((CUPDLP_GPU OR HIPDLP_HIP) AND CMAKE_INTERPROCEDURAL_OPTIMIZATION)
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
      message(STATUS "IPO / LTO is not supported at the moment when PDLP is using GPU: LTO disabled.")
  endif()

  if (LINUX AND CMAKE_SIZEOF_VOID_P EQUAL 4)
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
      message(STATUS "IPO / LTO is not supported for 32-bit linux.")
  endif()

  if (CMAKE_BUILD_TYPE STREQUAL "Debug")
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
      message(STATUS "IPO / LTO: disabled for Debug build")
  endif()

endif()


include(CheckCXXSourceCompiles)
check_cxx_source_compiles(
  "#include <immintrin.h>
    int main () {
        _mm_pause();
        return 0;
    }"
  HIGHS_HAVE_MM_PAUSE)

if(MSVC)
  check_cxx_source_compiles(
    "#include <intrin.h>
        #pragma intrinsic(_BitScanReverse)
        #pragma intrinsic(_BitScanReverse64)
        int main () {
            unsigned long x = 5;
            unsigned long y;
            _BitScanReverse(&y, x);
            _BitScanReverse64(&x, y);
            return 0;
        }"
    HIGHS_HAVE_BITSCAN_REVERSE)
else()
  check_cxx_source_compiles(
    "#include <cstdint>
         int main () {
            unsigned int x = 5;
            unsigned long long y = __builtin_clz(x);
            x = __builtin_clzll(y);
            return 0;
        }"
    HIGHS_HAVE_BUILTIN_CLZ)
endif()

set(CMAKE_MACOSX_RPATH TRUE)

if (BUILD_DOTNET)
    set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
else()
    # use, i.e. don't skip the full RPATH for the build tree
    set(CMAKE_SKIP_BUILD_RPATH FALSE)

    # when building, don't use the install RPATH already
    # (but later on when installing)
    set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()

# In your CMakeLists.txt
set(CMAKE_INSTALL_DEFAULT_COMPONENT_NAME "cli;libs")


if(NOT FAST_BUILD)
  set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${HIGHS_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${HIGHS_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})
  set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${HIGHS_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR})
endif()

include(CheckCXXCompilerFlag)
if (NOT HIGHS_COVERAGE AND NOT APPLE)
  if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(ppc64|powerpc64)")
      check_cxx_compiler_flag("-mpopcntd" COMPILER_SUPPORTS_POPCNTD)
      if(COMPILER_SUPPORTS_POPCNTD)
          # set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mpopcntd")
          add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-mpopcntd>")
      endif()
  else()
      check_cxx_compiler_flag("-mpopcnt" COMPILER_SUPPORTS_POPCNT)
      if(COMPILER_SUPPORTS_POPCNT)
          add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-mpopcnt>")
      endif()
  endif()
endif()

option(DEBUGSOL "check the debug solution" OFF)

if(DEBUGSOL)
  add_definitions("-DHIGHS_DEBUGSOL")
endif()

option(HIGHSINT64 "Use 64 bit integers indexing" OFF)

if(NOT(${HIGHSINT64} STREQUAL "OFF"))
  message(STATUS "HIGHSINT64: " ${HIGHSINT64})
endif()

# At the moment there is a threading bug on Windows; this is the workaround
option(HIGHS_NO_DEFAULT_THREADS "Disable multithreading" OFF)

if(NOT(${HIGHS_NO_DEFAULT_THREADS} STREQUAL "OFF"))
	message(STATUS "Default multithreading: disabled")
endif()

# For debug of cuda locally

# does not work with older CMake
# add_compile_options("$<$<AND:$<CONFIG:Debug,RelWithDebInfo>,$<COMPILE_LANGUAGE:CUDA>>:-G>")

# add_compile_options("$<$<COMPILE_LANGUAGE:CUDA>:-G>")

if (CUPDLP_GPU AND UNIX)
  add_compile_options("-Wno-deprecated-declarations")
endif()
# add_compile_options("-Wno-implicit-function-declaration")

# set(CMAKE_C_FLAGS "-Wno-deprecated-declarations")
if (UNIX)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wno-implicit-function-declaration")
endif()



# If Visual Studio targets are being built.
if(MSVC)
  # add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/W0>")
  # add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/wd4018 /wd4061 /wd4100 /wd4101 /wd4127 /wd4189 /wd4244 /wd4245 /wd4267 /wd4324 /wd4365 /wd4389 /wd4456 /wd4457 /wd4458 /wd4459 /wd4514 /wd4701 /wd4820>")
  # add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/MP>")
  add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:-D_CRT_SECURE_NO_WARNINGS>")
  # MSVC 17.10+ makes std::mutex constexpr, which crashes with an access
  # violation if an older msvcp140.dll is loaded in the process, as is common
  # for Python extensions (#2607).
  add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-D_DISABLE_CONSTEXPR_MUTEX_CONSTRUCTOR>")
  add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/MP>")

  # Try to split large pdb files into objects.
  # https://github.com/tensorflow/tensorflow/issues/31610
  # add_compile_options("/Z7")
  # add_link_options("/DEBUG:FASTLINK")

  if (NOT BUILD_STATIC_EXE)
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:/Z7>")
    add_link_options("$<$<COMPILE_LANGUAGE:C,CXX>:/DEBUG:FASTLINK>")
  endif()

  if(STDCALL)
    # /Gz - stdcall calling convention
    add_definitions(/Gz)
  endif()

  #
  # This fouls up building HiGHS as part of a larger CMake project: see #1129.
  # Setting it will speed up run-time in debug (and compile-time?)
  #
  # add_definitions(-D_ITERATOR_DEBUG_LEVEL=0)
endif()

if(NOT FAST_BUILD OR FORTRAN)
  include(CheckLanguage)
  check_language("Fortran")
  if(CMAKE_Fortran_COMPILER)
    enable_language(Fortran)
    set(FORTRAN_FOUND ON)
  else()
    set(FORTRAN_FOUND OFF)
  endif(CMAKE_Fortran_COMPILER)
endif()

if(NOT FAST_BUILD OR CSHARP)
  include(CheckLanguage)
  check_language("CSharp")
  if(CMAKE_CSharp_COMPILER)
    enable_language(CSharp)
    set(CSHARP_FOUND ON)
  else()
    set(CSHARP_FOUND OFF)
  endif(CMAKE_CSharp_COMPILER)
endif()

# if zlib is found, then we can enable reading zlib-compressed input
if(ZLIB AND NOT TARGET ZLIB::ZLIB)
  find_package(ZLIB 1.2.3)
endif()

# Private dependencies of a static highs for highs.pc. Shared builds list none
# because a missing Requires.private module makes every pkg-config query fail.
# For the same reason macOS uses -lz: its SDK has zlib but may have no zlib.pc
set(HIGHS_PC_LIBS_PRIVATE "")
set(HIGHS_PC_LIBS "")
set(HIGHS_PC_REQUIRES_PRIVATE "")
# A static consumer of libhighs must link the frameworks itself, and
# pkg-config readers that do not ask for --static never see Libs.private
# (the Rust highs-sys build is one): so a Metal build puts them in Libs,
# where they are harmless to shared consumers, which already have them
# through the dylib.
if(METALDLP_GPU)
  string(APPEND HIGHS_PC_LIBS " -framework Metal -framework Foundation")
endif()
if(NOT BUILD_SHARED_LIBS)
  if(FAST_BUILD AND NOT BUILD_SHARED_EXTRAS_LIB)
    set(HIGHS_PC_LIBS_PRIVATE "-lhighs_extras")
  endif()
  # a static highs with Metal HiPDLP needs its frameworks
  if(METALDLP_GPU)
    string(APPEND HIGHS_PC_LIBS_PRIVATE " -framework Metal -framework Foundation")
  endif()
  if(ZLIB AND ZLIB_FOUND)
    if(APPLE)
      string(APPEND HIGHS_PC_LIBS_PRIVATE " -lz")
    else()
      set(HIGHS_PC_REQUIRES_PRIVATE "zlib")
    endif()
  endif()
endif()

if (NOT CMAKE_INSTALL_DOCDIR STREQUAL "" AND BUILD_CXX)
  install(FILES
      README.md
      LICENSE.txt
      AUTHORS
      CITATION.cff
      CODE_OF_CONDUCT.md
      CONTRIBUTING.md
      FEATURES.md
      DESTINATION ${CMAKE_INSTALL_DOCDIR})
endif()

# Set default generator based on platform
if(WIN32)
    set(CPACK_GENERATOR "ZIP")
elseif(APPLE)
    set(CPACK_GENERATOR "TGZ")
else()
    set(CPACK_GENERATOR "TGZ")
endif()

# Deprecate
# string(TIMESTAMP TODAY "%Y-%m-%d")
# message(STATUS "Compilation date: " ${TODAY})

configure_file(${PROJECT_SOURCE_DIR}/highs/HConfig.h.in ${HIGHS_BINARY_DIR}/HConfig.h)

if (NOT DEBUG_MEMORY STREQUAL "Off")
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    add_compile_options($<$<AND:$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>,$<OR:$<COMPILE_LANGUAGE:C>,$<COMPILE_LANGUAGE:CXX>>>:-fno-sanitize=function,vptr>)
  endif()
endif()

if (DEBUG_MEMORY STREQUAL "Address")
  set (CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fsanitize-address-use-after-scope")
  set (CMAKE_C_FLAGS_RELWITHDEBINFO "${CMAKE_C_FLAGS_RELWITHDEBINFO} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fsanitize-address-use-after-scope")
  set (CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO "${CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fsanitize-address-use-after-scope")

  # add_compile_options("-fsanitize=address,undefined")
  # add_compile_options("-fno-omit-frame-pointer")
  # add_link_options("-fsanitize=address,undefined")
  # add_link_options("-lubsan")

  set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fno-optimize-sibling-calls ")
  set (CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fno-optimize-sibling-calls ")
  set (CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} \
      -fsanitize=address,undefined \
      -fno-omit-frame-pointer \
      -fno-optimize-sibling-calls ")

elseif (DEBUG_MEMORY STREQUAL "Thread")
  set (CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} -fsanitize=thread \
      -fno-omit-frame-pointer")
  set (CMAKE_C_FLAGS_RELWITHDEBINFO "${CMAKE_C_FLAGS_RELWITHDEBINFO} -fsanitize=thread \
      -fno-omit-frame-pointer")
  set (CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO "${CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO} -fsanitize=thread \
      -fno-omit-frame-pointer")

  set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=thread \
      -fno-omit-frame-pointer ")
  set (CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -fsanitize=thread \
      -fno-omit-frame-pointer ")
  set (CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} -fsanitize=thread \
      -fno-omit-frame-pointer ")

elseif (DEBUG_MEMORY STREQUAL "Leak")
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set (CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak \
        -fno-omit-frame-pointer")
    set (CMAKE_C_FLAGS_RELWITHDEBINFO "${CMAKE_C_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak \
        -fno-omit-frame-pointer")
    set (CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO "${CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak \
        -fno-omit-frame-pointer")
    set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=leak \
        -fno-omit-frame-pointer ")
    set (CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -fsanitize=leak \
        -fno-omit-frame-pointer ")
    set (CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} -fsanitize=leak \
        -fno-omit-frame-pointer ")
  else()
    set (CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak,undefined \
        -fno-omit-frame-pointer")
    set (CMAKE_C_FLAGS_RELWITHDEBINFO "${CMAKE_C_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak,undefined \
        -fno-omit-frame-pointer")
    set (CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO "${CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO} \
        -fsanitize=leak,undefined \
        -fno-omit-frame-pointer")
    set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=leak,undefined \
        -fno-omit-frame-pointer ")
    set (CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -fsanitize=leak,undefined \
        -fno-omit-frame-pointer ")
    set (CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} -fsanitize=leak,undefined \
        -fno-omit-frame-pointer ")
  endif()
elseif (DEBUG_MEMORY STREQUAL "Memory")
  if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set (CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} \
        -fsanitize=memory \
        -fno-omit-frame-pointer")
    set (CMAKE_C_FLAGS_RELWITHDEBINFO "${CMAKE_C_FLAGS_RELWITHDEBINFO} \
        -fsanitize=memory \
        -fno-omit-frame-pointer")
    set (CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO "${CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO} \
        -fsanitize=memory \
        -fno-omit-frame-pointer")
    set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=memory \
        -fno-omit-frame-pointer ")
    set (CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -fsanitize=memory \
        -fno-omit-frame-pointer ")
    set (CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG} -fsanitize=memory \
        -fno-omit-frame-pointer ")

  else()
    message(FATAL_ERROR "Memory sanitizer only available with clang.")
  endif()
endif()

# HiGHS coverage update in progress
if(FAST_BUILD AND HIGHS_COVERAGE)
  if(WIN32)
    message(FATAL_ERROR "Error: code coverage analysis is only available under Linux for now.")
  endif()

  if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
    message(FATAL_ERROR "Warning: to enable coverage, you must compile in Debug mode")
  endif()

  # Disable IPO
  set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF)
  message(STATUS "Building in coverage mode")

  # Enable coverage flags
  add_compile_options(-O0)
  add_compile_options(--coverage)
  add_compile_options(-fprofile-update=atomic)

  add_link_options(-O0)
  add_link_options(--coverage)    # Ensure coverage data is linked correctly

  find_program(GCOV_PATH gcov)
  find_program(LCOV_PATH lcov)
  find_program(GENHTML_PATH genhtml)

  if(NOT GCOV_PATH)
    message(FATAL_ERROR "gcov not found! Please install lcov and gcov. Aborting...")
  endif()

  if(NOT LCOV_PATH)
    message(FATAL_ERROR "lcov not found! Please install lcov and gcov. Aborting...")
  endif()

  if(NOT GENHTML_PATH)
    message(FATAL_ERROR "genhtml not found! Please install lcov and gcov. Aborting...")
  endif()

  # add_custom_target(coverage
  #   COMMAND ${LCOV_PATH} -d bin -c -o cov.info --ignore-errors empty
  #   COMMAND ${LCOV_PATH} --remove "*/usr/include/*" -o ${CMAKE_BINARY_DIR}/cov.info.cleaned
  # COMMAND ${LCOV_PATH} --remove "*/usr/lib/*" -o ${CMAKE_BINARY_DIR}/cov.info.cleaned
  # COMMAND ${LCOV_PATH} --remove "extern/pdqsort/*" -o ${CMAKE_BINARY_DIR}/cov.info.cleaned
  # COMMAND ${LCOV_PATH} --remove "extern/zstr/*" -o ${CMAKE_BINARY_DIR}/cov.info.cleaned
  # COMMAND ${LCOV_PATH} --remove "app/cxxopts*" -o ${CMAKE_BINARY_DIR}/cov.info.cleaned
  # COMMAND ${GENHTML_PATH} ${CMAKE_BINARY_DIR}/cov.info.cleaned -o ${CMAKE_BINARY_DIR}/cov_report
  #   VERBATIM
  #   WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  # COMMENT "Generating code coverage report v2025.")

endif()

if(NOT FAST_BUILD)
  # For the moment keep above coverage part in case we are testing at CI.
  option(CI "CI extended tests" ON)

  # Coverage part
  # 'make coverage' to start the coverage process
  option(HIGHS_COVERAGE "Activate the code coverage compilation" OFF)

  if(HIGHS_COVERAGE)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      set(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}    -O0 --coverage")
      set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}  -O0 --coverage")
      set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -O0 --coverage")
    endif()

    if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
      set(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}   -fprofile-arcs -ftest-coverage -Xclang -coverage-cfg-checksum -Xclang -coverage-no-function-names-in-data -Xclang -coverage-version='408*'")
      set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fprofile-arcs -ftest-coverage -Xclang -coverage-cfg-checksum -Xclang -coverage-no-function-names-in-data -Xclang -coverage-version='408*'")
    endif()
  endif()

  if(HIGHS_COVERAGE)
    if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug" AND NOT CMAKE_BUILD_TYPE STREQUAL "DEBUG")
      message(FATAL_ERROR "Warning: to enable coverage, you must compile in DEBUG mode")
    endif()
  endif()

  if(HIGHS_COVERAGE)
    if(WIN32)
      message(FATAL_ERROR "Error: code coverage analysis is only available under Linux for now.")
    endif()

    find_program(GCOV_PATH gcov)
    find_program(LCOV_PATH lcov)
    find_program(GENHTML_PATH genhtml)

    if(NOT GCOV_PATH)
      message(FATAL_ERROR "gcov not found! Please install lcov and gcov. Aborting...")
    endif()

    if(NOT LCOV_PATH)
      message(FATAL_ERROR "lcov not found! Please install lcov and gcov. Aborting...")
    endif()

    if(NOT GENHTML_PATH)
      message(FATAL_ERROR "genhtml not found! Please install lcov and gcov. Aborting...")
    endif()

    # Capturing lcov counters and generating report
    if(NOT CI)
      add_custom_target(coverage
        COMMAND ${LCOV_PATH} --directory ${CMAKE_BINARY_DIR} --zerocounters
        COMMAND ${LCOV_PATH} --capture --initial --directory ${CMAKE_BINARY_DIR}/bin --output-file ${CMAKE_BINARY_DIR}/coverage.info
        COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR} ${CMAKE_CTEST_COMMAND} -LE "(LONG|FAIL)" || true
        COMMAND ${LCOV_PATH} --capture --directory ${CMAKE_BINARY_DIR}/bin --directory ${CMAKE_BINARY_DIR}/highs --directory ${CMAKE_BINARY_DIR}/app --directory ${CMAKE_BINARY_DIR}/check --output-file ${CMAKE_BINARY_DIR}/coverage.info
        COMMAND ${LCOV_PATH} --remove "*/usr/include/*" --output-file ${CMAKE_BINARY_DIR}/coverage.info.cleaned
        COMMAND ${GENHTML_PATH} -o ${CMAKE_BINARY_DIR}/coverage ${CMAKE_BINARY_DIR}/coverage.info.cleaned
        COMMAND ${CMAKE_COMMAND} -E remove ${CMAKE_BINARY_DIR}/coverage.info.cleaned
        VERBATIM
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        COMMENT "Resetting code coverage counters to zero.
    Processing code coverage counters and generating report.
    You can zip the directory ${CMAKE_BINARY_DIR}/coverage and upload the content to a web server.")
    else()
      add_custom_target(ci_cov
        COMMAND ${LCOV_PATH} --directory ${CMAKE_BINARY_DIR} --zerocounters
        COMMAND ${LCOV_PATH} --capture --initial --directory ${CMAKE_BINARY_DIR}/bin --output-file ${CMAKE_BINARY_DIR}/coverage.info
        COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_BINARY_DIR} ${CMAKE_CTEST_COMMAND} -LE "(LONG|FAIL)" || true
        COMMAND ${LCOV_PATH} --capture --directory ${CMAKE_BINARY_DIR}/bin --directory ${CMAKE_BINARY_DIR}/highs --directory ${CMAKE_BINARY_DIR}/app --directory ${CMAKE_BINARY_DIR}/check --output-file ${CMAKE_BINARY_DIR}/coverage.info
        VERBATIM
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        COMMENT "Resetting code coverage counters to zero.")
    endif()
  endif()

  include_directories(
    ${HIGHS_BINARY_DIR}
    ${PROJECT_SOURCE_DIR}/app
    ${PROJECT_SOURCE_DIR}/extern
    ${PROJECT_SOURCE_DIR}/extern/zstr
    ${PROJECT_SOURCE_DIR}/highs
    ${PROJECT_SOURCE_DIR}/highs/io
    ${PROJECT_SOURCE_DIR}/highs/pdlp/cupdlp
    ${PROJECT_SOURCE_DIR}/highs/pdlp/hipdlp
    ${PROJECT_SOURCE_DIR}/highs/ipm/ipx
    ${PROJECT_SOURCE_DIR}/highs/ipm/basiclu
    ${PROJECT_SOURCE_DIR}/highs/lp_data
    ${PROJECT_SOURCE_DIR}/highs/mip
    ${PROJECT_SOURCE_DIR}/highs/model
    ${PROJECT_SOURCE_DIR}/highs/presolve
    ${PROJECT_SOURCE_DIR}/highs/qpsolver
    ${PROJECT_SOURCE_DIR}/highs/simplex
    ${PROJECT_SOURCE_DIR}/highs/util)

  # explicitly switch on colored output for ninja
  if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    if(CMAKE_GENERATOR STREQUAL "Ninja")
      set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fdiagnostics-color=always")
    endif()
  endif()

  # if(CMAKE_BUILD_TYPE STREQUAL Debug OR CMAKE_BUILD_TYPE STREQUAL debug)
  #   enable_cxx_compiler_flag_if_supported("-D_GLIBCXX_DEBUG")
  # endif()

  # Targets
  add_subdirectory(highs)
  add_subdirectory(app)
  if(BUILD_TESTING)
    enable_testing()
    add_subdirectory(check)
  endif()

else(FAST_BUILD)
  message(STATUS "FAST_BUILD set to on.")


  CMAKE_DEPENDENT_OPTION(BUILD_CXX_EXAMPLE "Build cxx example" ON "BUILD_EXAMPLES;BUILD_CXX" OFF)
  message(STATUS "Build C++ example: ${BUILD_CXX_EXAMPLE}")
  CMAKE_DEPENDENT_OPTION(BUILD_CSHARP_EXAMPLE "Build CSharp example" ON "BUILD_EXAMPLES;CSHARP" OFF)
  message(STATUS "Build CSharp example: ${BUILD_CSHARP_EXAMPLE}")
  CMAKE_DEPENDENT_OPTION(BUILD_DOTNET "Build dotnet package" OFF "BUILD_EXAMPLES;CSHARP" OFF)
  message(STATUS "Build dotnet package: ${BUILD_DOTNET}")

  # CMAKE_DEPENDENT_OPTION(BUILD_CSHARP_EXAMPLE "Build Python example" ON "BUILD_EXAMPLES;PYTHON" OFF)
  # message(STATUS "Build CSharp example: ${BUILD_CSHARP_EXAMPLE}")

  include(cpp-highs)

  if(BUILD_CXX AND NOT HIPO_PYTHON)
    add_subdirectory(app)
    add_subdirectory(examples)
  endif()

  if(BUILD_TESTING AND NOT HIPO_PYTHON)
    enable_testing()
    add_subdirectory(check)
  endif()

  option(USE_DOTNET_STD_21 "Use .Net Standard 2.1 support" ON)
  message(STATUS ".Net: Use .Net Framework 2.1 support: ${USE_DOTNET_STD_21}")

  include(dotnet)

  if(EXP)
    add_executable(doctest)

    # target_sources(doctest PRIVATE check/doctest/TestPresolveColumnSingletons.cpp)
    target_sources(doctest PRIVATE check/doctest/TestPresolveIssue.cpp)

    if(NOT APPLE)
      # triggers hanging on macOS
      target_sources(doctest PRIVATE check/doctest/TestGas11.cpp)
    endif()

    target_include_directories(doctest PRIVATE extern)
    target_link_libraries(doctest highs)
  endif()

endif()

if (HIPO_PYTHON)
  add_subdirectory(highspy)
else()
  add_subdirectory(extern)
  if(FAST_BUILD AND BUILD_CXX)
    # After extern, which adds the private dependencies of a static highs_extras
    configure_file(${PROJECT_SOURCE_DIR}/highs.pc.in
      "${HIGHS_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/highs.pc" @ONLY)

    install(FILES "${HIGHS_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/highs.pc"
      DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
  endif()
endif()

# Prevent nested directory structure in the archive
set(CPACK_INCLUDE_TOPLEVEL_DIRECTORY OFF)
set(CPACK_COMPONENT_INCLUDE_TOPLEVEL_DIRECTORY OFF)

# Detect system information
if(UNIX AND NOT APPLE)
  set(OS_NAME "linux")
elseif(APPLE)
  set(OS_NAME "apple")
elseif(WIN32)
  set(OS_NAME "windows")
else()
  set(OS_NAME "unknown")
endif()

# Get architecture
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
  set(ARCH "x86_64")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|ARM64")
  set(ARCH "aarch64")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "arm")
  set(ARCH "arm")
else()
  set(ARCH ${CMAKE_SYSTEM_PROCESSOR})
endif()

# Get libc info (for Linux)
if(UNIX AND NOT APPLE)
  execute_process(
    COMMAND ldd --version
    OUTPUT_VARIABLE LDD_OUTPUT
    ERROR_VARIABLE LDD_OUTPUT
  )
  if(LDD_OUTPUT MATCHES "musl")
    set(LIBC "musl")
  else()
    set(LIBC "gnu")
  endif()
  set(PLATFORM "${ARCH}-${OS_NAME}-${LIBC}")
else()
  set(PLATFORM "${ARCH}-${OS_NAME}")
endif()

# Set CPack filename
if(BUILD_STATIC_EXE)
  if (HIPO)
    set(CPACK_PACKAGE_FILE_NAME "highs-${VERSION}-${PLATFORM}-static-apache")
  else()
    set(CPACK_PACKAGE_FILE_NAME "highs-${VERSION}-${PLATFORM}-static-mit")
  endif()
else()
  if (HIPO)
    set(CPACK_PACKAGE_FILE_NAME "highs-${VERSION}-${PLATFORM}-apache")
  else()
    set(CPACK_PACKAGE_FILE_NAME "highs-${VERSION}-${PLATFORM}-mit")
  endif()
endif()

set(CPACK_PACKAGE_NAME "HiGHS")
set(CPACK_PACKAGE_VERSION ${PROJECT_VERSION})
set(CPACK_PACKAGE_VERSION_MAJOR "${HIGHS_VERSION_MAJOR}")
set(CPACK_PACKAGE_VERSION_MINOR "${HIGHS_VERSION_MINOR}")
set(CPACK_PACKAGE_VERSION_PATCH "${HIGHS_VERSION_PATCH}")
set(CPACK_PACKAGE_VENDOR "University of Edinburgh")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "\
Open source serial and parallel solvers for large-scale sparse \
linear programming (LP), mixed-integer programming (MIP), and \
quadratic programming (QP) models")

set(CPACK_COMPONENTS_ALL cli libs)
set(CPACK_COMPONENT_CLI_DISPLAY_NAME "HiGHS CLI (static)")
set(CPACK_COMPONENT_LIBS_DISPLAY_NAME "HiGHS Libraries")

if(NOT CPack_CMake_INCLUDED)
  include(CPack)
endif()
