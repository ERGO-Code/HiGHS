include_guard(GLOBAL)

# Fetch OpenBLAS
message(STATUS "Running FindHipoDeps, BUILD_OPENBLAS=${BUILD_OPENBLAS}")

if(APPLE)
    set(BUILD_OPENBLAS OFF CACHE BOOL "OpenBLAS not required on macOS" FORCE)
    set(BUILD_OPENBLAS OFF)
endif()

set(BLAS_ROOT "" CACHE STRING "Root directory of BLAS or OpenBLAS")

# MSVC (cl.exe) cannot compile OpenBLAS's optimised x64 or ARM64 kernels, so
# with BUILD_OPENBLAS it would only get the slow portable GENERIC target. When
# clang-cl and Ninja are available, OpenBLAS is built with clang-cl instead, as
# a separate project (it is ABI-compatible with MSVC).
option(BUILD_OPENBLAS_CLANG_CL
    "With MSVC on Windows x64 or ARM64, build OpenBLAS with clang-cl to get optimised kernels"
    ON)

option(HIGHS_OPENBLAS_REQUIRE_OPTIMIZED
    "With BUILD_OPENBLAS on Windows x64 or ARM64, fail instead of falling back to generic OpenBLAS kernels when clang-cl or Ninja is unavailable"
    OFF)

# set appropriate BLAS linking information
function(highs_configure_blas_target)
    set(HIGHS_BLAS_TARGET "" PARENT_SCOPE)
    set(HIGHS_BLAS_INCLUDE_DIRS "" PARENT_SCOPE)

    if(OpenBLAS_FOUND AND TARGET OpenBLAS::OpenBLAS)
        set(HIGHS_BLAS_TARGET OpenBLAS::OpenBLAS PARENT_SCOPE)
    elseif(OPENBLAS_LIB)
        set(HIGHS_BLAS_TARGET "${OPENBLAS_LIB}" PARENT_SCOPE)
        set(HIGHS_BLAS_INCLUDE_DIRS "${OPENBLAS_INCLUDE_DIR}" PARENT_SCOPE)
    elseif(TARGET BLAS::BLAS)
        set(HIGHS_BLAS_TARGET BLAS::BLAS PARENT_SCOPE)
    elseif(BLAS_LIBRARIES)
        set(HIGHS_BLAS_TARGET "${BLAS_LIBRARIES}" PARENT_SCOPE)
    endif()
endfunction()

# set appropriate BLAS dependency licensing metadata
function(highs_configure_blas_metadata)
    set(HIGHS_BLAS_COMPILE_DEFINITION "" PARENT_SCOPE)

    # if OpenBLAS is passed directly via BLAS_LIBRARIES, the vendor is not
    # known to CMake, so detect it from the library name
    string(TOLOWER "${BLAS_LIBRARIES}" BLAS_LIBRARIES_LOWER)
    if(BLAS_LIBRARIES_LOWER MATCHES "openblas")
        set(BLA_VENDOR OpenBLAS)
    endif()

    if(OpenBLAS_FOUND OR OPENBLAS_LIB OR BLA_VENDOR MATCHES "OpenBLAS")
        set(HIGHS_BLAS_VENDOR OpenBLAS PARENT_SCOPE)
        set(HIGHS_BLAS_VERSION "${OpenBLAS_VERSION}" PARENT_SCOPE)
        set(HIGHS_BLAS_LICENSE BSD-3-Clause PARENT_SCOPE)
        set(HIGHS_BLAS_COMPILE_DEFINITION HIPO_USES_OPENBLAS PARENT_SCOPE)
    elseif(BLA_VENDOR MATCHES "Intel|MKL")
        set(HIGHS_BLAS_VENDOR "Intel oneMKL" PARENT_SCOPE)
        set(HIGHS_BLAS_VERSION "${MKL_VERSION}" PARENT_SCOPE)
        set(HIGHS_BLAS_LICENSE "Intel Simplified Software License" PARENT_SCOPE)
    elseif(APPLE AND BLA_VENDOR STREQUAL "Apple")
        set(HIGHS_BLAS_VENDOR "Apple Accelerate" PARENT_SCOPE)
        set(HIGHS_BLAS_VERSION "${CMAKE_OSX_DEPLOYMENT_TARGET}" PARENT_SCOPE)
        set(HIGHS_BLAS_LICENSE "Apple SDK license" PARENT_SCOPE)
        set(HIGHS_BLAS_COMPILE_DEFINITION HIPO_USES_APPLE_BLAS PARENT_SCOPE)
    else()
        set(HIGHS_BLAS_VENDOR "${BLA_VENDOR}" PARENT_SCOPE)
        set(HIGHS_BLAS_VERSION unknown PARENT_SCOPE)
        set(HIGHS_BLAS_LICENSE unknown PARENT_SCOPE)
    endif()
endfunction()

# set cmake variables for BLAS for parent scope
macro(highs_export_blas_state)
    foreach(_highs_blas_var
            HIGHS_BLAS_CONFIGURED
            HIGHS_BLAS_TARGET
            HIGHS_BLAS_INCLUDE_DIRS
            HIGHS_BLAS_COMPILE_DEFINITION
            HIGHS_BLAS_VENDOR
            HIGHS_BLAS_VERSION
            HIGHS_BLAS_LICENSE
            BLA_VENDOR)
        if(DEFINED ${_highs_blas_var})
            set(${_highs_blas_var} "${${_highs_blas_var}}" PARENT_SCOPE)
        else()
            unset(${_highs_blas_var} PARENT_SCOPE)
        endif()
    endforeach()
endmacro()

# With MSVC on Windows x64 or ARM64, build OpenBLAS with clang-cl and Ninja as
# a separate project, since MSVC can only build OpenBLAS's generic C kernels,
# which are several times slower; HiGHS itself is still compiled with the main
# compiler. Sets result_var to TRUE on success.
function(highs_build_openblas_clang_cl version result_var)
    set(${result_var} FALSE PARENT_SCOPE)

    if(NOT WIN32)
        return()
    endif()

    # With MSVC, CMAKE_SYSTEM_PROCESSOR reports the host, not the -A target.
    if(MSVC AND CMAKE_CXX_COMPILER_ARCHITECTURE_ID)
        string(TOLOWER "${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}" _target_arch)
    else()
        string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _target_arch)
    endif()
    if(_target_arch MATCHES "^(x64|amd64|x86_64)$")
        # A clang-cl main build already gets the optimised kernels in-tree
        if(NOT CMAKE_C_COMPILER_ID STREQUAL "MSVC")
            return()
        endif()
        set(_arch x64)
        set(_host_arch_regex "^(x64|amd64|x86_64)$")
    elseif(_target_arch MATCHES "^(arm64|aarch64)$")
        set(_arch ARM64)
        set(_host_arch_regex "^(arm64|aarch64)$")
    else()
        return()
    endif()

    set(_fallback_msg "OpenBLAS will be built with the main compiler using generic C kernels, which are several times slower.")
    if(HIGHS_OPENBLAS_REQUIRE_OPTIMIZED)
        set(_fallback_level FATAL_ERROR)
        set(_fallback_msg "HIGHS_OPENBLAS_REQUIRE_OPTIMIZED is ON, so not falling back to generic OpenBLAS kernels.")
    else()
        set(_fallback_level WARNING)
    endif()

    if(NOT BUILD_OPENBLAS_CLANG_CL)
        if(HIGHS_OPENBLAS_REQUIRE_OPTIMIZED)
            message(FATAL_ERROR "BUILD_OPENBLAS_CLANG_CL is OFF. ${_fallback_msg}")
        endif()
        return()
    endif()

    # OpenBLAS runs its getarch tool while it is configured
    string(TOLOWER "${CMAKE_HOST_SYSTEM_PROCESSOR}" _host_arch)
    if(NOT _host_arch MATCHES "${_host_arch_regex}")
        message(${_fallback_level} "Building OpenBLAS with clang-cl for Windows ${_arch} requires a native ${_arch} host. ${_fallback_msg}")
        return()
    endif()

    if(CMAKE_GENERATOR_INSTANCE)
        set(_vs_root "${CMAKE_GENERATOR_INSTANCE}")
    else()
        string(REGEX REPLACE "/VC/Tools/.*$" "" _vs_root "${CMAKE_CXX_COMPILER}")
    endif()

    if(NOT HIGHS_OPENBLAS_C_COMPILER
       AND CMAKE_C_COMPILER_ID STREQUAL "Clang"
       AND CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
        set(HIGHS_OPENBLAS_C_COMPILER "${CMAKE_C_COMPILER}" CACHE FILEPATH
            "clang-cl used to build OpenBLAS on Windows")
    endif()
    find_program(HIGHS_OPENBLAS_C_COMPILER
        NAMES clang-cl
        HINTS "$ENV{LLVM_ROOT}/bin" "$ENV{ProgramFiles}/LLVM/bin"
              "${_vs_root}/VC/Tools/Llvm/${_arch}/bin"
        DOC "clang-cl used to build OpenBLAS on Windows")

    if(CMAKE_GENERATOR MATCHES "Ninja")
        set(HIGHS_OPENBLAS_NINJA "${CMAKE_MAKE_PROGRAM}")
    else()
        find_program(HIGHS_OPENBLAS_NINJA
            NAMES ninja
            HINTS "${_vs_root}/Common7/IDE/CommonExtensions/Microsoft/CMake/Ninja"
            DOC "Ninja used to build OpenBLAS on Windows")
    endif()

    if(NOT HIGHS_OPENBLAS_C_COMPILER OR NOT HIGHS_OPENBLAS_NINJA)
        message(${_fallback_level} "clang-cl and Ninja are needed to build optimised OpenBLAS kernels for Windows ${_arch} "
                "(install the \"C++ Clang Compiler for Windows\" Visual Studio component or LLVM, "
                "or set HIGHS_OPENBLAS_C_COMPILER). ${_fallback_msg}")
        return()
    endif()

    # Match the static/dynamic CRT choice of the main build. OpenBLAS is always
    # built in Release, so only the release runtime variants are used.
    set(_runtime MultiThreadedDLL)
    if(DEFINED CMAKE_MSVC_RUNTIME_LIBRARY AND NOT CMAKE_MSVC_RUNTIME_LIBRARY MATCHES "DLL")
        set(_runtime MultiThreaded)
    endif()

    set(_prefix "${CMAKE_BINARY_DIR}/_deps/openblas-clang")
    set(_install_dir "${_prefix}/install")
    set(_lib "${_install_dir}/lib/openblas.lib")

    if(_arch STREQUAL "x64")
        get_filename_component(_llvm_bin_dir "${HIGHS_OPENBLAS_C_COMPILER}" DIRECTORY)
        find_program(HIGHS_OPENBLAS_LINKER lld-link HINTS "${_llvm_bin_dir}" NO_DEFAULT_PATH)
        find_program(HIGHS_OPENBLAS_AR llvm-lib HINTS "${_llvm_bin_dir}" NO_DEFAULT_PATH)

        # Check that clang-cl can compile and link a program using the GNU
        # inline asm and target attributes that the x64 kernels rely on, so
        # that a broken or too old installation is detected here rather than
        # when OpenBLAS is built.
        set(_probe_dir "${_prefix}/probe")
        file(WRITE "${_probe_dir}/probe.c" [=[
#include <stdio.h>
#include <immintrin.h>
__attribute__((target("avx2,fma"))) static double probe_avx2(const double* x) {
  __m256d v = _mm256_loadu_pd(x);
  v = _mm256_fmadd_pd(v, v, v);
  double r[4];
  _mm256_storeu_pd(r, v);
  return r[0];
}
int main(int argc, char** argv) {
  unsigned int a, b, c, d;
  __asm__ __volatile__("cpuid" : "=a"(a), "=b"(b), "=c"(c), "=d"(d) : "a"(0), "c"(0));
  double x[4] = {1.0, 2.0, 3.0, 4.0};
  printf("%u %f\n", a, argc > 1 ? probe_avx2(x) : 0.0);
  return 0;
}
]=])
        set(_probe_cmd "${HIGHS_OPENBLAS_C_COMPILER}" /nologo /O2 probe.c /Fe:probe.exe)
        if(HIGHS_OPENBLAS_LINKER)
            list(APPEND _probe_cmd -fuse-ld=lld)
        endif()
        execute_process(COMMAND ${_probe_cmd}
            WORKING_DIRECTORY "${_probe_dir}"
            RESULT_VARIABLE _probe_result
            OUTPUT_VARIABLE _probe_output
            ERROR_VARIABLE _probe_output)
        if(NOT _probe_result EQUAL 0)
            message(${_fallback_level} "clang-cl (${HIGHS_OPENBLAS_C_COMPILER}) failed to build a test program. "
                "Set HIGHS_OPENBLAS_C_COMPILER to use another clang-cl. ${_fallback_msg}\n${_probe_output}")
            return()
        endif()

        # DYNAMIC_ARCH selects the kernels for the CPU at runtime. HiPO always
        # runs OpenBLAS with one thread, so build it without its thread pool,
        # and with locking so that it can be called concurrently: a thread pool
        # inside highs_extras.dll can crash at exit, when the DLL is unloaded
        # while its threads are being terminated. Keep CMake's default
        # /DWIN32 /D_WINDOWS, which setting CMAKE_C_FLAGS drops; recent clang
        # turns incompatible pointer types, which some kernels (e.g. the
        # SKYLAKEX prefetch intrinsics) have, into errors.
        set(_arch_cache_args
            -DDYNAMIC_ARCH:BOOL=ON
            -DUSE_THREAD:BOOL=OFF
            -DUSE_LOCKING:BOOL=ON
            "-DCMAKE_C_FLAGS:STRING=/DWIN32 /D_WINDOWS -Wno-error=incompatible-pointer-types -Wno-everything")
        if(HIGHS_OPENBLAS_LINKER)
            list(APPEND _arch_cache_args -DCMAKE_LINKER:FILEPATH=${HIGHS_OPENBLAS_LINKER})
        endif()
        if(HIGHS_OPENBLAS_AR)
            list(APPEND _arch_cache_args -DCMAKE_AR:FILEPATH=${HIGHS_OPENBLAS_AR})
        endif()
        if(NO_AVX512)
            list(APPEND _arch_cache_args -DNO_AVX512:BOOL=ON)
        endif()
    else()
        # There is no runtime CPU detection for ARM64 on Windows (DYNAMIC_ARCH
        # always selects the baseline), so build the ARMV8 kernels directly.
        # As for x64, build without the thread pool, which HiPO never uses and
        # which intermittently segfaults when highs_extras.dll is unloaded at
        # exit, and with locking, since HiPO calls BLAS from several threads.
        set(_arch_cache_args
            -DTARGET:STRING=ARMV8
            -DDYNAMIC_ARCH:BOOL=OFF
            -DUSE_THREAD:BOOL=OFF
            -DUSE_LOCKING:BOOL=ON)
    endif()

    include(ExternalProject)
    include(GNUInstallDirs)

    message(STATUS "Building OpenBLAS ${version} for Windows ${_arch} with ${HIGHS_OPENBLAS_C_COMPILER}")

    ExternalProject_Add(openblas_clang
        GIT_REPOSITORY "https://github.com/OpenMathLib/OpenBLAS.git"
        GIT_TAG "v${version}"
        GIT_SHALLOW TRUE
        PREFIX "${_prefix}"
        UPDATE_DISCONNECTED TRUE
        CMAKE_GENERATOR Ninja
        CMAKE_CACHE_ARGS
            -DCMAKE_BUILD_TYPE:STRING=Release
            -DCMAKE_C_COMPILER:FILEPATH=${HIGHS_OPENBLAS_C_COMPILER}
            -DCMAKE_MAKE_PROGRAM:FILEPATH=${HIGHS_OPENBLAS_NINJA}
            -DCMAKE_MSVC_RUNTIME_LIBRARY:STRING=${_runtime}
            -DCMAKE_INSTALL_PREFIX:PATH=${_install_dir}
            -DCMAKE_INSTALL_LIBDIR:PATH=lib
            -DBUILD_SHARED_LIBS:BOOL=OFF
            -DBUILD_TESTING:BOOL=OFF
            ${_arch_cache_args}
            -DNOFORTRAN:BOOL=ON
            -DONLY_CBLAS:BOOL=ON
            -DNO_LAPACK:BOOL=ON
            -DNO_LAPACKE:BOOL=ON
            -DBUILD_WITHOUT_LAPACK:BOOL=ON
            -DBUILD_DOUBLE:BOOL=ON
            -DBUILD_SINGLE:BOOL=OFF
            -DBUILD_COMPLEX:BOOL=OFF
            -DBUILD_COMPLEX16:BOOL=OFF
        BUILD_BYPRODUCTS "${_lib}"
        LOG_CONFIGURE TRUE
        LOG_BUILD TRUE
        LOG_INSTALL TRUE
        LOG_OUTPUT_ON_FAILURE TRUE)

    # An INTERFACE (rather than IMPORTED) target can be installed and exported
    # alongside highs_extras, which links to it.
    if(NOT TARGET highs_openblas)
        add_library(highs_openblas INTERFACE)
        add_dependencies(highs_openblas openblas_clang)
        target_link_libraries(highs_openblas INTERFACE
            "$<BUILD_INTERFACE:${_lib}>"
            "$<INSTALL_INTERFACE:$<INSTALL_PREFIX>/${CMAKE_INSTALL_LIBDIR}/openblas.lib>")

        install(FILES "${_lib}"
            DESTINATION ${CMAKE_INSTALL_LIBDIR}
            COMPONENT libs)
        install(TARGETS highs_openblas
            EXPORT highs-targets
            COMPONENT libs)
        if(DEFINED HIGHS_BINARY_DIR)
            export(TARGETS highs_openblas
                APPEND FILE "${HIGHS_BINARY_DIR}/highs-targets.cmake")
        endif()
    endif()

    set(${result_var} TRUE PARENT_SCOPE)
endfunction()

# discover BLAS (build if necessary) and set cmake variables for linking and metadata
function(highs_configure_blas)
    if(HIGHS_BLAS_CONFIGURED)
        return()
    endif()

    if(NOT BLAS_ROOT STREQUAL "")
        message(STATUS "BLAS_ROOT is ${BLAS_ROOT}")
    endif()

    set(USE_CMAKE_FIND_BLAS ON)

    if(BUILD_OPENBLAS)
        set(_highs_openblas_version "0.3.34")

        highs_build_openblas_clang_cl(${_highs_openblas_version} _highs_openblas_clang_cl)
        if(_highs_openblas_clang_cl)
            set(OpenBLAS_FOUND TRUE)
            set(OpenBLAS_VERSION "${_highs_openblas_version}")
            set(HIGHS_BLAS_TARGET highs_openblas)
            highs_configure_blas_metadata()

            set(HIGHS_BLAS_CONFIGURED TRUE)
            highs_export_blas_state()
            return()
        endif()

        include(FetchContent)
        set(FETCHCONTENT_QUIET OFF)
        set(FETCHCONTENT_UPDATES_DISCONNECTED ON)
        set(CMAKE_POSITION_INDEPENDENT_CODE ON)
        set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
        set(CMAKE_Fortran_COMPILER OFF)

        # NOTE: FetchContent_MakeAvailable() populates OpenBLAS via add_subdirectory(),
        # not a separate `cmake` invocation, so FetchContent_Declare's CMAKE_ARGS has no
        # effect here (that option only applies to ExternalProject-style population) -
        # it was silently a no-op. Every OpenBLAS build option below is instead a real
        # CACHE variable set in this (shared) scope, so OpenBLAS's own option()/
        # if(DEFINED ...) checks in its CMakeLists.txt/cmake/system.cmake actually see it.

        # Exclude components not used by HiGHS
        set(ONLY_CBLAS ON CACHE BOOL "" FORCE)
        # Since 0.3.31 cblas_?gemm on ARM64/POWER/RISCV64 forwards to the Fortran
        # ?gemv_, which ONLY_CBLAS leaves out unless NOFORTRAN skips f_check
        set(NOFORTRAN ON CACHE BOOL "" FORCE)
        set(NO_LAPACK ON CACHE BOOL "" FORCE)
        set(NO_LAPACKE ON CACHE BOOL "" FORCE)
        set(NO_COMPLEX ON CACHE BOOL "" FORCE)
        set(NO_COMPLEX16 ON CACHE BOOL "" FORCE)
        set(NO_DOUBLE_COMPLEX ON CACHE BOOL "" FORCE)
        set(NO_SINGLE ON CACHE BOOL "" FORCE)

        if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64|armv8|arm"
           AND CMAKE_SIZEOF_VOID_P EQUAL 4
           AND NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^armv7")
            message(FATAL_ERROR "The HiGHS build with OpenBLAS supports 32-bit ARM only on ARMv7 (CMAKE_SYSTEM_PROCESSOR armv7*). \
                    You could try to compile OpenBLAS separately on your machine, see https://github.com/OpenMathLib/OpenBLAS. \
                    Then link with HiGHS by passing the path to the OpenBLAS installation via BLAS_ROOT. \
                    Please don't hesitate to get in touch with us with details about your related issues.")
        endif()

        if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
            # OpenBLAS' DYNAMIC_ARCH kernel objects (and some of its generic,
            # non-per-arch fallback kernels, e.g. kernel/x86_64/dscal.c and
            # common_arm64.h) rely on GNU inline assembly (__asm__ __volatile__,
            # __attribute__) that plain MSVC (cl.exe) cannot parse at all - unlike
            # clang-cl, which accepts it under its GCC-compatibility mode. Rather
            # than silently building a single-target library (which is what
            # happened before this file started actually forwarding these options
            # to OpenBLAS - see the FetchContent_Declare CMAKE_ARGS note above),
            # explicitly pin the portable GENERIC target with DYNAMIC_ARCH off, so
            # the result stays correct (if unoptimized) on any x86_64/ARM64 host
            # regardless of what CPU it happened to be built on.
            message(STATUS "MSVC detected: building OpenBLAS as a single portable GENERIC target (no DYNAMIC_ARCH) since MSVC cannot compile OpenBLAS's GNU-inline-asm kernel objects.")
            set(DYNAMIC_ARCH OFF CACHE BOOL "" FORCE)
            set(TARGET GENERIC CACHE STRING "" FORCE)
        elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^armv7" AND CMAKE_SIZEOF_VOID_P EQUAL 4)
            # DYNAMIC_ARCH has no 32-bit ARM support, so build the ARMv7 (VFPv3 +
            # NEON) kernels. ARMv6 (e.g. Raspberry Pi Zero/1) is rejected above
            message(STATUS "32-bit ARM: building OpenBLAS for TARGET=ARMV7 (no DYNAMIC_ARCH).")
            set(DYNAMIC_ARCH OFF CACHE BOOL "" FORCE)
            set(TARGET ARMV7 CACHE STRING "" FORCE)
        else()
            message(STATUS "Enabling DYNAMIC_ARCH for runtime CPU detection.")
            set(DYNAMIC_ARCH ON CACHE BOOL "" FORCE)
            if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$"
               AND CMAKE_C_COMPILER_ID STREQUAL "GNU"
               AND CMAKE_C_COMPILER_VERSION VERSION_GREATER_EQUAL 10
               AND CMAKE_C_COMPILER_VERSION VERSION_LESS 10.4)
                # OpenBLAS adds the SVE cores (NEOVERSEV1, NEOVERSEN2, ARMV8SVE,
                # A64FX) to DYNAMIC_ARCH from GCC 10, but its NEOVERSEV1/N2
                # kernels need GCC 10.4 and fail to configure with e.g. Debian
                # 11's GCC 10.2. Leave them out: those CPUs then fall back to
                # generic ARMv8 kernels at run time
                message(STATUS "GCC ${CMAKE_C_COMPILER_VERSION} < 10.4: building OpenBLAS DYNAMIC_ARCH without the SVE cores.")
                set(DYNAMIC_LIST "CORTEXA53;CORTEXA57;THUNDERX;THUNDERX2T99;TSV110;EMAG8180;NEOVERSEN1;THUNDERX3T110" CACHE STRING "" FORCE)
            elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$"
                   AND NOT APPLE
                   AND CMAKE_C_COMPILER_ID STREQUAL "Clang"
                   AND CMAKE_C_COMPILER_VERSION VERSION_GREATER_EQUAL 17)
                # OpenBLAS adds the SME cores (ARMV9SME, VORTEXM4) from Clang 17,
                # but their kernels call __arm_tpidr2_save, which only libgcc >= 14
                # or compiler-rt provide: not e.g. Ubuntu 24.04's Clang 18 with
                # GCC 13, where highs_extras then fails to link or load. Leave
                # them out: those CPUs then fall back to generic ARMv8 kernels
                include(CheckCSourceCompiles)
                check_c_source_compiles(
                    "void __arm_tpidr2_save(void);\nint main(void) { __arm_tpidr2_save(); return 0; }"
                    HIGHS_HAVE_ARM_SME_RUNTIME)
                if(NOT HIGHS_HAVE_ARM_SME_RUNTIME)
                    message(STATUS "No __arm_tpidr2_save in the C runtime: building OpenBLAS DYNAMIC_ARCH without the SME cores.")
                    set(DYNAMIC_LIST "CORTEXA53;CORTEXA57;THUNDERX;THUNDERX2T99;TSV110;EMAG8180;NEOVERSEN1;THUNDERX3T110;NEOVERSEV1;NEOVERSEN2;ARMV8SVE;A64FX" CACHE STRING "" FORCE)
                endif()
            endif()
        endif()

        # CMAKE_SIZEOF_VOID_P is 4 for 32-bit and 8 for 64-bit
        if(CMAKE_SIZEOF_VOID_P EQUAL 4)
            message(STATUS "32-bit target detected. Applying 32-bit configuration flags for OpenBLAS.")

            if(UNIX AND NOT APPLE)
                # OpenBLAS' build-time cpuid probe (getarch) reports the host's real
                # (64-bit-capable) microarchitecture (e.g. ZEN), which has no
                # 32-bit-compatible kernel and leaves PREFETCH-related macros undefined,
                # breaking assembly of the 32-bit kernels (e.g. gemm_kernel_2x4_sse3.S /
                # gemm_kernel_4x4_sse3.S). Pin a generic 32-bit-safe default target, and
                # set BINARY=32 so OpenBLAS's own cmake/system.cmake also passes
                # -DNO_AVX{,2,512} to the getarch probe itself (its CMAKE_SIZEOF_VOID_P
                # fallback check for this is broken - see system.cmake's GETARCH_FLAGS
                # setup). DYNAMIC_ARCH still dispatches to better kernels at runtime.

                # message(STATUS "Pinning OpenBLAS TARGET=PRESCOTT for 32-bit Linux build to avoid cpuid misdetection.")
                # set(TARGET PRESCOTT CACHE STRING "" FORCE)

                set(BINARY 32 CACHE STRING "" FORCE)
            endif()

            set(INTERFACE64 0 CACHE STRING "" FORCE)
        endif()

        # OpenBLAS' DYNAMIC_ARCH CMake build repeatedly mis-scopes AVX512-gated macros
        # (e.g. HAVE_AVX512F leaking into generic kernel objects, like kernel/arm/sum.c's
        # ssum_k/dsum_k, that are compiled without a matching -mavx512f flag), which both
        # clang and gcc reject as a hard error. This reproduces across unrelated hosts/
        # toolchains (Skylake register spills were only one manifestation), so always
        # disable AVX512 for Linux builds of OpenBLAS rather than special-casing Skylake.
        if(UNIX AND NOT APPLE)
            message(STATUS "Disabling AVX512 in OpenBLAS (unreliable with DYNAMIC_ARCH's CMake build).")
            set(NO_AVX512 ON CACHE BOOL "Build OpenBLAS without AVX512" FORCE)
        endif()

        if(UNIX AND NOT APPLE AND NOT CMAKE_SIZEOF_VOID_P EQUAL 4
           AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)$")
            # OpenBLAS' CMake build (kernel/CMakeLists.txt's build_core()) sets
            # -mavx2 for DYNAMIC_ARCH's AVX2 cores (HASWELL, ZEN, EXCAVATOR, ...)
            # but never adds -mfma, even though those cores' C-level packing/copy
            # routines are meant to run with AVX2+FMA3 to match their hand-written
            # assembly GEMM kernels. The Makefile build (what Debian/Ubuntu and
            # vcpkg ship) does set it. Measured impact on a Haswell-dispatching
            # host: ~35% slower without it. Shadow CMAKE_C_FLAGS locally (no
            # CACHE) so this only reaches the OpenBLAS subbuild below and reverts
            # once this function returns - HiGHS's own targets must stay runnable
            # on any x86_64 host regardless of FMA support.
            message(STATUS "Adding -mfma for OpenBLAS's AVX2 DYNAMIC_ARCH kernels (missing from its CMake build).")
            set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -mfma")
        endif()

        set(OPENBLAS_BUILD_TYPE "Release" CACHE STRING "Build type for OpenBLAS" FORCE)

        if(NOT DEBUG_MEMORY STREQUAL "Off")
            # OpenBLAS's own CMake build (getarch's compiler probe in particular,
            # see cmake/prebuild.cmake) compiles a throwaway test program with
            # whatever CMAKE_<LANG>_FLAGS_<CONFIG> is in scope, but does not
            # forward the matching sanitizer runtime to the link step it uses to
            # link that program, so the probe fails with undefined references to
            # e.g. __tsan_func_entry. OpenBLAS is vendored/third-party code we
            # don't sanitize anyway, so strip the sanitizer flags HiGHS added to
            # these variables just for fetching/building it here; this is a
            # function-local shadow (no CACHE), so it reverts automatically once
            # highs_configure_blas() returns and has no effect on HiGHS's own
            # targets.
            message(STATUS "DEBUG_MEMORY=${DEBUG_MEMORY}: building OpenBLAS without sanitizer instrumentation")
            foreach(_highs_blas_flags_var
                    CMAKE_C_FLAGS_DEBUG
                    CMAKE_C_FLAGS_RELWITHDEBINFO
                    CMAKE_CXX_FLAGS_DEBUG
                    CMAKE_CXX_FLAGS_RELWITHDEBINFO
                    CMAKE_EXE_LINKER_FLAGS_DEBUG
                    CMAKE_EXE_LINKER_FLAGS_RELWITHDEBINFO
                    CMAKE_SHARED_LINKER_FLAGS_DEBUG
                    CMAKE_SHARED_LINKER_FLAGS_RELWITHDEBINFO)
                string(REGEX REPLACE "-f(no-)?sanitize[-=][A-Za-z0-9,-]+" "" ${_highs_blas_flags_var} "${${_highs_blas_flags_var}}")
                set(${_highs_blas_flags_var} "${${_highs_blas_flags_var}}")
            endforeach()
        endif()

        if(DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION)
            set(_highs_blas_ipo_backup "${CMAKE_INTERPROCEDURAL_OPTIMIZATION}")
        endif()
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF CACHE BOOL "" FORCE)

        if(BUILD_DOTNET)
            # The NuGet package ships only libhighs_extras, so link OpenBLAS
            # into it (as on Windows). Function-local, so HiGHS stays shared.
            set(BUILD_SHARED_LIBS OFF)
        endif()

        message(CHECK_START "Fetching OpenBLAS")
        list(APPEND CMAKE_MESSAGE_INDENT "  ")
        FetchContent_Declare(
                openblas
                GIT_REPOSITORY "https://github.com/OpenMathLib/OpenBLAS.git"
                GIT_TAG        "v${_highs_openblas_version}"
                GIT_SHALLOW TRUE
                UPDATE_COMMAND git reset --hard
        )
        FetchContent_MakeAvailable(openblas)
        get_property(all_targets DIRECTORY ${openblas_SOURCE_DIR} PROPERTY BUILDSYSTEM_TARGETS)
        message(STATUS "OpenBLAS targets: ${all_targets}")

        foreach(_lapacke_target LAPACKE genlapacke)
            if(TARGET ${_lapacke_target})
                set_target_properties(${_lapacke_target} PROPERTIES EXCLUDE_FROM_ALL TRUE)
            endif()
        endforeach()

        set_property(DIRECTORY ${openblas_SOURCE_DIR}
                PROPERTY CTEST_EXCLUDE_FROM_MAIN TRUE)

        if(ALL_TESTS)
            set(BUILD_TESTING ON CACHE BOOL "" FORCE)
        endif()

        if(DEFINED _highs_blas_ipo_backup)
            set(CMAKE_INTERPROCEDURAL_OPTIMIZATION "${_highs_blas_ipo_backup}" CACHE BOOL "" FORCE)
        endif()

        list(POP_BACK CMAKE_MESSAGE_INDENT)
        message(CHECK_PASS "fetched")

        if(TARGET openblas)
            get_target_property(_openblas_aliased openblas ALIASED_TARGET)
            if(_openblas_aliased)
                set(_openblas_target ${_openblas_aliased})
                message(STATUS "OpenBLAS is an alias for: ${_openblas_target}")
            else()
                set(_openblas_target openblas)
            endif()
        elseif(TARGET openblas_static)
            set(_openblas_target openblas_static)
        elseif(TARGET openblas_shared)
            set(_openblas_target openblas_shared)
        else()
            message(FATAL_ERROR "OpenBLAS target not found")
        endif()

        if(NOT DEFINED OpenBLAS_VERSION OR OpenBLAS_VERSION STREQUAL "")
            message(STATUS "OpenBLAS_VERSION not reported; using ${_highs_openblas_version}")
            set(OpenBLAS_VERSION "${_highs_openblas_version}")
        endif()

        set(OpenBLAS_FOUND TRUE)
        set(HIGHS_BLAS_TARGET ${_openblas_target})
        highs_configure_blas_metadata()

        set(HIGHS_BLAS_CONFIGURED TRUE)
        highs_export_blas_state()
        return()
    endif()

    if(NOT USE_CMAKE_FIND_BLAS)
        if(WIN32)
            if(NOT (BLAS_ROOT STREQUAL ""))
                message(STATUS "Looking for blas in ${BLAS_ROOT}")
                set(OpenBLAS_ROOT ${BLAS_ROOT})
                message(STATUS "OpenBLAS_ROOT is ${OpenBLAS_ROOT}")
                find_package(OpenBLAS CONFIG NO_DEFAULT_PATH)

                if(OpenBLAS_FOUND)
                    message(STATUS "OpenBLAS CMake config path: ${OpenBLAS_DIR}")
                else()
                    message(STATUS "OpenBLAS not found in ${BLAS_ROOT}")
                endif()
            endif()

            if((BLAS_ROOT STREQUAL "") OR (NOT OpenBLAS_FOUND))
                message(STATUS "Looking for blas")
                find_package(OpenBLAS REQUIRED)

                if(OpenBLAS_FOUND)
                    if(TARGET OpenBLAS::OpenBLAS)
                        message(STATUS "OpenBLAS CMake config path: ${OpenBLAS_DIR}")
                    elseif(OPENBLAS_LIB)
                        message(STATUS "Linking against OpenBLAS via raw library: ${OPENBLAS_LIB}")
                    endif()
                else()
                    message(FATAL_ERROR "No BLAS library found")
                endif()
            endif()
        elseif(NOT APPLE)
            # If a BLAS install was specified, try to find it first
            if(NOT (BLAS_ROOT STREQUAL ""))
                message(STATUS "Looking for blas in ${BLAS_ROOT}")

                find_library(OPENBLAS_LIB
                        NAMES openblas
                        HINTS "${BLAS_ROOT}/lib"
                        NO_DEFAULT_PATH)

                if(OPENBLAS_LIB)
                    message(STATUS "Found OpenBLAS library at ${OPENBLAS_LIB}")
                else()
                    find_library(BLAS_LIB
                            NAMES blas
                            HINTS "${BLAS_ROOT}/lib"
                            NO_DEFAULT_PATH)

                    if(BLAS_LIB)
                        message(STATUS "Found BLAS library at ${BLAS_LIB}")
                    else()
                        message(STATUS "Did not find blas library at ${BLAS_ROOT}")
                        message(STATUS "Attempting default locations search")
                    endif()
                endif()
            endif()

            if((BLAS_ROOT STREQUAL "") OR (NOT OPENBLAS_LIB AND NOT BLAS_LIB))
                find_library(OPENBLAS_LIB
                        NAMES openblas
                        HINTS "${BLAS_ROOT}/lib")

                if(OPENBLAS_LIB)
                    message(STATUS "Found OpenBLAS library at ${OPENBLAS_LIB}")
                else()
                    find_library(BLAS_LIB
                            NAMES blas
                            HINTS "${BLAS_ROOT}/lib")

                    if(BLAS_LIB)
                        message(STATUS "Found BLAS library at ${BLAS_LIB}")
                    else()
                        message(FATAL_ERROR "No BLAS library found")
                    endif()
                endif()
            endif()
        endif()
    else()
        if(NOT BLAS_LIBRARIES AND NOT BLA_VENDOR)
            find_package(OpenBLAS CONFIG)
            # OpenBLAS 0.3.29+ generates a config that assumes the library is in
            # <prefix>/lib, so on multiarch systems (e.g. Ubuntu 26.04) it points
            # at /usr/lib/lib/libopenblas.so: ignore it and use FindBLAS instead
            if(OpenBLAS_FOUND AND NOT TARGET OpenBLAS::OpenBLAS)
                foreach(_highs_openblas_lib ${OpenBLAS_LIBRARIES})
                    if(NOT EXISTS "${_highs_openblas_lib}")
                        message(STATUS "Ignoring OpenBLAS CMake config in ${OpenBLAS_DIR}: ${_highs_openblas_lib} does not exist")
                        set(OpenBLAS_FOUND FALSE)
                        break()
                    endif()
                endforeach()
            endif()

            if(OpenBLAS_FOUND)
                message(STATUS "OpenBLAS CMake config path: ${OpenBLAS_DIR}")

                # Ubuntu's OpenBLASConfig.cmake sets OpenBLAS_LIBRARIES, not OPENBLAS_LIB
                if(NOT OPENBLAS_LIB AND OpenBLAS_LIBRARIES)
                    set(OPENBLAS_LIB ${OpenBLAS_LIBRARIES})
                    set(OPENBLAS_INCLUDE_DIR ${OpenBLAS_INCLUDE_DIRS})
                endif()
            endif()
        endif()

        if(NOT OpenBLAS_FOUND)
            if(NOT BLA_VENDOR AND NOT BLAS_LIBRARIES)
                if(APPLE)
                    set(BLA_VENDOR Apple)
                elseif(LINUX)
                    set(BLA_VENDOR OpenBLAS)
                elseif(WIN32)
                    set(BLA_VENDOR OpenBLAS)
                endif()

                find_package(BLAS QUIET)
                if(BLAS_FOUND)
                    message(STATUS "Using BLAS library: ${BLAS_LIBRARIES}")
                    if(BLAS_INCLUDE_DIRS)
                        message(STATUS "BLAS include dirs: ${BLAS_INCLUDE_DIRS}")
                    endif()
                else()
                    unset(BLA_VENDOR)
                endif()
            else()
                if(BLA_VENDOR)
                    message(STATUS "Specified BLA_VENDOR: ${BLA_VENDOR}")
                endif()
                if(BLAS_LIBRARIES)
                    message(STATUS "Specified BLAS_LIBRARIES: ${BLAS_LIBRARIES}")
                endif()

                if(BLA_VENDOR MATCHES "Intel|MKL")
                    find_package(MKL CONFIG REQUIRED)
                endif()
            endif()

            # try libblas on linux
            if(LINUX AND NOT BLAS_FOUND)
                find_package(BLAS QUIET)
                if(BLAS_FOUND)
                    message(STATUS "Using BLAS library: ${BLAS_LIBRARIES}")
                    if(BLAS_INCLUDE_DIRS)
                        message(STATUS "BLAS include dirs: ${BLAS_INCLUDE_DIRS}")
                    endif()
                endif()
            endif()

            if(NOT BLAS_FOUND)
                find_package(BLAS REQUIRED)

                if(BLAS_FOUND)
                    message(STATUS "Using BLAS library: ${BLAS_LIBRARIES}")
                    if(BLAS_INCLUDE_DIRS)
                        message(STATUS "BLAS include dirs: ${BLAS_INCLUDE_DIRS}")
                    endif()
                else()
                    message(FATAL_ERROR "No BLAS library found!")
                endif()
            endif()
        endif()
    endif()

    set(HIGHS_BLAS_CONFIGURED TRUE)
    highs_configure_blas_target()
    highs_configure_blas_metadata()
    highs_export_blas_state()
endfunction()

# configure the given target for linking to BLAS
function(highs_link_blas target_name)
    if(NOT HIGHS_BLAS_CONFIGURED)
        message(FATAL_ERROR "Ensure highs_configure_blas() called before highs_link_blas(${target_name}).")
    endif()

    target_compile_definitions(${target_name} PRIVATE ${HIGHS_BLAS_COMPILE_DEFINITION})
    target_compile_definitions(${target_name} PRIVATE HIGHS_BLAS_VENDOR="${HIGHS_BLAS_VENDOR}")
    target_compile_definitions(${target_name} PRIVATE HIGHS_BLAS_VERSION="${HIGHS_BLAS_VERSION}")
    target_compile_definitions(${target_name} PRIVATE HIGHS_BLAS_LICENSE="${HIGHS_BLAS_LICENSE}")

    if(NOT HIGHS_BLAS_TARGET)
        message(FATAL_ERROR "BLAS not found for ${target_name}.")
    endif()

    if(BUILD_OPENBLAS AND NOT TARGET "${HIGHS_BLAS_TARGET}")
        message(FATAL_ERROR "OpenBLAS target not found for ${target_name}.")
    endif()

    # PRIVATE: a shared highs_extras is loaded at run time, so a consumer never
    # links to its BLAS, and a static one still passes BLAS on for linking only
    target_link_libraries(${target_name} PRIVATE ${HIGHS_BLAS_TARGET})

    if(HIGHS_BLAS_INCLUDE_DIRS)
        target_include_directories(${target_name} PRIVATE ${HIGHS_BLAS_INCLUDE_DIRS})
    endif()
endfunction()

# Lets highs-config.cmake make available the BLAS that a static highs_extras
# passes on to the consumer's link. Nothing is needed for a shared highs_extras,
# a library path, or highs_openblas, which HiGHS exports.
function(highs_export_blas_dependency)
    set(_dependency "")
    if(NOT BUILD_SHARED_EXTRAS_LIB)
        if(HIGHS_BLAS_TARGET STREQUAL "BLAS::BLAS")
            set(_dependency "if(NOT BLA_VENDOR)\n  set(BLA_VENDOR \"${BLA_VENDOR}\")\nendif()\n")
            # FindBLAS takes a library given by the user without searching for
            # one, but only from the cache: it clears the normal variable
            if(DEFINED CACHE{BLAS_LIBRARIES})
                string(APPEND _dependency
                    "set(BLAS_LIBRARIES \"${BLAS_LIBRARIES}\" CACHE STRING \"BLAS library HiGHS was built with\")\n")
            endif()
            string(APPEND _dependency "find_dependency(BLAS)\n")
        elseif(HIGHS_BLAS_TARGET STREQUAL "OpenBLAS::OpenBLAS")
            set(_dependency "find_dependency(OpenBLAS CONFIG HINTS \"${OpenBLAS_DIR}\")\n")
        elseif(BUILD_OPENBLAS AND NOT HIGHS_BLAS_TARGET STREQUAL "highs_openblas")
            # Built by FetchContent: installed with its own CMake package next to
            # the one for HiGHS, whereas a build tree gets it from the export below
            string(CONCAT _dependency
                "if(EXISTS \"\${CMAKE_CURRENT_LIST_DIR}/../OpenBLAS/OpenBLASConfig.cmake\")\n"
                "  find_dependency(OpenBLAS CONFIG NO_DEFAULT_PATH PATHS \"\${CMAKE_CURRENT_LIST_DIR}/../OpenBLAS\")\n"
                "endif()\n")
            export(TARGETS ${HIGHS_BLAS_TARGET}
                APPEND FILE "${HIGHS_BINARY_DIR}/highs-targets.cmake")
        endif()
    endif()

    set(_file "${HIGHS_BINARY_DIR}/highs-blas-dependency.cmake")
    file(WRITE "${_file}" "${_dependency}")
    install(FILES "${_file}"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/highs"
        COMPONENT Devel)
endfunction()

# A macro so that PARENT_SCOPE reaches the top level, which configures highs.pc
macro(highs_export_blas_pkgconfig)
    if(NOT BUILD_SHARED_EXTRAS_LIB AND NOT BUILD_SHARED_LIBS)
        # shortcut: BLAS entry only for Accelerate and a system OpenBLAS, add others when someone links them through pkg-config
        if(HIGHS_BLAS_VENDOR STREQUAL "Apple Accelerate")
            set(HIGHS_PC_LIBS_PRIVATE "${HIGHS_PC_LIBS_PRIVATE} -framework Accelerate" PARENT_SCOPE)
        # Only library paths set with -D are visible here, and may have no openblas.pc
        elseif(HIGHS_BLAS_VENDOR STREQUAL "OpenBLAS" AND NOT BUILD_OPENBLAS
                AND NOT OPENBLAS_LIB AND NOT DEFINED CACHE{BLAS_LIBRARIES})
            set(HIGHS_PC_REQUIRES_PRIVATE "${HIGHS_PC_REQUIRES_PRIVATE} openblas" PARENT_SCOPE)
        endif()
    endif()
endmacro()
