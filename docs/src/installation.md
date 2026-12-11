# Install HiGHS

## Compile from source

HiGHS uses CMake as build system, and requires at least version
3.15. Details about building from source using CMake can be found in `HiGHS/cmake/README.md`.

When building from a source archive without a `.git` directory, the git hash reported by HiGHS is `n/a`. To set it, pass `-DHIGHS_BUILD_GITHASH=<sha>` to CMake, or `--config-settings=cmake.define.HIGHS_BUILD_GITHASH=<sha>` when building `highspy` with pip. In a git checkout, `git describe` is used instead.

### Bazel build

Alternatively, building with Bazel is supported for Bazel-based projects. To build HiGHS, from the root directory, run

```
bazel build //...
```

## Install via a package manager

HiGHS can be installed using a package manager in the cases of
[`Julia`](@ref HiGHS.jl), [`Python`](@ref python-getting-started), [`CSharp`](@ref nuget) and [`Rust`](@ref Rust).

Note, that HiGHS is available via apt on Linux. For simplex, ipx and the MIP and QP solvers, the execution should be as expected. We advise users not to use HiPO from the apt installation, the Metis version linked there is not thread safe. If you consider using HiPO, please use the binaries linked below, compilation from source or the python wrapper.

## Precompiled Binaries

Precompiled static binaries are available at https://github.com/ERGO-Code/HiGHS/releases.

Additionally, there is one package containing shared libraries for Windows x64.

The `*-mit` binary packages contain HiGHS and are MIT-licenced.
The `*-apache` binary packages contain HiGHS with HiPO and are Apache-licenced, due to the licensing of the dependencies of HiPO. For more information, see [THIRD_PARTY_NOTICES.md](https://github.com/ERGO-Code/HiGHS/blob/master/THIRD_PARTY_NOTICES.md).

If you have any questions or requests for more platforms and binaries, please get in touch with us at hello@highs.dev.

To install a precompiled binary, download and extract the archive corresponding to your Operating System and architecture, the executable is located at `/bin/highs`.

## HiGHS with HiPO

HiGHS does not have any external dependencies, however, the new interior point solver HiPO uses BLAS. At the moment HiPO is optional and can be enabled via CMake.

### External ordering heuristics

HiPO also relies on a fill-reducing ordering heuristic. HiGHS includes the source code of Metis, AMD and RCM, three open-source ordering heuristics. Their source code is built with HiGHS, so there is no need to install them separately. In particular, there is no need to have Metis installed separately, as in previous versions of HiPO. These source codes can be found in extern/metis, extern/amd, extern/rcm, together with the respective license files. Notice that the HiGHS source code is MIT licensed. However, if you build HiGHS with HiPO support, then libhighs and the HiGHS executables are licensed Apache 2.0, due to the presence of Metis and AMD.

### [BLAS](@id install-blas)

On MacOS no BLAS installation is required because HiPO uses [Apple Accelerate](https://developer.apple.com/accelerate/) by default.

On Windows and Linux, you can either compile OpenBLAS at configure time using the option `-DBUILD_OPENBLAS=ON` (`OFF` by default) or compile BLAS using the instructions below.

#### MacOS

To build HiPO on MacOS, run
```
cmake -S. -B build -DHIPO=ON
```

#### Linux and Windows: Compile OpenBLAS at configure time

```
cmake -S. -B build -DHIPO=ON -DBUILD_OPENBLAS=ON
```

##### [Windows: clang-cl](@id install-blas-clang-cl)

MSVC can only compile OpenBLAS's generic C kernels, not the optimised ones, which makes HiPO several times slower. `clang-cl`, the MSVC-compatible driver of Clang, can compile them, and its libraries can be linked into an MSVC build. So, on Windows x64 and ARM64, HiGHS builds OpenBLAS separately with `clang-cl` and Ninja, while HiGHS itself is still compiled with MSVC. On x64, OpenBLAS then selects the best kernels for the CPU at runtime.

`clang-cl` is included in the Visual Studio component "C++ Clang Compiler for Windows" and in [LLVM](https://github.com/llvm/llvm-project/releases) for Windows. Ninja is included in Visual Studio's "C++ CMake tools for Windows" component.

Related CMake options:
- `-DHIGHS_OPENBLAS_C_COMPILER=<path to clang-cl>` selects a specific `clang-cl`.
- `-DBUILD_OPENBLAS_CLANG_CL=OFF` builds OpenBLAS with MSVC instead.
- If `clang-cl` or Ninja cannot be found, HiGHS warns and builds OpenBLAS with MSVC. With `-DHIGHS_OPENBLAS_REQUIRE_OPTIMIZED=ON`, this is a configure error instead.

If HiGHS itself is compiled with `clang-cl`, for example with `cmake -S. -B build -G Ninja -DCMAKE_C_COMPILER=clang-cl -DCMAKE_CXX_COMPILER=clang-cl -DHIPO=ON -DBUILD_OPENBLAS=ON`, OpenBLAS is built with the same compiler as part of the HiGHS build.

#### Linux and Windows: Link with BLAS installatied on your machine

On Linux, libblas and libopenblas are supported. We recommend libopenblas for its better performance, and it is found by default if available on the system. Install with

```
sudo apt update
sudo apt install libopenblas-dev
```

To build HiPO, run
```
cmake -S. -B build -DHIPO=ON
```

On Windows, OpenBLAS is required. It could be installed via [vcpkg](https://learn.microsoft.com/en-us/vcpkg/get_started/overview) with

```
vcpkg install openblas[threads]:x64-windows-static
```

Note, that `[threads]` is required for HiPO.

On Windows, you also need to specify the path to OpenBLAS. If it was installed with vcpkg as suggested above, add the path to `vcpkg.cmake` to the CMake flags, e.g.
```
cmake -S. -B build -DHIPO=ON -DCMAKE_TOOLCHAIN_FILE="C:/vcpkg/scripts/buildsystems/vcpkg.cmake"
```

##### Windows: OpenBLAS from vcpkg, built with clang-cl

vcpkg's standard Windows triplets, such as `x64-windows-static`, build OpenBLAS with MSVC. That gives only the generic kernels, which make HiPO several times slower (see [Windows: clang-cl](@ref install-blas-clang-cl)). HiGHS therefore provides the triplets `x64-windows-static-clang` and `arm64-windows-static-clang` in `cmake/vcpkg-triplets`. They are the same as `x64-windows-static` and `arm64-windows-static`, except that the ports are built with `clang-cl`, which is searched for on `PATH`, in the default LLVM install location, and in Visual Studio installs with the "C++ Clang Compiler for Windows" component. HiGHS itself can still be compiled with MSVC.

On x64, the triplet builds OpenBLAS for the CPU of the build machine, so the resulting library may not run on a machine with an older CPU.

When HiGHS is configured with `-DHIGHS_VCPKG=ON`, these triplets are used by default on Windows x64 and ARM64 if `clang-cl` is found. Add `-DHIGHS_VCPKG_CLANG_CL=OFF` to use `x64-windows-static` or `arm64-windows-static` instead.

To use the triplets with your own vcpkg setup, e.g.
```
vcpkg install openblas[threads]:x64-windows-static-clang --overlay-triplets=<HiGHS>/cmake/vcpkg-triplets --host-triplet=x64-windows-static-clang
cmake -S. -B build -DHIPO=ON -DCMAKE_TOOLCHAIN_FILE="C:/vcpkg/scripts/buildsystems/vcpkg.cmake" -DVCPKG_TARGET_TRIPLET=x64-windows-static-clang -DVCPKG_OVERLAY_TRIPLETS=<HiGHS>/cmake/vcpkg-triplets -DCMAKE_MSVC_RUNTIME_LIBRARY="MultiThreaded$<$<CONFIG:Debug>:Debug>"
```
OpenBLAS needs a copy of itself for the host as a build tool, so using the same triplet for the host means that copy is not also built with MSVC.

##### Path to BLAS

To specify explicitly which BLAS vendor to look for, `BLA_VENDOR` could be set in CMake, e.g. `-DBLA_VENDOR=Apple` or `-DBLA_VENDOR=OpenBLAS`. Alternatively, to specify which BLAS library to use, set `BLAS_LIBRARIES` to the full path of the library e.g. `-DBLAS_LIBRARIES=/path_to/libopenblas.so`.

When `BLAS_LIBRARIES` is used, HiGHS can only tell which vendor provides BLAS from the library name: if the name contains "openblas" (in any case), the library is treated as OpenBLAS. This matters for performance, because HiPO runs OpenBLAS in serial (see [BLAS threads](@ref parallel-blas-threads)). If OpenBLAS is provided under a different name, also set `-DBLA_VENDOR=OpenBLAS`.

### Using HiPO in your own application

By default, the dependencies of HiPO are built into a separate shared library, `highs_extras`, which HiGHS loads when it runs. This applies even if HiGHS itself is a static library, so linking `highs.lib` or `libhighs.a` is not enough to make HiPO available: your application must also be able to find the shared library. If it cannot, setting `solver=hipo` fails with an error that gives the reason, and the `solver` option is left unchanged.

To choose the folder that `highs_extras` is loaded from, call
```cpp
Highs::initializeExtras("<folder containing highs_extras>", false);
```
or, from C, `Highs_initializeExtras("<folder containing highs_extras>", 0)`, or, from C#, `HighsLpSolver.initializeExtras("<folder containing highs_extras>", false)`, once, before HiPO is first used. The folder is UTF-8 encoded and, on Windows, must be an absolute path (the C# method makes it absolute). From C#, call it before creating a `HighsLpSolver`, since the first solver may already trigger the default search. If the folder is empty and the second argument is true, the default locations described below are searched; if the second argument is false, nothing is loaded. Only the first call attempts to load the library: later calls return its result, whatever their arguments. These methods do nothing when the extras are linked statically.

If neither method is called, HiGHS searches the default locations when HiPO is first used.

On Windows, `cmake --install` places `highs_extras.dll` in the `bin` folder of the install directory. Copy it next to your application's `.exe` and distribute it with your application. For security, `PATH` and the current folder are not searched: by default only the folder of the application's `.exe` and the Windows system folder are searched. Any DLL that `highs_extras.dll` depends on, such as `openblas.dll`, must also be in one of these folders or, if `Highs::initializeExtras` is given a folder, in that folder. If one is missing, the error says that the module could not be found, even when `highs_extras.dll` is present.

On Linux, `libhighs_extras.so` must be next to `libhighs.so`, as it is after `cmake --install`, or on the runtime library search path, for example through `LD_LIBRARY_PATH`. On MacOS, `libhighs_extras.dylib` must be in the same folder as the binary that contains HiGHS.

The Python package `highspy` loads `highs_extras` only from the installed `highspy-extras` package, so no call to `initializeExtras` is needed.

To link everything into your application instead, so that no shared library is needed, build with
```
cmake -S. -B build -DHIPO=ON -DBUILD_OPENBLAS=ON -DBUILD_SHARED_EXTRAS_LIB=OFF -DBUILD_SHARED_LIBS=OFF
```
and link `highs`, `highs_extras` and `openblas`. If you did not use `-DBUILD_OPENBLAS=ON`, link your BLAS library instead of `openblas`.


## [Building HiGHS with NVidia GPU support](@id gpu-build)

HiGHS must be built, from the root directory, with

```
cmake -S. -Bbuild -DCUPDLP_GPU=ON
cmake --build build --parallel
```

This uses [FindCUDAToolkit](https://cmake.org/cmake/help/latest/module/FindCUDAToolkit.html) to find a CUDA installation locally. For more details on HiGHS with CMake, see `HiGHS/cmake/README.md`.


#### Find CUDA

If CUDA is not found automatically, there is an extra option `-DCUPDLP_FIND_CUDA=ON`, to be used with `-DCUPDLP_GPU=ON`, which instead uses `cuPDLP-C`'s `FindCUDAConf.cmake`.

This requires the environment variable `CUDA_HOME` to be set to the directory with the CUDA installation. Having set this, run

```
cmake -S. -Bbuild -DCUPDLP_GPU=ON -DCUPDLP_FIND_CUDA=ON
cmake --build build --parallel
```

to build HiGHS.

### Bazel build with CUDA

Alternatively, for Bazel run

```
bazel build //... --//:cupdlp_gpu
```

It may be necessary to also specify the architecture, e.g.

```
bazel build //... --//:cupdlp_gpu --@rules_cuda//cuda:archs=sm_89
```

## [Building HiGHS with AMD GPU support](@id gpu-build-amd)

The native HiPDLP solver can also run on an AMD GPU using
[ROCm](https://rocm.docs.amd.com/) / HIP. This requires ROCm 10.0 or
newer, which provides the HIP compiler and the hipBLAS and hipSPARSE
libraries. The supported GPU architectures are `gfx908` and newer, such
as `gfx908` for MI100, `gfx90a` for MI200, `gfx942` for MI300,
`gfx950` for MI350, and recent Radeon cards. CMake 3.21 or newer is
needed.

CMake finds the HIP compiler through the `bin` directory of ROCm, which
must be in your `PATH`. Set `ROCM_PATH` as well when ROCm is not in
`/opt/rocm`, for instance for a tarball extracted in your home directory.

```
export ROCM_PATH=/opt/rocm
export PATH=$ROCM_PATH/bin:$PATH
```

Then, from the root directory, build HiGHS with

```
cmake -S. -Bbuild -DHIPDLP_HIP=ON
cmake --build build --parallel
```

By default, CMake compiles the HIP device code for the GPUs it finds
on the build machine. On a machine without the target GPU, such as a
login node or a container, or to build for several GPUs, set
`CMAKE_HIP_ARCHITECTURES` to their `gfx` targets, separated by
semicolons

```
cmake -S. -Bbuild -DHIPDLP_HIP=ON -DCMAKE_HIP_ARCHITECTURES="gfx90a;gfx942"
```

The `gfx` target of a GPU is the `TARGET_GRAPHICS_VERSION` printed by
`amd-smi static --asic`.

By default the host C/C++ sources are compiled with the system compiler,
such as GCC, and only the HIP device code with the compiler of ROCm. To
build the whole of HiGHS with the ROCm toolchain instead, point CMake
at `amdclang` and `amdclang++`. The link then also uses `lld` from ROCm,
which is faster and needs less memory than the default linker.

```
cmake -S. -Bbuild -DHIPDLP_HIP=ON \
  -DCMAKE_C_COMPILER=amdclang -DCMAKE_CXX_COMPILER=amdclang++
```

How the solver and the device are chosen at run time is described in
[GPU acceleration](@ref gpu). To check that HiPDLP runs on the GPU,
solve one of the test LPs of the repository with it

```
./build/bin/highs --solver hipdlp check/instances/afiro.mps
```

The log then names the GPU and reports an optimal solution

```
Using HiPDLP first order PDLP solver on a GPU
HIP device: <name of the AMD GPU>
...
Model status        : Optimal
```

The example `call_highs_hipdlp`, also registered as the ctest
`cxx_examples_call_highs_hipdlp`, does the same check and verifies the
result.

## [Building HiGHS with Apple GPU support](@id gpu-build-apple)

The native HiPDLP solver can also run on the GPU of an Apple silicon
Mac using [Metal](https://developer.apple.com/metal/). This needs
macOS and the Xcode Command Line Tools, which provide the Metal
framework. The Metal kernels are compiled when HiPDLP first runs, so
the Metal toolchain of Xcode is not needed.

From the root directory, build HiGHS with

```
cmake -S. -Bbuild -DHIPDLP_METAL=ON
cmake --build build --parallel
```

Metal has no double precision, so HiPDLP computes with about 48 bits of
precision on Apple GPUs, as described in [GPU acceleration](@ref gpu).

To check that HiPDLP runs on the GPU, solve one of the test LPs of the
repository with it

```
./build/bin/highs --solver hipdlp check/instances/afiro.mps
```

The log then names the GPU and reports an optimal solution

```
Using HiPDLP first order PDLP solver on a GPU
Metal device: <name of the Apple GPU>
...
Model status        : Optimal
```
