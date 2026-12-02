#### [CSharp](@id csharp)

#### Build from source

There is a C# example code in `examples/call_highs_from_csharp.cs`. From the HiGHS root directory, run

``` bash
cmake -S. -Bbuild -DCSHARP=ON
```

If a CSharp compiler is available, this builds the example using CMake and generates a binary in the build directory (`build/bin/csharpexample`).

#### [NuGet](@id nuget)

The nuget package Highs.Native is on https://www.nuget.org, at https://www.nuget.org/packages/Highs.Native/.

It can be added to your C# project with `dotnet`

```shell
dotnet add package Highs.Native --version 1.16.1
```

The nuget package contains runtime libraries for

* `win-x64`
* `win-x86`
* `linux-x64`
* `linux-arm64`
* `linux-arm`
* `macos-x64`
* `macos-arm64`

Details for building locally can be found in `nuget/README.md`. Many thanks to Markus-Ludwig Wermer and the team at MENTZ GmbH for the NuGet packaging support!

#### C# API

The C# API can be called directly. Here are observations on calling the HiGHS C# API from C#:

 * The file `HiGHS/highs/interfaces/highs_csharp_api.cs` contains all the PInvoke you need.
 * Make sure, that the native HiGHS library (`highs.dll`, `libhighs.dll`,
   `libhighs.so`, ... depending on your platform) can be found at runtime. How
   to do this is platform dependent, copying it next to your C# executable
   should work in most cases. You can use msbuild for that. On linux, installing
   HiGHS system wide should work.
 * Make sure that all dependencies of the HiGHS library can be found, too. For
   example, if HiGHS was build using `Visual C++` make sure that the
   `MSVCRuntime` is installed on the machine you want to run your application
   on.
 * Depending on the name of your HiGHS library, it might be necessary to change
   the constant "highslibname". See [document](https://learn.microsoft.com/en-us/dotnet/standard/native-interop/cross-platform)
   on writing cross platform P/Invoke code if necessary.
 * Call the Methods in `highs_csharp_api.cs` and have fun with HiGHS.

This is the normal way to call plain old C from C# with the great simplification
that you don't have to write the PInvoke declarations yourself.

#### Cancel a solve

Pass a `CancellationToken` to `solver.run(token)` and call `Cancel()` on its
`CancellationTokenSource` to request an interrupt, for example from another
thread. HiGHS checks the token periodically during simplex, IPM, MIP, QP and
HiPDLP solves; cuPDLP-C does not check it. A solve can finish before reaching
an interrupt check.

Wait for `run` to return before reading results or disposing the solver. When
HiGHS acts on the request, `run` returns `HighsStatus.kWarning` and
`GetModelStatus()` returns `HighsModelStatus.kInterrupt`. If
`solver.getInfo().PrimalSolutionStatus` is `HighsSolutionStatus.kFeasible`, use
`solver.getSolution()` to retrieve the primal solution. For a MIP this is the
incumbent at interruption.

If you compile the wrapper separately against a 32-bit Windows HiGHS library
built with `STDCALL=ON`, define `HIGHS_STDCALL` when compiling the C# wrapper.

