# [GPU acceleration](@id gpu)

From HiGHS v1.10.0, its first order primal-dual LP (PDLP) solver
[cuPDLP-C](https://github.com/COPT-Public/cuPDLP-C) can be run on an
NVIDIA GPU under Linux and Windows. However, to achieve this, CUDA
utilities must be installed and HiGHS must be built locally using
CMake, as described below.

The native HiPDLP solver additionally supports AMD GPUs through
[ROCm](https://rocm.docs.amd.com/) / HIP, and Apple GPUs through
[Metal](https://developer.apple.com/metal/).

Whether HiPDLP (and cuPDLP-C) runs on the CPU or on a GPU is fixed at
build time: the GPU backend is only compiled with `-DHIPDLP_HIP=ON`
(AMD, HiPDLP only), `-DHIPDLP_METAL=ON` (Apple, HiPDLP only) or
`-DCUPDLP_GPU=ON` (NVIDIA, HiPDLP and cuPDLP-C). The runtime [__solver__](@ref option-solver) option selects
the *solver*, not the *device*: on a build without GPU support,
`solver = "hipdlp"` still runs, but on the CPU. Conversely, on a GPU
build, HiPDLP cannot fall back to the CPU: if no GPU is available at
run time, the solve returns with an error.

### PDLP: A health warning

First order solvers for LP are still very much "work in
progress". Although impressive results have been reported, these are
often to lower accuracy than is achieved by simplex and interior point
solvers, have been obtained using top-of-the-range GPUs, and not
achieved for all problem classes. Note that, due to PDLP using
relative termination conditions, a solution deemed optimal by PDLP may
not be accepted as optimal by HiGHS. The user should consider the
infeasibility data returned by [HighsInfo](@ref HighsInfo) to decide
whether the solution is acceptable to them.

PDLP works in double precision, except on Apple GPUs (see below), and
each iteration is cheap, so a GPU
only pays off for large LPs. For small LPs, the cost of launching GPU
kernels dominates, and HiPDLP on a GPU can be slower than on the
CPU.

#### Termination criteria

Although the PDLP solver may report that it has terminated with an
optimal solution, HiGHS may identify that the solution returned by
PDLP is not optimal. As discussed in [HiGHS feasibility and optimality
tolerances](@ref kkt), this is due to PDLP using relative termination
criteria and (unlike interior point solvers) not satisfying
feasibility to high accuracy.

If you use the HiGHS PDLP solver, in the first instance it is
recommended that you increase the feasibility and optimality
tolerances to `1e-4`, since this will result in the algorithm
terminating much sooner. There are multiple feasibility and optimality
tolerances, but all will be set to the value of the
[`kkt_tolerance`](@ref option-kkt-tolerance) option (if it differs
from its default value of `1e-7`) so this is recommended in the first
instance.

### Requirements

CMake, plus a CUDA Toolkit (for NVIDIA GPUs) or a ROCm installation
(for AMD GPUs). HiGHS must be built locally with CMake.

For NVIDIA GPUs, a [CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit)
installation is required, along with the matching NVIDIA
driver. Please install both following the instructions on NVIDIA's
website. Make sure the CUDA compiler `nvcc` is installed by running

```
nvcc --version
```

For AMD GPUs, [ROCm](https://rocm.docs.amd.com/) 10.0 or newer is
required instead.

For Apple GPUs, macOS on Apple silicon is required, with the Xcode
Command Line Tools. Metal has no double precision, so on Apple GPUs
HiPDLP stores its data in double precision but computes with pairs of
single precision numbers. This gives about 48 bits of precision,
rather than the 53 bits of double precision, and the range of single
precision: values below about `1e-22` lose precision, and since norms
square the entries of vectors, entries beyond about `1e19` make them
overflow. This is ample for the scaled LPs and the tolerances that
PDLP is used with.

### Build HiGHS with GPU support

For NVIDIA GPUs, see [Building HiGHS with NVidia GPU support](@ref
gpu-build).

For AMD GPUs, see [Building HiGHS with AMD GPU support](@ref
gpu-build-amd).

For Apple GPUs, see [Building HiGHS with Apple GPU support](@ref
gpu-build-apple).
