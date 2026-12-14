# cfd_solvers_cpp
C++ CFD: finite-volume solvers for hyperbolic conservation laws (Euler) in 1D and on 2D unstructured meshes.

The array types are my own rather than Eigen's, by design: they're where I work through value semantics, ownership, and expression templates. Next step: a rule-of-zero Array2D over an owning Storage<T>, whose storage layer can later swap in CUDA device memory. Eigen is used for small dense inverses. Planned: end-to-end GPU acceleration, adaptive mesh refinement, and an adjoint formulation for inverse design.


## Build and run

Needs a C++17 compiler, make, and [Eigen](https://eigen.tuxfamily.org) (header-only).

| System | Install |
|---|---|
| Ubuntu / WSL | `sudo apt install g++ make pkg-config libeigen3-dev` |
| macOS | `xcode-select --install && brew install eigen pkg-config` |
| Windows | use WSL (above), or MSYS2 UCRT64: `pacman -S make mingw-w64-ucrt-x86_64-{gcc,eigen3,pkgconf}` |

```bash
make            # or: make EIGEN_INC=/path/to/eigen3
./run/Euler2D   # run from the repo root: reads project.grid and project.bcmap; writes output/ and log/
```


# 2-D unstructured mesh

Here is shocked flow entering a box and reflecting off the sides:

![Internal shock reflection](pics/internal_shock_reflection.png)

* van Albada limiter
* Roe flux


# 1-D 

Here is the Shock Tube solution computed with the 1D solver of this code:

![ShockTube1D](pics/ShockTube1D.png)

* minmod limiter
* Roe flux
