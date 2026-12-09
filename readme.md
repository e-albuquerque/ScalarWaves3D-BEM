# Modernized Computer Code for Three-Dimensional Scalar Wave Propagation using Quadratic Elements (QUADTHSH)

[![Fortran](https://img.shields.io/badge/Language-Fortran%202008-734f96?logo=fortran)](https://fortran-lang.org/)
[![Python](https://img.shields.io/badge/Language-Python%203-3776ab?logo=python)](https://python.org/)
[![OpenMP](https://img.shields.io/badge/Parallel-OpenMP-blue)](https://www.openmp.org/)
[![LAPACK](https://img.shields.io/badge/Solver-LAPACK%20ZGESV-orange)](https://netlib.org/lapack/)
[![Gmsh](https://img.shields.io/badge/Mesh-Gmsh%20%2F%20meshio-teal)](https://gmsh.info/)
[![License](https://img.shields.io/badge/License-MIT%20%2F%20Academic-green)]()

This repository contains a didactic, modernized **Fortran 2008 / OpenMP / LAPACK** implementation of **QUADTHSH** (*Program 6*): a **Boundary Element Method (BEM)** solver using isoparametric quadratic surface elements (`quad9` and `tri6`) for three-dimensional time-harmonic scalar wave propagation (3D Helmholtz equation — acoustics, anti-plane SH waves, and dynamic potential problems), originally presented by José Dominguez:

> **Dominguez, J. (1993)**. *Boundary Elements in Dynamics*. Computational Mechanics Publications & Elsevier Applied Science, Southampton & Boston (Sections 3.2, 3.4, and 3.5).

Designed as an educational codebase for students learning the Boundary Element Method, the solver is extensively commented and paired with a complete **Gmsh + Python** pre- and post-processing pipeline.

---

## 🚀 Modernization Highlights

The legacy fixed-form Fortran 77 implementation ([`quadthsh_legacy.for`](quadthsh_legacy.for)) was completely re-engineered into idiomatic, free-form **Fortran 2008** ([`quadthsh.f90`](quadthsh.f90)):

1. **Modular Architecture & Structured Control Flow**:
   - Organized into seven cohesive modules inside [`quadthsh.f90`](quadthsh.f90):
     - `bem_constants`: Standard 64-bit precision (`real64`), physical/mathematical constants, and Gauss–Legendre quadrature tables.
     - `bem_types`: Derived types (`bem_model_t`, `elem_gauss_data_t`) encapsulating mesh topology, boundary conditions, and precomputed quadrature data.
     - `bem_geometry`: Biquadratic 9-node quadrilateral (`quad9`) and 6-node triangular (`tri6`) shape functions, surface tangent cross-product normals/Jacobians ($\mathbf{n} = (\mathbf{t_1} \times \mathbf{t_2}) / \lVert \mathbf{t_1} \times \mathbf{t_2} \rVert$), and parallel Gauss-point precomputation.
     - `bem_kernels`: 3D Helmholtz ($u^{\ast}$, $q^{\ast}$) and static Laplace ($q_s^{\ast}$) fundamental solutions, regular Gauss integration, and Lachat–Watson polar sub-triangle singular integration (analytically canceling the $1/r$ weak singularity).
     - `bem_assembly`: Explicit separation between assembling the global influence matrices $[H]$ and $[G]$ and applying boundary conditions ($[H]\lbrace u \rbrace = [G]\lbrace q \rbrace \Rightarrow [A]\lbrace x \rbrace = \lbrace b \rbrace$).
     - `bem_solver`: Explicit Fortran 2008 `interface` to LAPACK's `ZGESV` complex dense linear solver.
     - `bem_io_and_postproc`: `newunit`-based file I/O, internal-point evaluation, and tracked-node spectral response exporter.
   - Complete elimination of `COMMON` blocks, implicit typing (`implicit none` everywhere), and arithmetic `IF` / `GO TO` statements.
2. **Dynamic Memory Allocation (`allocatable`)**:
   - Replaces all hardcoded static array bounds (previously limited to `NX=100, NNE=50` and at most 5 elements per node in `KE(5, NX)`) with runtime allocations tailored to the exact mesh and frequency list, cleanly deallocated upon completion.
3. **OpenMP Multi-Threaded Parallelism**:
   - Parallelizes Gauss-point geometry precomputation across boundary elements.
   - Parallelizes the assembly of $[H]$ and $[G]$ over boundary collocation nodes (`!$omp parallel do schedule(dynamic)`), using thread-private row buffers (`h_row`) to eliminate race conditions, locking overhead, and column-major false sharing.
   - Parallelizes potential evaluation across internal domain points.
4. **High-Performance Linear Algebra (LAPACK `ZGESV`)**:
   - Solves the dense, non-symmetric complex system $[A]\lbrace x \rbrace = \lbrace b \rbrace$ via LAPACK `ZGESV` ($P A = L U$ factorization with partial pivoting and Level-3 BLAS block updates).
5. **Portable Standard 64-Bit Precision**:
   - Uses Fortran 2008 `iso_fortran_env` (`real64` / `complex(real64)`) directly in source code without relying on non-standard compiler precision flags.
6. **Gmsh & Python Pre/Post-Processing Pipeline**:
   - Parametric 3D OpenCASCADE transfinite quadratic mesh generation ([`cube.geo`](cube.geo)).
   - Automated `meshio` reader ([`preproc.py`](preproc.py)) with node-ordering permutation from Gmsh `quad9` ordering `[0, 1, 2, 3, 4, 5, 6, 7, 8]` to Dominguez's counterclockwise integration ordering `[0, 4, 1, 5, 2, 6, 3, 7, 8]`, automatic monitor-node detection, and 3D surface entity plotting.
   - Automated spectral comparison against the exact 1D Helmholtz analytical solution ([`posproc.py`](posproc.py)).

![QUADTHSH Program Flowchart](diagrama_graphviz.png)

---

## 📂 Repository Structure

```text
ScalarWaves3D/
├── quadthsh.f90          # Modern Fortran 2008 + OpenMP + LAPACK BEM solver
├── quadthsh_legacy.for   # Original Fortran 77 reference code (Dominguez Program 6)
├── Makefile              # Cross-platform GNU Make / mingw32-make build configuration
├── cube.geo              # Gmsh OpenCASCADE geometry and transfinite quad9 mesh script
├── cube.msh              # Generated 3D quadratic surface mesh (Gmsh MSH 4.1)
├── input_data.py         # Wave velocity and Physical Surface boundary conditions
├── preproc.py            # Preprocessor: reads .msh, writes cube6b.dat & cube_faces.png
├── posproc.py            # Postprocessor: reads disp_trac.dat & plots analytical comparison
├── flowchart.py          # Graphviz generator for the solver execution flowchart
├── RunCodes.ipynb        # Interactive Jupyter Notebook with theoretical notes & workflow
├── cube6b.dat            # BEM solver input file generated by preproc.py
├── cube6b.out            # Detailed BEM output (nodes, elements, fluxes, internal points)
├── disp_trac.dat         # Tracked node frequency response table (u and q vs. omega)
├── diagrama_graphviz.png # Solver architecture flowchart diagram
├── cube_faces.png        # 3D mesh visualization colored by Gmsh Physical Entities
├── result_plot.png       # Dynamic response comparison: 3D BEM vs. 1D Analytical
└── readme.md             # Project documentation
```

---

## 📐 Mathematical Formulation

Time-harmonic scalar wave propagation in a homogeneous 3D domain $\Omega$ with boundary $\Gamma$ and wave speed $c$ is governed by the **Helmholtz equation**:

$$
\nabla^{2} u(\mathbf{x}) + k^{2} u(\mathbf{x}) = 0, \qquad k = \frac{\omega}{c}
$$

where $u(\mathbf{x})$ is the complex scalar potential (or anti-plane displacement), $\omega$ is the angular frequency, and $k$ is the wavenumber. Applying Green's second identity yields the **Boundary Integral Equation (BIE)** for a source/collocation point $\boldsymbol{\xi} \in \Gamma$:

$$
c(\boldsymbol{\xi}) u(\boldsymbol{\xi}) + \int_{\Gamma} q^{\ast}(\boldsymbol{\xi}, \mathbf{x}) u(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x}) = \int_{\Gamma} u^{\ast}(\boldsymbol{\xi}, \mathbf{x}) q(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x})
$$

where $q(\mathbf{x}) = \frac{\partial u}{\partial n}(\mathbf{x})$ is the outward normal flux (surface traction), and the 3D time-harmonic fundamental solutions are:

$$
u^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{e^{-i k r}}{4\pi r}, \qquad q^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{\partial u^{\ast}}{\partial n} = \frac{(-i k r - 1) e^{-i k r}}{4\pi r^{2}} \frac{\partial r}{\partial n}, \qquad r = \lVert \mathbf{x} - \boldsymbol{\xi} \rVert
$$

Free-term diagonal coefficients $H_{ii}$ (which include the geometric jump term $c(\boldsymbol{\xi_i})$ at smooth faces, edges, and corners) are computed indirectly by subtracting the static Laplace normal derivative kernel $q_s^{\ast} = -\frac{1}{4\pi r^{2}}\frac{\partial r}{\partial n}$ (constant-potential condition). Discretizing $\Gamma$ into $N_e$ quadratic elements produces $[H]\lbrace u \rbrace = [G]\lbrace q \rbrace$, which after applying Dirichlet ($u = \bar{u}$, `KODE = 0`) and Neumann ($q = \bar{q}$, `KODE = 1`) boundary conditions forms the dense complex system $[A]\lbrace x \rbrace = \lbrace b \rbrace$.

---

## ⚙️ Prerequisites & Compilation

### Prerequisites
- **GFortran** (GCC 10+ with Fortran 2008 & OpenMP support)
- **LAPACK & BLAS** libraries (`-llapack -lblas`)
- **GNU Make** (`mingw32-make` on Windows MSYS2 / `make` on Linux)
- **Python 3.10+** with `numpy`, `matplotlib`, `meshio`, and `gmsh` (plus `graphviz` if regenerating `diagrama_graphviz.png`)

#### Windows Setup (MSYS2 UCRT64):
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran \
          mingw-w64-ucrt-x86_64-lapack \
          mingw-w64-ucrt-x86_64-make
```

#### Ubuntu / Debian Setup:
```bash
sudo apt-get update
sudo apt-get install gfortran liblapack-dev libblas-dev make python3-venv
```

#### Python Virtual Environment (`.venv`):
```powershell
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\pip install numpy matplotlib meshio gmsh
# Linux / macOS:
# ./.venv/bin/pip install numpy matplotlib meshio gmsh
```

### Compiling the Fortran Solver

Use `mingw32-make` on Windows (or `make` on Linux/WSL):

```powershell
mingw32-make                 # Optimized OpenMP + LAPACK build (-std=f2008 -O3 -fopenmp)
mingw32-make debug           # Debug build with bounds/NaN checks (-fcheck=all -fbacktrace)
mingw32-make serial          # Sequential build without OpenMP (for speedup comparison)
mingw32-make clean           # Remove executable (quadthsh.exe) and .mod / .o files
mingw32-make help            # List all available Makefile targets
```

---

## 🔬 Benchmark Problem: Cube under Prescribed Uniform Flux

The code is validated against the classic 3D scalar wave benchmark in **Dominguez (1993, Section 3.5, Figures 3.10–3.12)**:

- **Geometry**: Cubic domain $[0, L]^{3}$ with side length $L = 6\text{ m}$.
- **Material Property**: Wave propagation velocity $c = 100\text{ m/s}$.
- **Boundary Conditions** (configured in [`input_data.py`](input_data.py) and [`cube.geo`](cube.geo)):
  - **Excited Face (`sup6`, $y = 6\text{ m}$)**: Uniform prescribed normal flux $q_0 = 50$ (`type = 1`).
  - **Clamped Face (`sup5`, $y = 0\text{ m}$)**: Prescribed zero potential $u = 0$ (`type = 0`).
  - **Insulated Lateral Faces (`sup1` at $z = 6\text{ m}$, `sup3` at $z = 0\text{ m}$, `sup2` at $x = 0\text{ m}$, `sup4` at $x = 6\text{ m}$)**: Zero normal flux $q = 0$ (`type = 1`).
- **Current Mesh Discretization** ([`cube.geo`](cube.geo) with `Transfinite Curve = 4`):
  - **54** quadratic 9-node Lagrangian quadrilateral boundary elements (`quad9`, $3 \times 3 = 9$ elements per face).
  - **218** boundary collocation nodes.
  - **1** internal evaluation point at $(3, 3, 3)\text{ m}$.
  - **Tracked boundary node**: Node `211` at $(3, 3, 6)\text{ m}$ ($y = 3\text{ m} = L/2$).
  - **Spectral sweep**: **100** frequencies linearly spaced in $\omega \in [0, 200]\text{ rad/s}$ ($\omega / \omega_1 \in [0, 7.64]$).

### Exact 1D Analytical Solution & Resonance Frequencies

Along the propagation axis $y \in [0, L]$, the exact time-harmonic 1D Helmholtz response is:

$$
u(y, \omega) = \frac{q_0}{k \cos(k L)} \sin(k y), \qquad k = \frac{\omega}{c}
$$

At the excited face ($y = L$), this reduces to $u(L, \omega) = \frac{q_0}{k}\tan(k L)$. Undamped natural resonance frequencies occur when $\cos(k L) = 0$ (corresponding to $L = \frac{(2n - 1)\lambda}{4}$):

$$
\omega_n = \frac{(2n - 1)\pi c}{2 L}, \qquad n = 1, 2, 3, \ldots \quad \Rightarrow \quad \omega_1 = \frac{100\pi}{12} \approx 26.18\text{ rad/s}
$$

Higher odd harmonics occur at $3\omega_1 \approx 78.54\text{ rad/s}$, $5\omega_1 \approx 130.90\text{ rad/s}$, and $7\omega_1 \approx 183.26\text{ rad/s}$.

---

## 🏃 Workflow & Execution

### 1. Generate Mesh & Preprocess Input
Generate `cube.msh` from `cube.geo` and run [`preproc.py`](preproc.py) to write [`cube6b.dat`](cube6b.dat) and render [`cube_faces.png`](cube_faces.png):

```powershell
.\.venv\Scripts\python -c "import gmsh; gmsh.initialize(); gmsh.open('cube.geo'); gmsh.model.mesh.generate(2); gmsh.write('cube.msh'); gmsh.finalize()"
.\.venv\Scripts\python preproc.py
```

![3D Boundary Mesh Faces](cube_faces.png)

### 2. Run the Parallel BEM Solver
Execute via `mingw32-make` (or invoke `.\quadthsh.exe` directly, optionally passing custom filenames `.\quadthsh.exe [input.dat] [output.out] [disp_trac.dat]`):

```powershell
mingw32-make run             # Uses all available OpenMP CPU threads
mingw32-make run THREADS=4   # Fixes execution to 4 OpenMP threads
```

On an 8-thread CPU, the full **100-frequency sweep** on the 218-node / 54-element quadratic mesh completes in **~1.5 seconds**, producing:
- [`cube6b.out`](cube6b.out): Complete boundary potential, element nodal fluxes, and internal point results for every frequency.
- [`disp_trac.dat`](disp_trac.dat): 7-column spectral response table for the monitored node (`FREQUENCY`, `RE_DISP`, `IM_DISP`, `ABS_DISP`, `RE_TRAC`, `IM_TRAC`, `ABS_TRAC`).

### 3. Post-Processing & Analytical Validation
Run [`posproc.py`](posproc.py) to print the pointwise relative error table and generate [`result_plot.png`](result_plot.png):

```powershell
.\.venv\Scripts\python posproc.py
```

---

## 📈 Validation Results

The dynamic potential/displacement amplitude $|u|$ at the monitored node $(3, 3, 6)\text{ m}$ ($Y = 3\text{ m}$) is compared against the exact 1D analytical Helmholtz solution across $\omega / \omega_{1} \in [0, 7.64]$:

![Dynamic Response Comparison: 3D BEM vs 1D Analytical Solution](result_plot.png)

### Key Observations:
- **Static limit ($\omega \to 0$)**: Converges to the exact static linear potential $u(y = 3\text{ m}, 0) = q_{0} \cdot y = 150.0$ (`149.9998` in 3D BEM — relative error `< 0.0002%`).
- **Resonance capture ($\omega / \omega_{1} = 1, 3, 5, 7$)**: With 9 quadratic `quad9` elements per face (54 elements total), all four undamped resonance asymptotes up to $\omega = 200\text{ rad/s}$ ($\omega_{1} \approx 26.18$, $3\omega_{1} \approx 78.54$, $5\omega_{1} \approx 130.90$, and $7\omega_{1} \approx 183.26\text{ rad/s}$) align closely with the analytical poles.
- **Nodal anti-resonance ($\omega / \omega_{1} = 4$)**: Accurately reproduces the standing-wave node $|u(L/2)| = 0$ at $k L = 2\pi$ ($\omega \approx 104.72\text{ rad/s}$).

---

## 📖 Reference

* **Dominguez, J.** (1993). *Boundary Elements in Dynamics*. Computational Mechanics Publications, Southampton & Boston / Elsevier Applied Science, London & New York. ISBN: 1-85312-258-0.
