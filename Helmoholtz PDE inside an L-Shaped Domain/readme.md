# Inhomogeneous Helmholtz PDE Solutions inside an L-Shaped Domain

A **Julia** implementation of the **Finite Element Method (FEM)**, **Krylov subspace solvers**, **Overlapping Schwarz Domain Decomposition**, and **Geometric Multigrid** preconditioning for solving the 2D inhomogeneous Helmholtz equation on an L-shaped domain.

This project was developed for the course **Advanced Scientific Calculations** at the **Democritus University of Thrace (DUTH)**. Full theoretical background, algorithm derivations, and solver benchmarks are provided in the accompanying paper: [`Zikos Ioannis, 58906, Inhomogeneous Helmholtz PDE solutions inside an L-shaped Domain.pdf`](./Zikos%20Ioannis,%2058906,%20Inhomogeneous%20Helmholtz%20PDE%20solutions%20inside%20an%20L-shaped%20Domain.pdf).

---

## Mathematical Formulation

The code solves the 2D inhomogeneous Helmholtz boundary value problem with homogeneous Dirichlet boundary conditions on the non-convex L-shaped domain $\Omega = ([-1, 1] \times [-1, 1]) \setminus (0, 1]^2$:

$$\nabla^2 u(x, y) + k^2 u(x, y) = f(x, y) \quad \text{in } \Omega, \qquad u(x, y) = 0 \quad \text{on } \partial\Omega$$

- **$k$**: Wavenumber (default `k = 10.0`; setting $k \to 0$ recovers the Poisson equation).
- **$f(x, y)$**: Source term defined as two localized 2D Gaussian peaks centered at $(-0.5, 0.5)$ and $(0.5, -0.5)$ with width $s = 0.05$.
- **Discretization**: The domain $\Omega$ is partitioned into 3 unit-square subdomains and meshed with uniform bilinear ($Q_1$) isoparametric quadrilateral elements (`Lmesh`, `QuadFEM_Matrices`), evaluated using 3-point Gauss–Legendre quadrature (`DGQ_leg`) to assemble the sparse linear system $K u = F$.

---

## Sample Results & Visualizations

### Effect of Wavenumber $k$ on Wave Propagation
As the wavenumber $k$ increases, the solution transitions from smooth source-dominated peaks (Poisson limit) to multi-peak oscillatory standing waves across the L-shaped domain:

<table>
  <tr>
    <td align="center" width="33%">
      <img src="./images/wave_propagation_low_k.jpg" alt="Low wavenumber solution" width="100%" />
      <br /><sub><b>Low Wavenumber (Poisson-like)</b></sub>
    </td>
    <td align="center" width="33%">
      <img src="./images/wave_propagation_mid_k.jpg" alt="Medium wavenumber Helmholtz solution" width="100%" />
      <br /><sub><b>Intermediate Wavenumber</b></sub>
    </td>
    <td align="center" width="33%">
      <img src="./images/wave_propagation_high_k.jpg" alt="High wavenumber Helmholtz solution" width="100%" />
      <br /><sub><b>High Wavenumber</b></sub>
    </td>
  </tr>
</table>

### Mesh Discretization & Overlapping Domain Decomposition
The L-shaped geometry is discretized into structured quadrilateral nodes and split into 3 overlapping square subdomains for the Schwarz Additive Preconditioner:

<table>
  <tr>
    <td align="center" width="38%">
      <img src="./images/l_domain_mesh.png" alt="Physical Mesh Nodes of L-Shape Domain" width="100%" />
      <br /><sub><b>Structured L-Shaped Mesh (<code>PlotDomain</code>)</b></sub>
    </td>
    <td align="center" width="62%">
      <img src="./images/subdomain_overlaps.png" alt="Overlapping Subdomains on L-Shape Mesh" width="100%" />
      <br /><sub><b>Overlapping Subdomains (<code>PlotDomainOverlaps</code>)</b></sub>
    </td>
  </tr>
</table>

---

## Numerical Solvers & Preconditioners

All numerical methods are implemented from scratch inside the local `MyFunctions` Julia package:

| Method | Function | Description |
| :--- | :--- | :--- |
| **Sparse Direct LU** | `LU_Solver` | Sparse forward/backward substitution using UMFPACK LU factorization with row scaling and permutations (also comparable against Julia's native `K \ F`). |
| **Conjugate Gradient (CG)** | `Conj_Grad` | Unpreconditioned iterative Conjugate Gradient solver. |
| **Restarted GMRES** | `GMRes` | Generalized Minimal Residual method using Modified Gram–Schmidt Arnoldi (`Arnoldi_ModGM`). |
| **Schwarz Additive Preconditioner (SAP)** | `SubdomainOverlap_Matrices`, `pcdSAP` | Overlapping domain decomposition across the 3 subdomains with configurable overlap width $H$ elements and pre-factorized local matrices. |
| **SAP-Preconditioned CG** | `pcdCG` | Conjugate Gradient accelerated with the Schwarz Additive Preconditioner (active by default in `Main.jl`). |
| **SAP-Preconditioned GMRES** | `pcdGMRes` | Restarted GMRES accelerated with SAP (`pcdArnoldi`, `pcdSAP_vector_interface_wrapper`). |
| **Multigrid-Preconditioned SAP + CG** | `MGpcdCG` | Combines CG with a Schwarz preconditioner (`MGpcdSAP`) where each subdomain solve is approximated by a geometric **Multigrid V-cycle** (`MG_Vcycle`, `build_mg_hierarchy`, `bilinearRnP`) using damped Jacobi smoothing, bilinear prolongation, transpose restriction, and Galerkin coarse operators ($A_c = R A P$). |

<p align="center">
  <img src="./images/multigrid_vcycle.png" alt="Geometric Multigrid V-Cycle Scheme" width="360" />
  <br /><sub><b>Geometric Multigrid V-Cycle Hierarchy (Smoothing <code>s</code>, Restriction <code>r</code>, Coarse Solve <code>e</code>, Prolongation <code>p</code>)</b></sub>
</p>

---

## Project Structure

```text
Helmoholtz PDE inside an L-Shaped Domain/
├── Main.jl                    # Main driver script: mesh, assembly, solver selection & plots
├── Project.toml               # Top-level Julia environment specification
├── Manifest.toml              # Locked dependency versions
├── images/                    # Extracted figures for README documentation
├── MyFunctions/               # Local Julia package containing all solvers & utilities
│   ├── Project.toml
│   └── src/
│       ├── MyFunctions.jl                 # Module entry point and exports
│       ├── Lmesh.jl                       # Structured L-shaped domain mesh generator
│       ├── QuadFEM_Matrices.jl            # Q1 quadrilateral FEM sparse assembly & BCs
│       ├── DGQ_leg.jl                     # 2D Gauss-Legendre numerical quadrature
│       ├── SubdomainOverlap_Matrices.jl   # Overlapping subdomain extraction
│       ├── LU_Solver.jl                   # Custom sparse LU solver
│       ├── Conj_Grad.jl                   # Conjugate Gradient
│       ├── GMRes.jl / Arnoldi_ModGM.jl    # Restarted GMRES & Modified Gram-Schmidt Arnoldi
│       ├── pcdSAP.jl / pcdCG.jl           # Schwarz Additive Preconditioner & PCG
│       ├── pcdGMRes.jl / pcdArnoldi.jl    # SAP-preconditioned GMRES
│       ├── MGLevel.jl / MGHier_Setup.jl   # Multigrid hierarchy data structures & setup
│       ├── build_mg_hierarchy.jl          # Coarsening & Galerkin coarse matrix assembly
│       ├── bilinearRnP.jl                 # Bilinear prolongation & transpose restriction
│       ├── MG_Vcycle.jl / MGpcdSAP.jl     # V-cycle smoother/solver & MG Schwarz wrapper
│       ├── MGpcdCG.jl                     # Multigrid-SAP preconditioned CG
│       ├── PlotDomain.jl                  # 2D physical mesh visualization
│       ├── PlotDomainOverlaps.jl          # Subdomain overlap visualization
│       └── PlotSolutionAnimation.jl       # 3D animated wave propagation surface plot
└── Zikos Ioannis, 58906, Inhomogeneous Helmholtz PDE solutions inside an L-shaped Domain.pdf
```

---

## Installation & Usage

### Prerequisites
- **Julia** (v1.11 or newer recommended; tested with `GLMakie` 0.11.8).
- Note: `Main.jl` also imports `BenchmarkTools` and `PrettyTables` (in addition to the packages tracked in `Project.toml` / `MyFunctions/Project.toml`). If they are not installed in your global Julia environment, install them once via:
  ```julia
  using Pkg
  Pkg.add(["BenchmarkTools", "PrettyTables"])
  ```

### Running the Simulation
1. Clone the repository and navigate to this project folder:
   ```bash
   git clone https://github.com/johnzik/Scientific_Computing.git
   cd "Scientific_Computing/Helmoholtz PDE inside an L-Shaped Domain"
   ```
2. Run `Main.jl`:
   ```bash
   julia Main.jl
   ```
   On startup, `Main.jl` automatically calls `Pkg.activate(@__DIR__)` and `Pkg.instantiate()` to configure the environment and load the local `MyFunctions` package.

### Switching Solvers & Parameters
Open [`Main.jl`](./Main.jl) to adjust simulation parameters or toggle between solvers:
- **Mesh & PDE parameters**: `step1` (mesh spacing, default `0.01`), `k` (wavenumber, default `10.0`), `s` (Gaussian source width, default `0.05`).
- **Domain Decomposition & Multigrid**: `H` (subdomain overlap in elements, default `40`), `num_mg_levels`, `nPre`, `nPost`, `omega`.
- **Solver selection**: Uncomment the desired solver line inside the `@time "Solving time"` block in `Main.jl` (`K1 \ F_global1`, `LU_Solver`, `Conj_Grad`, `GMRes`, `pcdGMRes`, `pcdCG`, or `MGpcdCG`).

---

## Outputs

After a successful run, the terminal prints assembly/solve timings and convergence diagnostics, and `GLMakie` opens three interactive visualization windows:
1. **Meshed L-Shaped Domain** (`PlotDomain`) — 2D plot of all physical mesh nodes.
2. **Overlapping Subdomains** (`PlotDomainOverlaps`) — 3-panel plot highlighting each of the three subdomains and its overlap region.
3. **Wave Propagation Animation** (`PlotSolutionAnimation`) — 3D surface animation of the time-harmonic solution $\operatorname{Re}\!\left(u(x, y)e^{i\omega t}\right)$ over one full period.
