# Scientific Computing

A collection of university scientific computing projects developed at the **Democritus University of Thrace (DUTH)**, combining mathematical modeling, numerical methods, and interactive visualization in **Julia** and **MATLAB**.

---

## Projects

| Project | Domain | Language | Report |
| :--- | :--- | :--- | :--- |
| [**Inhomogeneous Helmholtz PDE in an L-Shaped Domain**](./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/) | Finite Element Method (FEM), Krylov Solvers, Domain Decomposition & Multigrid | Julia | [PDF Report](./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/Zikos%20Ioannis,%2058906,%20Inhomogeneous%20Helmholtz%20PDE%20solutions%20inside%20an%20L-shaped%20Domain.pdf) |
| [**A Study of Calculus of Variations**](./Calculus_Of_Variations/) | Classical Mechanics, Aerodynamics, GRIN Optics & General Relativity | MATLAB | [PDF Report](./Calculus_Of_Variations/A%20Study%20of%20Calculus%20of%20Variations.pdf) |

---

### 1. [Inhomogeneous Helmholtz PDE inside an L-Shaped Domain](./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/)

Developed for the course **Advanced Scientific Calculations**, this project discretizes and solves the 2D inhomogeneous Helmholtz equation ($\nabla^2 u + k^2 u = f$) with homogeneous Dirichlet boundary conditions on a non-convex L-shaped domain using bilinear quadrilateral finite elements ($Q_1$ FEM) in Julia.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/images/wave_propagation_high_k.jpg" alt="Helmholtz 3D Wave Propagation" width="100%" />
      <br /><sub><b>3D Helmholtz Wave Propagation Solution</b></sub>
    </td>
    <td align="center" width="50%">
      <img src="./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/images/subdomain_overlaps.png" alt="Overlapping Subdomains on L-Shaped Mesh" width="100%" />
      <br /><sub><b>Overlapping Schwarz Domain Decomposition</b></sub>
    </td>
  </tr>
</table>

**Key highlights:**
- Custom modular Julia package (`MyFunctions`) implementing mesh generation, Gauss–Legendre FEM assembly, and sparse linear solvers from scratch.
- Comparative study of **7 numerical solvers/preconditioners**: Direct Sparse LU, Conjugate Gradient (CG), Restarted GMRES, Overlapping Schwarz Additive Preconditioner (SAP), SAP-preconditioned CG & GMRES, and Multigrid-preconditioned SAP + CG (V-cycle).
- Interactive 2D/3D visualizations and time-harmonic wave propagation animations built with `GLMakie`.

---

### 2. [A Study of Calculus of Variations](./Calculus_Of_Variations/)

Developed for the course **Calculus of Variations**, this project investigates 6 variational problems spanning **classical mechanics, minimal surfaces, aerodynamics, graded-index optics, and general relativity**, formulated via Euler–Lagrange and Hamiltonian mechanics and solved numerically/symbolically in MATLAB.

<table>
  <tr>
    <td align="center" width="33%">
      <img src="./Calculus_Of_Variations/images/bubble_ring_3d.jpg" alt="3D Soap Film Catenoid" width="100%" />
      <br /><sub><b>Minimal Surface Catenoid</b></sub>
    </td>
    <td align="center" width="33%">
      <img src="./Calculus_Of_Variations/images/grin_skew_rays.png" alt="Skew Rays in GRIN Waveguide" width="100%" />
      <br /><sub><b>GRIN Waveguide Skew Rays</b></sub>
    </td>
    <td align="center" width="33%">
      <img src="./Calculus_Of_Variations/images/paraboloid_trajectory.png" alt="Particle Trajectory on a Paraboloid" width="100%" />
      <br /><sub><b>Motion Inside a Paraboloid</b></sub>
    </td>
  </tr>
</table>

**Key highlights:**
- Minimal surface of revolution (soap film catenoid & critical bursting distance via `bvp4c` and `dsolve`).
- Formula 1 Venturi tunnel profile optimization under an isoperimetric area constraint (`fsolve`).
- Meridional and 3D helical skew ray tracing in a cylindrical GRIN optical waveguide (`functionalDerivative` + `ode45`).
- 3D elastic spring pendulum and particle motion constrained to a paraboloid via Hamiltonian ODE integration (`ode45` + `comet3`).
- Null geodesic trajectory around a Schwarzschild black hole solved via a Hamiltonian shooting method (`fsolve` + `ode45`).

---

## Repository Structure

```text
Scientific_Computing/
├── README.md
├── Calculus_Of_Variations/
│   ├── A Study of Calculus of Variations.pdf
│   ├── images/
│   ├── BubbleRing.m
│   ├── F1_VenturiVent.m
│   ├── GRIN_Meridional_Ray.m
│   ├── GRIN_Skew_Ray.m
│   ├── MovementInParaboloid.m
│   ├── Schwarzschild.m
│   ├── SpringPendulum3D.m
│   └── readme.md
└── Helmoholtz PDE inside an L-Shaped Domain/
    ├── Zikos Ioannis, 58906, Inhomogeneous Helmholtz PDE solutions inside an L-shaped Domain.pdf
    ├── images/
    ├── Main.jl
    ├── Project.toml
    ├── Manifest.toml
    ├── MyFunctions/
    └── readme.md
```

---

## Getting Started

Clone the repository and follow the instructions in each project's individual README:

```bash
git clone https://github.com/johnzik/Scientific_Computing.git
cd Scientific_Computing
```

- **Helmholtz PDE project:** Requires **Julia** (1.11+ recommended). See the [project README](./Helmoholtz%20PDE%20inside%20an%20L-Shaped%20Domain/) for setup and solver configuration.
- **Calculus of Variations project:** Requires **MATLAB** (with the Symbolic Math Toolbox and Optimization Toolbox for full script support). See the [project README](./Calculus_Of_Variations/) for details on each simulation.

---

## Author

**Ioannis Zikos** ([@johnzik](https://github.com/johnzik)) — Democritus University of Thrace (DUTH)
