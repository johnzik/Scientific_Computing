# A Study of Calculus of Variations

A collection of **6 variational calculus problems** spanning **minimal surfaces, aerodynamics, graded-index optics, classical mechanics, and general relativity**, solved analytically via **Euler–Lagrange** and **Hamiltonian** formulations and simulated in **MATLAB**.

This project was completed for the course **Calculus of Variations** at the **Democritus University of Thrace (DUTH)**. Full derivations, mathematical analysis, and discussion of results are available in the accompanying report: [`A Study of Calculus of Variations.pdf`](./A%20Study%20of%20Calculus%20of%20Variations.pdf).

---

## Problems & Scripts

| # | Problem | Domain | Formulation & MATLAB Solvers | Script(s) |
| :-: | :--- | :--- | :--- | :--- |
| 1 | **Soap Film Between Two Rings** | Minimal Surfaces | Euler–Lagrange BVP (`bvp4c`), symbolic `dsolve`, trapezoidal integration (`trapz`) | [`BubbleRing.m`](./BubbleRing.m) |
| 2 | **F1 Venturi Tunnel Profile** | Aerodynamics | Isoperimetric constraint / Lagrange multiplier (`fsolve`) | [`F1_VenturiVent.m`](./F1_VenturiVent.m) |
| 3 | **GRIN Optical Waveguide Rays** | Optics | Fermat's principle, Euler–Lagrange (`functionalDerivative`, `ode45`) | [`GRIN_Meridional_Ray.m`](./GRIN_Meridional_Ray.m), [`GRIN_Skew_Ray.m`](./GRIN_Skew_Ray.m) |
| 4 | **3D Elastic Spring Pendulum** | Classical Mechanics | Hamiltonian mechanics in spherical coords (`ode45`, `comet3`) | [`SpringPendulum3D.m`](./SpringPendulum3D.m) |
| 5 | **Motion Inside a Paraboloid** | Classical Mechanics | Constrained Hamiltonian mechanics in cylindrical coords (`ode45`, `comet3`) | [`MovementInParaboloid.m`](./MovementInParaboloid.m) |
| 6 | **Schwarzschild Null Geodesic** | General Relativity | Hamiltonian mechanics + shooting method (`fsolve`, `ode45`) | [`Schwarzschild.m`](./Schwarzschild.m) |

---

## Detailed Overview & Visual Results

### 1. Minimal Surface of Revolution — Soap Film (`BubbleRing.m`)
- Solves the boundary value problem for the minimal surface connecting two coaxial rings of radii $R_1 = 1$ and $R_2 = 0.8$ using `bvp4c`, and verifies the analytical catenoid equation symbolically with `dsolve`.
- Visualizes both the 2D profile $y(x)$ and the 3D surface of revolution.
- Iteratively increases the separation distance $L$ to numerically determine the critical distance $L_{\text{crit}}$ at which the catenoid surface area exceeds the combined area of the two circular disks ($S = \pi R_1^2 + \pi R_2^2$) and the soap film bursts.

<p align="center">
  <img src="./images/bubble_ring_3d.jpg" alt="3D Soap Film Catenoid Solution" width="520" />
</p>

---

### 2. Formula 1 Venturi Vent Optimization (`F1_VenturiVent.m`)
- Models the optimal arc geometry of an F1 Venturi vent subject to a fixed cross-sectional area constraint ($A_0 = 0.6\,\text{m}^2$).
- Solves the resulting nonlinear system for the Lagrange multiplier $\lambda$ and integration constant $c_2$ using `fsolve`, then plots the resulting optimal arc.

<p align="center">
  <img src="./images/f1_venturi_arc.png" alt="Optimal Arc for F1 Venturi Vent" width="520" />
</p>

---

### 3. Gradient-Index (GRIN) Waveguide Ray Tracing (`GRIN_Meridional_Ray.m`, `GRIN_Skew_Ray.m`)
- Applies Fermat's principle to light propagation inside a cylindrical GRIN waveguide with radial refractive index profile $n(r) = e^{-a(\lambda) r^2}$, comparing **HeNe** ($\lambda_r = 633\,\text{nm}$) and **Argon** ($\lambda_g = 514\,\text{nm}$) laser wavelengths.
- **`GRIN_Meridional_Ray.m`**: Integrates planar (meridional) ray trajectories using `ode45` and renders them inside the cylindrical fiber.
- **`GRIN_Skew_Ray.m`**: Symbolically derives the coupled 3D Euler–Lagrange equations for $(r(z), \theta(z))$ using `functionalDerivative`, converts them to numeric functions via `matlabFunction`, and simulates helical skew rays in 3D.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="./images/grin_meridional_rays.png" alt="Meridional Rays in GRIN Waveguide" width="100%" />
      <br /><sub><b>Meridional Rays (<code>GRIN_Meridional_Ray.m</code>)</b></sub>
    </td>
    <td align="center" width="50%">
      <img src="./images/grin_skew_rays.png" alt="Skew Rays in GRIN Waveguide" width="100%" />
      <br /><sub><b>3D Helical Skew Rays (<code>GRIN_Skew_Ray.m</code>)</b></sub>
    </td>
  </tr>
</table>

---

### 4. 3D Spring Pendulum (`SpringPendulum3D.m`)
- Formulates the 6 coupled Hamilton's equations in spherical coordinates $(r, \theta, \phi)$ for a mass attached to an elastic spring under gravity.
- Integrates the system with tight tolerances (`RelTol = 1e-12`, `AbsTol = 1e-12`) using `ode45` and generates both a static 3D trajectory plot and an animated `comet3` trace.

<p align="center">
  <img src="./images/spring_pendulum_3d.jpg" alt="3D Spring Pendulum Trajectory" width="520" />
</p>

---

### 5. Particle Constrained to a Paraboloid (`MovementInParaboloid.m`)
- Derives Hamilton's equations in cylindrical coordinates $(r, \phi)$ for a point mass moving without friction on the surface $z = r^2$ under gravity.
- Integrates the 4 first-order ODEs with `ode45` and animates the trajectory (`comet3`) across the translucent 3D paraboloid surface.

<p align="center">
  <img src="./images/paraboloid_trajectory.png" alt="Trajectory of a Mass Inside a Paraboloid" width="520" />
</p>

---

### 6. Null Geodesic Around a Schwarzschild Black Hole (`Schwarzschild.m`)
- Computes a light-like (null) geodesic in the equatorial plane of a Schwarzschild spacetime with event horizon $R_s = 1$, inspired by the *Endurance* spacecraft trajectory in *Interstellar*.
- Combines a numerical shooting method (`fsolve`) with Hamiltonian ODE integration (`ode45`) to determine the initial radial slope $\mathrm{d}r/\mathrm{d}\phi|_0$ connecting $(r_0 = 10, \phi_0 = 0)$ to $(r_f = 3, \phi_f = \pi/2)$, and plots the trajectory around the black hole event horizon.

<p align="center">
  <img src="./images/schwarzschild_geodesic.jpg" alt="Null Geodesic Trajectory Around Schwarzschild Black Hole" width="520" />
</p>

---

## Requirements & Running

- **MATLAB** (core `ode45`, `bvp4c`, `trapz`, `surf`, `comet3`)
- **Symbolic Math Toolbox** — required for `BubbleRing.m` (`syms`, `dsolve`) and `GRIN_Skew_Ray.m` (`functionalDerivative`, `solve`, `matlabFunction`)
- **Optimization Toolbox** — required for `F1_VenturiVent.m` and `Schwarzschild.m` (`fsolve`)

To run any simulation, open the desired `.m` script in MATLAB and press **Run** (or execute the script name from the MATLAB Command Window while in the `Calculus_Of_Variations/` directory).

---

## Accompanying Report

For complete mathematical derivations, boundary/initial condition choices, and physical interpretation of every problem, see:
- [`A Study of Calculus of Variations.pdf`](./A%20Study%20of%20Calculus%20of%20Variations.pdf)
