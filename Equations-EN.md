# Physical Domains & Equations
 
🇬🇧 English | [🇫🇷 Français](Equations-FR)
 
---
 
## Canonical form
 
Every problem in oxiflow is expressed as:
 
$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$
 
where:
- $u(\mathbf{x}, t)$ — primary field (concentration, temperature, velocity…)
- $F$ — flux tensor (advective, diffusive, dispersive)
- $S$ — source or reaction term
 
---
 
## Chromatographic transport

Note : This is _the validation scenario_ wihich has been tested with [chromatography](https://github.com/biface/chromatography/). Oxiflow is particularly effective at improving mesh structures and contextual elements.
 
A solute migrating through a packed column under applied flow velocity $v$:
 
$$\frac{\partial c}{\partial t} + v\frac{\partial c}{\partial z} = D_{ax}\frac{\partial^2 c}{\partial z^2} - F_{\text{ads}}(c)$$
 
| Term | oxiflow abstraction |
|---|---|
| $u = c(z,t)$ | `ContextValue::ScalarField` — concentration profile |
| $F = v \cdot c - D_{ax}\,\partial c/\partial z$ | `compute_physics` + `ContextCalculator` |
| $S = -F_{\text{ads}}(c)$ | adsorption term (Langmuir, SMA, Thomas) |
| $D_{ax}$ | `ContextVariable::External { name: "D_ax" }` |
| Boundary conditions | Danckwerts (Robin inlet + Neumann outlet) or simplified Dirichlet |
 
Péclet number: $\text{Pe} = v \cdot L / D_{ax}$. For $\text{Pe} > 50$, simplified BCs are acceptable.
 
---
 
## Transient heat conduction
 
Heat diffusion in a solid or fluid medium:
 
$$\rho C_p \frac{\partial T}{\partial t} = \nabla \cdot (\lambda \nabla T) + Q(\mathbf{x}, t)$$
 
| Term | Meaning |
|---|---|
| $u = T(\mathbf{x},t)$ | temperature field |
| $F = -\lambda \nabla T$ | Fourier conductive flux |
| $S = Q$ | internal heat source (Joule, reaction) |
 
Boundary conditions: Dirichlet (fixed $T$), Neumann (fixed flux), Robin ($$h(T - T_\infty)$$).
 
---
 
## Reaction-diffusion systems
 
Two or more coupled species with local reactions (Turing patterns, Gray-Scott, FitzHugh-Nagumo):
 
$$\frac{\partial u}{\partial t} = D_u \nabla^2 u + f(u, v), \qquad \frac{\partial v}{\partial t} = D_v \nabla^2 v + g(u, v)$$
 
Multi-component state: `ContextValue::VectorField` ($n_{\text{nodes}} \times n_{\text{species}}$).
Full support at milestone [v0.3.0](https://github.com/biface/oxiflow/milestone/14) with indexed `PhysicalQuantity`.
 
---
 
## Flow in porous media — Darcy / Richards
 
Saturated or unsaturated flow driven by a pressure gradient:
 
$$\frac{\partial \theta}{\partial t} = \nabla \cdot \bigl(K(\theta)\,\nabla\psi\bigr)$$
 
Nonlinear conductivity $K(\theta)$ is a context variable updated each time step.
 
---
 
## Shallow water flow — gravitational transport
 
Depth-averaged flow on a free surface (Saint-Venant equations):
 
$$\frac{\partial h}{\partial t} + \nabla \cdot (h\mathbf{v}) = 0$$
 
$$\frac{\partial (h\mathbf{v})}{\partial t} + \nabla \cdot (h\mathbf{v} \otimes \mathbf{v}) + g h \nabla \eta = \frac{1}{\rho}\,\boldsymbol{\tau}_b$$
 
[v0.3.0](https://github.com/biface/oxiflow/milestone/14) multi-domain exit criterion: proto lahar–lake on coupled structured grids.
 
---
 
## Electrochemical transport — Nernst-Planck
 
Migration and diffusion of ionic species in an electrolyte:
 
$$\frac{\partial c_i}{\partial t} = \nabla \cdot \!\left(D_i \nabla c_i + \frac{z_i D_i}{RT}\,c_i \nabla \varphi\right) + R_i(\mathbf{c})$$
 
Coupled system: concentration fields $c_i$ and electric potential $\varphi$.
 
---
 
## Resistive magnetic diffusion
 
Low-frequency electromagnetic field in a conducting medium:
 
$$\frac{\partial B}{\partial t} = \frac{1}{\mu\sigma}\,\nabla^2 B$$
 
Requires FEM on unstructured meshes for realistic geometries — planned at [v2.0.0](https://github.com/biface/oxiflow/milestone/19) _Finite Element Method_.
 
---
 
## Structural dynamics — second-order systems
 
Vibrations and wave propagation reduced to first-order form:
 
$$\frac{\partial^2 u}{\partial t^2} + C(\mathbf{x})\frac{\partial u}{\partial t} + Ku = F(\mathbf{x}, t)$$
 
Introducing $v = \partial u/\partial t$:
 
$$\frac{\partial u}{\partial t} = v, \qquad \frac{\partial v}{\partial t} = F - Cv - Ku$$
 
Newmark $\beta$ and HHT $\alpha$$ integrators planned for [v0.4.0](https://github.com/biface/oxiflow/milestone/15) _Integrators milestone_.
 
---
 
## Numerical stability — CFL condition
 
For explicit integrators (Euler, RK4), stability requires:
 
$$\text{CFL} = \frac{v\,\Delta t}{\Delta x} \leq 1$$
 
`Mesh::characteristic_length()` provides $\Delta x$. `TimeConfiguration::save_every`
limits the size of `SimulationResult` on long runs.