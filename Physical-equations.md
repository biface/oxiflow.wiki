<a name="English"></a>
# Physical domains and equations

🇬🇧 English | [🇫🇷 Français](#French)

---

## Canonical form

Every problem solved by oxiflow is expressed as a balance between how a field changes in time and what happens to it in space:

$$\gamma\ \frac{\partial u}{\partial t} + \delta\ \frac{\partial^2 u}{\partial t^2} = f(u, \mathbf{x}, t), \qquad f(u, \mathbf{x}, t) = S(u, \mathbf{x}, t) - \nabla \cdot F(u, \nabla u)$$

where:
- $u(\mathbf{x}, t)$ — primary field (concentration, temperature, velocity…), $\mathbf{x}$ scalar in 1D, vector in $n$ dimensions
- $F$ — flux tensor (advective, diffusive, dispersive)
- $S$ — source or reaction term
- $f(u, \mathbf{x}, t)$ — everything on the right-hand side, collapsed into one term: source *minus* flux divergence, never their sum
- $\gamma, \delta$ — plain coefficients selecting the time order (distinct from any domain-specific $\alpha$, $\beta$ used below, e.g. thermal diffusivity or a stiffness modulus): $\delta = 0$ for the first-order case every domain below reduces to; $\delta \ne 0$ for a genuinely second-order-in-time phenomenon (e.g. acoustic or elastic waves, [structural dynamics](#structural-dynamics--second-order-systems) below)

### What oxiflow actually integrates

No integrator in oxiflow ([Explicit](Explicit-solvers) or [Implicit](Implicit-solvers) solvers) resolves the $\delta \ne 0$ case directly. Every second-order-in-time system is reduced to a first-order one *before* it ever reaches a solver, by introducing the velocity as an auxiliary field $w = \partial u/\partial t$:

$$\frac{\partial u}{\partial t} = w, \qquad \frac{\partial w}{\partial t} = \frac{1}{\delta}\Big(f(u, \mathbf{x}, t) - \gamma w\Big)$$

Stacking $\mathbf{u} = (u, w)^\top$ turns this back into the same shape every solver already expects:

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u}, \mathbf{x}, t)$$

This is why, throughout the sections below, the same symbol $f(u, \mathbf{x}, t)$ names both the genuinely first-order case ($\delta=0$, $u$ a single field) and the reduced form of a second-order one ($\delta\ne0$, $u \to \mathbf{u} = (u, w)^\top$) — the integrator never distinguishes the two once the reduction is done.

### The ∇ operator

$\nabla$ is simply the differential operator $\left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right)$ — a vector *of derivatives*, not a single derivative. It is the same operator every time it appears below; what changes is how it is combined with what it acts on:

- Applied directly to a scalar $u$: $\nabla u$ — the **gradient**, a *vector* (points toward steepest increase).
- Applied via a dot product to a vector $F$: $\nabla\cdot F$ — the **divergence**, a *scalar* (net outflow per unit volume, reduces $F$'s rank by one).
- Applied via a dot product to a gradient: $\nabla\cdot\nabla u = \nabla^2 u$ — the **Laplacian**, a *scalar* (net curvature — diffusion without an explicit flux term to name).

| $u$ | $F$ | $\nabla \cdot F$ |
|---|---|---|
| scalar (concentration, temperature) | vector (matter flux, heat flux) | scalar |
| vector (velocity, magnetic field) | rank-2 tensor (stress, Maxwell) | vector |

$F(u, \nabla u)$ reads as *the flux depends on the state and its gradient* — covering both advection ($F \propto u$) and diffusion ($F \propto \nabla u$) in one notation.

**A notation caveat, since it can genuinely confuse.** $u$ denotes a scalar field in most domains below (concentration, temperature) but a vector field in a few (velocity components, magnetic field, the $(u, w)^\top$ displacement/velocity pair) — the same symbol, same-looking equations, different rank. Where $u$ is scalar, $\nabla u$ is unambiguously a vector and $\nabla\cdot F$ a scalar, exactly as above. Where $u$ is itself a vector, $\nabla u$ becomes a rank-2 tensor and $F(u,\nabla u)$ a divergence of that tensor — the [Saint-Venant](#free-surface-flow--shallow-water-saint-venant) system below is the clearest concrete example of this second case.

### Common numerical structure

Whatever the physics, the discrete structure is always the same:

```
u          →  field discretised on mesh nodes
∇u         →  gradient approximated at faces (FD, FV, FEM)
∇·F        →  flux balance at faces → nodal value
f(u,x,t)   →  S − ∇·F, assembled into a single right-hand side
∂u/∂t      →  time integrator (Euler, Runge-Kutta, Dormand-Prince…)
```

The sections below show, for eight physical domains, how the original equation transforms into this single form — each ending with the explicit pair $u(\mathbf{x},t)$/$f(u,\mathbf{x},t)$ that is what actually gets discretised in space and integrated in time.

---

## Chromatographic transport

**Phenomenon.** A solute injected into a packed column is carried by the mobile phase (advection) while spreading longitudinally (axial dispersion) and exchanging with the stationary phase (adsorption). This is oxiflow's reference validation case, inherited from the [chromatography](https://github.com/biface/chromatography/) project and reformulated on the generic engine.

**Original equation** (mass balance on the mobile phase, 1D column):

$$\frac{\partial c}{\partial t} + v\frac{\partial c}{\partial z} = D_{ax}\frac{\partial^2 c}{\partial z^2} - F_{\text{ads}}(c)$$

**Transformation.** Spatial terms are grouped into a single flux $F$ and the source term is identified:

$$\frac{\partial c}{\partial t} + \frac{\partial}{\partial z}\ \underbrace{\left(v\ c - D_{ax}\frac{\partial c}{\partial z}\right)}_{F} = \underbrace{-F_{\text{ads}}(c)}_{S}$$

The flux $F = vc - D_{ax}\ \nabla c$ combines advective transport (proportional to $c$) and dispersive flux (proportional to $\nabla c$, Fick's law).

Isolating $\partial c/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ is what moves the field around in space without creating or destroying any of it — here, advection plus dispersion, carrying solute along the column. $S$ is what changes the field locally, independent of transport — here, the adsorption sink pulling solute out of the mobile phase. Substituting both:

$$f(u,\mathbf{x},t) = -F_{\text{ads}}(c) - \frac{\partial}{\partial z}\left(vc - D_{ax}\frac{\partial c}{\partial z}\right)$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $u(z,t) = c(z, t)$ | primary field | `ContextValue::ScalarField` |
| $D_{ax}$ | axial dispersion coefficient | `ContextVariable::External { name: "D_ax" }` |
| boundary conditions | Danckwerts · Neumann · Robin | `BoundaryCondition` ([v0.2.0](https://github.com/biface/oxiflow/milestone/13)) |
| $f(u,\mathbf{x},t) = -F_{\text{ads}}(c) - \dfrac{\partial}{\partial z}\ \left(vc - D_{ax}\dfrac{\partial c}{\partial z}\right)$ | right-hand side actually integrated | assembled by `PhysicalModel::compute_physics()` |

Péclet number: $\text{Pe} = vL/D_{ax}$. For $\text{Pe} > 50$, simplified Dirichlet boundary conditions are acceptable; otherwise Danckwerts conditions (Robin inlet, Neumann outlet) are required.

**Recommended tooling.** Nonlinear isotherms routinely produce sharp concentration fronts (self-sharpening shocks in Langmuir-type competitive adsorption), so a WENO scheme or the adaptive blend, described on the [spatial integrators](Spatial-integrators) page, is a better fit than a plain finite-volume scheme. Whether the temporal side needs to be [implicit](Implicit-solvers) or can stay [explicit](Explicit-solvers) hinges entirely on the adsorption kinetics' own timescale relative to convection: fast local equilibrium (a stiff adsorption term $F_{\text{ads}}$) calls for Backward Euler or the second-order backward differentiation formula; genuinely rate-limited kinetics (not stiff) let the fourth-order Runge-Kutta method or the Dormand-Prince method pair naturally with the same high-order spatial scheme, following the [order-matching principle](Numerical-integrators).

---

## Transient heat transfer

**Phenomenon.** Heat is conserved: the change in internal energy of a control volume equals the net conductive flux entering it (Fourier's law: $\mathbf{q} = -\lambda\nabla T$) plus volumetric sources (Joule heating, chemical reactions, absorbed radiation…).

**Original equation** (energy balance):

$$\rho C_p \frac{\partial T}{\partial t} = \nabla \cdot (\lambda \nabla T) + Q(\mathbf{x}, t)$$

**Transformation.** Divide by $\rho C_p$ and move the flux term to the left-hand side:

$$\frac{\partial T}{\partial t} + \nabla \cdot \underbrace{\ \left(-\frac{\lambda}{\rho C_p}\nabla T\right)}_{F} = \underbrace{\frac{Q}{\rho C_p}}_{S}$$

Isolating $\partial T/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ is the conductive flux — heat moving through space, from hot to cold, per Fourier's law — creating or destroying nothing on its own. $S$ is the volumetric source — Joule heating, reaction, absorbed radiation — added or removed locally, independent of conduction. With $\alpha = \lambda/\rho C_p$ (thermal diffusivity) constant, substituting both collapses the flux divergence into a Laplacian:

$$f(u,\mathbf{x},t) = \frac{Q}{\rho C_p} + \alpha\ \nabla^2 T$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $u(\mathbf{x},t) = T(\mathbf{x}, t)$ | temperature field | `ContextValue::ScalarField` |
| $\alpha = \lambda/\rho C_p$ | thermal diffusivity | `ContextVariable::External { name: "alpha" }` → `ContextValue::Scalar` |
| boundary conditions | Dirichlet · Neumann · Robin | `BoundaryCondition` ([v0.2.0](https://github.com/biface/oxiflow/milestone/13)) |
| $f(u,\mathbf{x},t) = \dfrac{Q}{\rho C_p} + \alpha\ \nabla^2 T$ | right-hand side actually integrated | assembled by `PhysicalModel::compute_physics()` |

**Recommended tooling.** This is pure diffusion with no fronts to capture, so a plain finite-difference or finite-volume scheme, described on the [spatial integrators](Spatial-integrators) page, is enough — a WENO scheme or a limiter would add cost without buying anything. The diffusive stability limit (the time step must shrink with the square of the mesh spacing) makes an explicit integrator prohibitively expensive on a fine mesh; [Backward Euler or Crank-Nicolson](Implicit-solvers) removes that restriction entirely. Crank-Nicolson's second-order accuracy usually makes it the better default here — nothing in this domain forces the very stiff behaviour that would make its lack of L-stability a practical concern.

---

## Reaction-diffusion systems

**Phenomenon.** Two chemical (or biological) species diffuse through a medium and react locally. Depending on the ratio of diffusivities $D_u/D_v$ and the chosen kinetics, these systems spontaneously produce periodic spatial structures (Turing instability, Gray–Scott patterns, FitzHugh–Nagumo oscillations). They are the paradigm of self-organisation in reactive media.

**Original equations** (coupled system; reaction kinetics relabelled $R_u$/$R_v$ here, since $f$/$g$ would otherwise collide with the canonical $f(u,\mathbf{x},t)$ used throughout this page):

$$\frac{\partial u}{\partial t} = D_u\ \nabla^2 u + R_u(u, v), \qquad \frac{\partial v}{\partial t} = D_v\ \nabla^2 v + R_v(u, v)$$

**Transformation.** Each equation is put into canonical form independently; coupling passes through $S$:

$$\frac{\partial u}{\partial t} + \nabla \cdot \underbrace{(-D_u\ \nabla u)}_{F_u} = \underbrace{R_u(u, v)}_{S_u}$$

$$\frac{\partial v}{\partial t} + \nabla \cdot \underbrace{(-D_v\ \nabla v)}_{F_v} = \underbrace{R_v(u, v)}_{S_v}$$

Isolating both time derivatives gives the vector form actually handed to a solver:

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u},\mathbf{x},t), \qquad \mathbf{u} = (u,v)^\top$$

$F_u$, $F_v$ are what each species' diffusion moves through space, on its own; $S_u = R_u$, $S_v = R_v$ are what the local reaction kinetics create or consume, independent of transport — exactly where the two species couple, since $R_u$ depends on $v$ and $R_v$ on $u$. Substituting both components:

$$f(\mathbf{u},\mathbf{x},t) = \bigl(\ R_u(u,v) + D_u\ \nabla^2 u,\ \ R_v(u,v) + D_v\ \nabla^2 v\ \bigr)^\top$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $\mathbf{u}(\mathbf{x},t) = (u, v)^\top$ | multi-component state | `ContextValue::VectorField` ($n_\text{nodes} \times 2$) |
| $D_u, D_v$ | species diffusivities | `ContextVariable::External { name: "D_u" }`, `"D_v"` → `ContextValue::Scalar` |
| $f(\mathbf{u},\mathbf{x},t) = \bigl(R_u(u,v)+D_u\nabla^2 u,\ \ R_v(u,v)+D_v\nabla^2 v\bigr)^\top$ | right-hand side actually integrated — nonlinear coupling via $R_u$, $R_v$ | assembled by `PhysicalModel::compute_physics()` |

Full multi-component support at milestone [v0.3.0](https://github.com/biface/oxiflow/milestone/14).

**Recommended tooling.** Excitable or pattern-forming regimes (Gray–Scott, FitzHugh–Nagumo) develop travelling fronts sharp enough to need a WENO scheme or the adaptive blend, described on the [spatial integrators](Spatial-integrators) page, rather than a plain finite-difference or finite-volume scheme. The reaction kinetics $R_u$ and $R_v$ are frequently much faster than diffusion — genuinely stiff — which is exactly the situation [implicit integrators](Implicit-solvers) exist for. If only the reaction term is stiff while diffusion stays mild, the [mixed implicit-explicit approach](Temporal-integration) (explicit diffusion, implicit reaction) avoids paying for a full implicit solve across the whole right-hand side.

---

## Flow in porous media — Darcy / Richards

**Phenomenon.** Water flows through soil under a hydraulic potential gradient $\psi$ (pressure + gravity). In the saturated zone, Darcy's law is linear. In the unsaturated zone, the hydraulic conductivity $K(\theta)$ depends strongly on the volumetric water content $\theta$ — this is Richards' equation, which governs infiltration, drainage and water redistribution in soils.

**Original equation** (water volume conservation):

$$\frac{\partial \theta}{\partial t} = \nabla \cdot \bigl(K(\theta)\ \nabla \psi\bigr)$$

**Transformation.** Move the flux term to the left-hand side:

$$\frac{\partial \theta}{\partial t} + \nabla \cdot \underbrace{\bigl(-K(\theta)\ \nabla \psi\bigr)}_{F} = \underbrace{0}_{S}$$

Isolating $\partial\theta/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ is the Darcy flux — water moving through the pore space under the hydraulic potential gradient — the only mechanism at work here. $S = 0$: nothing is created or destroyed locally, water volume is exactly conserved. Substituting:

$$f(u,\mathbf{x},t) = \nabla\cdot\bigl(K(\theta)\ \nabla\psi\bigr)$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $u(\mathbf{x},t) = \theta(\mathbf{x}, t)$ | volumetric water content | `ContextValue::ScalarField` |
| $\psi$ | hydraulic potential | `ContextValue::ScalarField` |
| $K(\theta)$ | nonlinear conductivity | dedicated `ContextCalculator` → `ContextValue::ScalarField` |
| $f(u,\mathbf{x},t) = \nabla\cdot\bigl(K(\theta)\ \nabla\psi\bigr)$ | right-hand side actually integrated — no source, exact conservation | assembled by `PhysicalModel::compute_physics()` |

**Recommended tooling.** A finite-volume scheme, described on the [spatial integrators](Spatial-integrators) page, is the natural fit — the Darcy flux is conservative by construction, and the wetting front, while sometimes steep, rarely needs the shock-capturing power of a WENO scheme. The strong nonlinearity of $K(\theta)$ is the real difficulty: it is a textbook stiff problem, and [Backward Euler or the second-order backward differentiation formula](Implicit-solvers) — chosen for stability, not accuracy, following the general reasoning above — is standard practice for Richards' equation. An explicit scheme would need an impractically small time step wherever $K(\theta)$ is large.

---

## Free-surface flow — Shallow Water (Saint-Venant)

**Phenomenon.** The Saint-Venant equations (1871) describe the flow of a shallow water layer: floods, tsunamis, lahars, lake draining. They result from the vertical integration of the Navier–Stokes equations under the hydrostatic assumption. The system couples mass conservation (continuity) and momentum conservation.

**Original equations** (water depth $h$, depth-averaged velocity $\mathbf{v}$):

$$\frac{\partial h}{\partial t} + \nabla \cdot (h\mathbf{v}) = 0$$

$$\frac{\partial (h\mathbf{v})}{\partial t} + \nabla \cdot \ \left(h\mathbf{v} \otimes \mathbf{v} + \frac{g h^2}{2}\ \mathbf{I}\right) = -gh\ \nabla z_b + \frac{1}{\rho}\ \boldsymbol{\tau}_b$$

**Transformation.** The state is the conservative vector $\mathbf{U} = (h,\  h v_x,\  h v_y)^\top$:

$$\frac{\partial \mathbf{U}}{\partial t} + \nabla \cdot \underbrace{\mathcal{F}(\mathbf{U})}_{F} = \underbrace{\mathbf{S}(h, \mathbf{v})}_{S}$$

where $\mathcal{F}$ is the hyperbolic flux tensor (mass flux + hydrostatic pressure + momentum advection) and $S$ is the topographic and basal friction source term.

Isolating $\partial\mathbf{U}/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial \mathbf{U}}{\partial t} = f(\mathbf{U},\mathbf{x},t), \qquad f(\mathbf{U},\mathbf{x},t) = S - \nabla\cdot F$$

**What the flux tensor $\mathcal{F}(\mathbf{U})$ actually is.** The state $\mathbf{U}$ has 3 components (mass, momentum along $x$, momentum along $y$) over a 2D domain ($x,y$) — so its flux is not a single vector but a $3\times2$ array $F_{i,j}$: $i$ indexes the conserved quantity (the row), $j$ indexes the spatial direction (the column):

| $i$ — conserved quantity | $j=x$ | $j=y$ |
|---|---|---|
| $i=1$ — mass | $F_{1,x} = hv_x$ | $F_{1,y} = hv_y$ |
| $i=2$ — momentum along $x$ | $F_{2,x} = hv_x^2+\tfrac12 gh^2$ | $F_{2,y} = hv_xv_y$ |
| $i=3$ — momentum along $y$ | $F_{3,x} = hv_xv_y$ | $F_{3,y} = hv_y^2+\tfrac12 gh^2$ |

Rows 2 and 3 each carry an advective term ($hv_xv_y$-type) and the hydrostatic pressure term ($\tfrac12 gh^2$, from the $\tfrac{gh^2}{2}\mathbf{I}$ term in the original equation). $\nabla\cdot\mathcal{F}(\mathbf{U})$ contracts only the spatial index $j$ (the columns) — row $i$ becomes $\partial_x F_{i,x} + \partial_y F_{i,y}$ — handing back a plain 3-vector, one balance equation per conserved quantity, exactly matching $\partial\mathbf{U}/\partial t$'s own 3 components. Same divergence-reduces-rank-by-one rule as any other domain on this page; the only difference is that the state itself is already vector-valued, so the flux carries one spatial index *on top of* the state's own components, and the divergence removes exactly that one.

$F=\mathcal{F}(\mathbf{U})$ is what mass and momentum transport through space this way — advection, pressure — creating or destroying neither on its own. $S$ is what changes locally, independent of transport: gravity acting on the sloped bed, and friction at the channel floor. Substituting both:

$$f(\mathbf{U},\mathbf{x},t) = -gh\ \nabla z_b + \frac{1}{\rho}\ \boldsymbol{\tau}_b - \nabla\cdot\mathcal{F}(\mathbf{U})$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $\mathbf{U}(\mathbf{x},t) = (h, hv_x, hv_y)^\top$ | conservative vector | `ContextValue::VectorField` ($n_\text{nodes} \times 3$) |
| $z_b$ | bed topography | `ContextVariable::External { name: "z_b" }` → `ContextValue::ScalarField` |
| $\boldsymbol{\tau}_b$ | basal friction | `ContextVariable::External { name: "tau_b" }` → `ContextValue::VectorField` |
| $f(\mathbf{U},\mathbf{x},t) = -gh\ \nabla z_b + \frac{1}{\rho}\boldsymbol{\tau}_b - \nabla\cdot\mathcal{F}(\mathbf{U})$ | right-hand side actually integrated | `PhysicalModel::compute_physics()` — FV scheme with limiter |

This case illustrates the full power of the framework: a nonlinear coupled hyperbolic system fits into the canonical form without any modification to the numerical infrastructure.

Exit criterion at milestone [v0.3.0](https://github.com/biface/oxiflow/milestone/14): lahar–lake prototype on coupled structured grids.

**Recommended tooling.** This system is hyperbolic and forms shocks by nature (hydraulic jumps, dam-break fronts), so it needs a finite-volume scheme with a limiter, or a WENO scheme, both described on the [spatial integrators](Spatial-integrators) page — never a plain centred finite-volume scheme, which would oscillate at the front. On the temporal side, this pairs naturally with an [explicit integrator](Explicit-solvers) such as the fourth-order Runge-Kutta method or the Dormand-Prince method: the advective stability condition (the Courant-Friedrichs-Lewy condition, defined below) already caps the time step at a reasonable value for accuracy reasons, so there is usually no remaining stiffness to justify the cost of an implicit solve — unless basal friction becomes locally very strong, in which case treating that source term implicitly (a point-implicit variant, not covered by the integrators on this wiki as they stand) becomes worth considering.

---

## Electrochemical transport — Nernst–Planck

**Phenomenon.** In an electrolyte, ions migrate under two simultaneous forces: a concentration gradient (Fickian diffusion) and an electric potential gradient (field-driven migration). The Nernst–Planck equation (1888–1890) is the fundamental transport law for electrochemical cells, biological membranes and supercapacitors.

**Original equation** (ionic species $i$ of charge $z_i$):

$$\frac{\partial c_i}{\partial t} = \nabla \cdot \ \left(D_i\ \nabla c_i + \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right) + R_i(\mathbf{c})$$

**Transformation.** Diffusion and migration are grouped into a single flux and moved to the left-hand side:

$$\frac{\partial c_i}{\partial t} + \nabla \cdot \underbrace{\ \left(-D_i\ \nabla c_i - \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right)}_{F_i} = \underbrace{R_i(\mathbf{c})}_{S_i}$$

Isolating $\partial c_i/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S_i - \nabla\cdot F_i$$

$F_i$ is what moves ion $i$ through space under two combined forces — Fickian diffusion and field-driven migration — neither creating nor destroying it. $S_i = R_i(\mathbf{c})$ is what the local electrochemical reactions produce or consume, independent of transport. Substituting:

$$f(u,\mathbf{x},t) = R_i(\mathbf{c}) + \nabla\cdot\left(D_i\ \nabla c_i + \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right)$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $u(\mathbf{x},t) = c_i(\mathbf{x}, t)$ | concentration of species $i$ | `ContextValue::ScalarField` (per species) |
| $D_i$ | ionic diffusion coefficient | `ContextVariable::External { name: "D_i" }` → `ContextValue::Scalar` |
| $\varphi$ | electric potential | `ContextValue::ScalarField` — coupled domain [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| $f(u,\mathbf{x},t) = R_i(\mathbf{c}) + \nabla\cdot\left(D_i\nabla c_i + \frac{z_iD_i}{RT}c_i\nabla\varphi\right)$ | right-hand side actually integrated — nonlinear via $R_i$ | assembled by `PhysicalModel::compute_physics()` |

The potential $\varphi$ is itself the solution of a coupled Poisson equation — a typical case of strong cross-domain coupling [v0.3.0](https://github.com/biface/oxiflow/milestone/14)).

**Recommended tooling.** Migration under a strong electric field produces steep boundary layers near the electrodes — a WENO scheme or the adaptive blend, described on the [spatial integrators](Spatial-integrators) page, resolves these without oscillating, which a plain finite-difference or finite-volume scheme typically cannot. The coupling to the Poisson equation for the potential $\varphi$, together with the electrode reaction kinetics folded into $R_i$, is usually stiff enough that [Backward Euler or the second-order backward differentiation formula](Implicit-solvers) is the safer default over an explicit scheme — particularly once the mesh is refined near the boundary layer, which makes the diffusive stability condition punishing for an explicit integrator.

---

## Resistive magnetic diffusion

**Phenomenon.** In a conducting medium (plasma, molten metal, Earth's core), a time-varying magnetic field induces currents (Faraday's law) which in turn generate a magnetic field (Ampère's law). The resistivity of the medium dissipates these currents: the field diffuses and attenuates. This is low-frequency magnetohydrodynamics, relevant to tokamak design, induction heating and the geodynamo.

**Original equation** (diffusive regime, $\mathbf{B}$ magnetic field, $\mu$ permeability, $\sigma$ conductivity):

$$\frac{\partial \mathbf{B}}{\partial t} = \frac{1}{\mu\sigma}\ \nabla^2 \mathbf{B}$$

**Transformation.** Using $\nabla^2\mathbf{B} = \nabla(\nabla\cdot\mathbf{B}) - \nabla\times(\nabla\times\mathbf{B})$ and $\nabla\cdot\mathbf{B}=0$:

$$\nabla^2\mathbf{B} = \nabla\cdot(\nabla\mathbf{B})$$

which gives:

$$\frac{\partial \mathbf{B}}{\partial t} + \nabla \cdot \underbrace{\!\left(-\frac{1}{\mu\sigma}\ \nabla\mathbf{B}\right)}_{F} = \underbrace{0}_{S}$$

Isolating $\partial\mathbf{B}/\partial t$ gives the form actually handed to a solver:

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ is the resistive diffusive flux — the field spreading and attenuating through the conducting medium, nothing more. $S=0$: in this free (source-free) regime, nothing generates or destroys field on its own. With $\eta = 1/\mu\sigma$ (magnetic diffusivity) constant, substituting collapses the flux divergence into a Laplacian:

$$f(u,\mathbf{x},t) = \eta\ \nabla^2\mathbf{B}$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $u(\mathbf{x},t) = \mathbf{B}(\mathbf{x}, t)$ | magnetic field | `ContextValue::VectorField` (3D) |
| $\eta = 1/\mu\sigma$ | magnetic diffusivity | `ContextVariable::External { name: "eta" }` → `ContextValue::Scalar` |
| $f(u,\mathbf{x},t) = \eta\ \nabla^2\mathbf{B}$ | right-hand side actually integrated — no source, free regime | assembled by `PhysicalModel::compute_physics()` |

The finite Element Method on unstructured meshes is required for realistic geometries — milestone v0.11.0 (J11, [DA-049](https://github.com/biface/oxiflow/issues/150)/[DD-050](https://github.com/biface/oxiflow/issues/151)).

**Recommended tooling.** This has the same character as heat transfer — pure diffusion, smooth away from any current sheet — so a plain finite-difference or finite-volume scheme, described on the [spatial integrators](Spatial-integrators) page, is enough in the source-free regime this section covers. The diffusive stability limit again makes [Backward Euler or Crank-Nicolson](Implicit-solvers) the practical choice over an explicit integrator, since the diffusive term would otherwise force a punishingly small step size.

---

## Structural dynamics — second-order systems

**Phenomenon.** Mechanical structures (beams, plates, shells) subjected to dynamic loads obey the generalised Newton's second law. The resulting equation is second-order in time. By introducing velocity as an auxiliary variable, it is reduced to a first-order system compatible with the canonical form — without loss of generality and without modifying the integrator.

**Original equation** (damped vibration with stiffness $K$, damping $C$, force $F$):

$$\frac{\partial^2 u}{\partial t^2} + C\frac{\partial u}{\partial t} + Ku = F(\mathbf{x}, t)$$

**Transformation.** Introduce $w = \partial u/\partial t$ and write the first-order system:

$$\frac{\partial u}{\partial t} + \nabla \cdot \underbrace{0}_{F_u} = \underbrace{w}_{S_u}$$

$$\frac{\partial w}{\partial t} + \nabla \cdot \underbrace{(-\alpha\ \nabla u)}_{F_w} = \underbrace{F/\rho - Cw}_{S_w}$$

where $K$ is the spatial stiffness operator (for linear elasticity: $K = -\nabla\cdot(\mathbb{C}:\nabla)$, stiffness tensor $\mathbb{C}$).

Stacking $\mathbf{u} = (u, w)^\top$ gives the vector form actually handed to a solver — this is the $\delta \ne 0$ case from the [canonical form](#canonical-form) above ($\gamma=C$, $\delta=1$):

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u},\mathbf{x},t)$$

The first row is definitional ($u$'s own rate of change *is* $w$, by construction — no flux, no source). In the second row, $F_w = -\alpha\ \nabla u$ is the elastic flux carrying stress through the structure; $S_w$ is what changes velocity locally, independent of that internal transport — the external force $F/\rho$ and the damping $-Cw$. Substituting both components:

$$f(\mathbf{u},\mathbf{x},t) = \Bigl(\ w,\ \ \dfrac{F}{\rho} - Cw + \nabla\cdot(\alpha\ \nabla u)\ \Bigr)^\top$$

**Canonical form:**

| Term | Role | oxiflow abstraction |
|---|---|---|
| $\mathbf{u}(\mathbf{x},t) = (u, w)^\top$ | displacement + velocity | `ContextValue::VectorField` ($n_\text{nodes} \times 2$) |
| $\alpha$ | effective stiffness modulus | `ContextVariable::External { name: "alpha" }` → `ContextValue::Scalar` |
| $C$ | damping coefficient | `ContextVariable::External { name: "C" }` → `ContextValue::Scalar` |
| $f(\mathbf{u},\mathbf{x},t) = \bigl(w,\ \ \frac{F}{\rho}-Cw+\nabla\cdot(\alpha\nabla u)\bigr)^\top$ | right-hand side actually integrated | assembled by `PhysicalModel::compute_physics()` |

Newmark $\beta$ and HHT $\alpha$ integrators are planned for milestone [v0.4.0](https://github.com/biface/oxiflow/milestone/15), which preserve the stability properties of implicit schemes required for structural dynamics.

**Recommended tooling.** This domain inverts the usual stability-driven default. Elastic waves genuinely oscillate, and that oscillation *is* the physics — the strong damping property of [Backward Euler](Implicit-solvers) (called L-stability, an asset everywhere else on this page) actively suppresses the vibration modes the simulation is meant to capture. Until the Newmark or HHT integrators arrive (targeted for v0.10.0, DD-030/[DD-030](https://github.com/biface/oxiflow/issues/81)), an [explicit integrator](Explicit-solvers) — the fourth-order Runge-Kutta method, or the Dormand-Prince method for its adaptive step size — is the more honest choice for tracking amplitude and phase correctly, at the usual explicit-integrator cost of a step size limited by the stability condition. Spatially, a plain finite-difference or finite-volume scheme, described on the [spatial integrators](Spatial-integrators) page, is enough for smooth elastic fields; only a genuine stress discontinuity would call for anything sharper.

---

## Numerical stability — the Courant-Friedrichs-Lewy condition

For explicit integrators (Euler, fourth-order Runge-Kutta), stability requires that physical information travel no more than one cell per time step:

$$\text{Courant number} = \frac{v\ \Delta t}{\Delta x} \leq 1$$

`Mesh::characteristic_length()` provides $\Delta x$ without exposing the internal mesh structure [v0.1.0](https://github.com/biface/oxiflow/milestone/12). `TimeConfiguration::save_every` limits the size of `SimulationResult` on long simulations.

***

<a name="French"></a>
# Domaines physiques et équations

[🇬🇧 English](#English) | 🇫🇷 Français

---

## Forme canonique

Tout problème traité par oxiflow s'écrit comme un bilan entre comment un champ change dans le temps et ce qui lui arrive dans l'espace :

$$\gamma\ \frac{\partial u}{\partial t} + \delta\ \frac{\partial^2 u}{\partial t^2} = f(u, \mathbf{x}, t), \qquad f(u, \mathbf{x}, t) = S(u, \mathbf{x}, t) - \nabla \cdot F(u, \nabla u)$$

où :
- $u(\mathbf{x}, t)$ — champ primaire (concentration, température, vitesse…), $\mathbf{x}$ scalaire en 1D, vecteur en $n$ dimensions
- $F$ — tenseur de flux (advectif, diffusif, dispersif)
- $S$ — terme source ou de réaction
- $f(u, \mathbf{x}, t)$ — tout le membre de droite, regroupé en un seul terme : source *moins* divergence de flux, jamais leur somme
- $\gamma, \delta$ — coefficients neutres sélectionnant l'ordre temporel (distincts de tout $\alpha$/$\beta$ propre à un domaine utilisé plus bas, ex. diffusivité thermique ou module de raideur) : $\delta = 0$ pour le cas premier ordre auquel se ramène chaque domaine ci-dessous ; $\delta \ne 0$ pour un phénomène réellement du second ordre en temps (ex. ondes acoustiques ou élastiques, [dynamique structurale](#dynamique-structurale--systèmes-du-second-ordre) ci-dessous)

### Ce qu'oxiflow intègre réellement

Aucun intégrateur d'oxiflow ([solveurs explicites](Explicit-solvers) ou [implicites](Implicit-solvers)) ne résout directement le cas $\delta \ne 0$. Tout système du second ordre en temps est ramené au premier ordre *avant même* d'atteindre un solveur, en introduisant la vitesse comme champ auxiliaire $w = \partial u/\partial t$ :

$$\frac{\partial u}{\partial t} = w, \qquad \frac{\partial w}{\partial t} = \frac{1}{\delta}\Big(f(u, \mathbf{x}, t) - \gamma w\Big)$$

Empiler $\mathbf{u} = (u, w)^\top$ ramène ceci à la même forme que tout solveur attend déjà :

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u}, \mathbf{x}, t)$$

C'est pourquoi, dans les sections ci-dessous, le même symbole $f(u, \mathbf{x}, t)$ désigne à la fois le cas réellement premier ordre ($\delta=0$, $u$ un champ unique) et la forme réduite d'un cas second ordre ($\delta\ne0$, $u \to \mathbf{u} = (u, w)^\top$) — l'intégrateur ne distingue jamais les deux une fois la réduction faite.

### L'opérateur ∇

$\nabla$ est simplement l'opérateur différentiel $\left(\dfrac{\partial}{\partial x}, \dfrac{\partial}{\partial y}, \dfrac{\partial}{\partial z}\right)$ — un vecteur *de dérivées*, pas une dérivée unique. C'est le même opérateur à chaque apparition ci-dessous ; ce qui change, c'est comment il se combine avec ce sur quoi il agit :

- Appliqué directement à un scalaire $u$ : $\nabla u$ — le **gradient**, un *vecteur* (pointe vers la plus forte croissance).
- Appliqué via un produit scalaire à un vecteur $F$ : $\nabla\cdot F$ — la **divergence**, un *scalaire* (bilan net sortant par unité de volume, réduit le rang de $F$ d'un cran).
- Appliqué via un produit scalaire à un gradient : $\nabla\cdot\nabla u = \nabla^2 u$ — le **laplacien**, un *scalaire* (courbure nette — de la diffusion sans terme de flux explicite à nommer).

| $u$ | $F$ | $\nabla \cdot F$ |
|---|---|---|
| scalaire (concentration, température) | vecteur (flux de matière, flux de chaleur) | scalaire |
| vecteur (vitesse, champ magnétique) | tenseur rang 2 (contrainte, Maxwell) | vecteur |

$F(u, \nabla u)$ se lit : *le flux dépend de l'état et de son gradient* — couvrant à la fois l'advection ($F \propto u$) et la diffusion ($F \propto \nabla u$) dans une seule notation.

**Une mise en garde de notation, car elle peut réellement prêter à confusion.** $u$ désigne un champ scalaire dans la plupart des domaines ci-dessous (concentration, température) mais un champ vectoriel dans quelques-uns (composantes de vitesse, champ magnétique, la paire déplacement/vitesse $(u, w)^\top$) — le même symbole, des équations d'apparence identique, un rang différent. Là où $u$ est scalaire, $\nabla u$ est sans ambiguïté un vecteur et $\nabla\cdot F$ un scalaire, exactement comme ci-dessus. Là où $u$ est lui-même un vecteur, $\nabla u$ devient un tenseur de rang 2 et $F(u,\nabla u)$ une divergence de ce tenseur — le système de [Saint-Venant](#écoulement-à-surface-libre--saint-venant) ci-dessous en est l'exemple concret le plus clair.

### Structure numérique commune

Quelle que soit la physique, la structure discrète est toujours la même :

```
u          →  champ discrétisé sur les nœuds du maillage
∇u         →  gradient approché aux faces (différences finies, volumes finis, FEM)
∇·F        →  bilan de flux aux faces → valeur nodale
f(u,x,t)   →  S − ∇·F, assemblé en un seul membre de droite
∂u/∂t      →  intégrateur temporel (Euler, Runge-Kutta, Dormand-Prince…)
```

Les sections suivantes montrent, pour huit domaines physiques, comment l'équation originelle se transforme en cette forme unique — chacune se terminant par la paire explicite $u(\mathbf{x},t)$/$f(u,\mathbf{x},t)$, qui est ce qui est réellement discrétisé dans l'espace et intégré dans le temps.

---

## Transport chromatographique

**Phénomène.** Un soluté injecté dans une colonne remplie d'un garnissage solide est entraîné par l'écoulement (advection) tout en se dispersant longitudinalement (dispersion axiale) et en s'échangeant avec la phase stationnaire (adsorption). C'est le cas de référence d'oxiflow, hérité du projet [chromatography](https://github.com/biface/chromatography/) et reformulé sur la base du moteur générique.

**Équation originelle** (bilan de matière sur la phase mobile, colonne 1D) :

$$\frac{\partial c}{\partial t} + v\frac{\partial c}{\partial z} = D_{ax}\frac{\partial^2 c}{\partial z^2} - F_{\text{ads}}(c)$$

**Transformation.** On regroupe les termes spatiaux en un flux unique $F$ et on identifie le terme source :

$$\frac{\partial c}{\partial t} + \frac{\partial}{\partial z}\ \underbrace{\left(v\ c - D_{ax}\frac{\partial c}{\partial z}\right)}_{F} = \underbrace{-F_{\text{ads}}(c)}_{S}$$

Le flux $F = vc - D_{ax}\ \nabla c$ combine le transport advectif (proportionnel à $c$) et le flux dispersif (proportionnel à $\nabla c$, loi de Fick).

En isolant $\partial c/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ est ce qui déplace le champ dans l'espace sans en créer ni en détruire — ici, advection plus dispersion, transportant le soluté le long de la colonne. $S$ est ce qui change le champ localement, indépendamment du transport — ici, le puits d'adsorption qui retire du soluté de la phase mobile. En substituant les deux :

$$f(u,\mathbf{x},t) = -F_{\text{ads}}(c) - \frac{\partial}{\partial z}\left(vc - D_{ax}\frac{\partial c}{\partial z}\right)$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $u(z,t) = c(z, t)$ | champ primaire | `ContextValue::ScalarField` |
| $D_{ax}$ | coefficient de dispersion axiale | `ContextVariable::External { name: "D_ax" }` → `ContextValue::Scalar` |
| Paramètres _isotherme_ | Henry, capacité, sélectivité… | `ContextVariable::External { name: "…" }` → `ContextValue::Scalar`|
| Conditions aux limites | Danckwerts (Robin entrée · Neumann sortie) | `BoundaryCondition` ([v0.2.0](https://github.com/biface/oxiflow/milestone/13)) |
| $f(u,\mathbf{x},t) = -F_{\text{ads}}(c) - \dfrac{\partial}{\partial z}\!\left(vc - D_{ax}\dfrac{\partial c}{\partial z}\right)$ | membre de droite réellement intégré | assemblé par `PhysicalModel::compute_physics()` |

Nombre de Péclet : $\text{Pe} = vL/D_{ax}$. Pour $\text{Pe} > 50$, les conditions aux limites de Dirichlet simplifié sont acceptables ; sinon les conditions de Danckwerts (Robin entrée, Neumann sortie) sont requises.

**Outillage recommandé.** Les isothermes non linéaires produisent couramment des fronts de concentration raides (chocs auto-raidissants en adsorption compétitive de type Langmuir), donc un schéma WENO ou le mélange adaptatif, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), conviennent mieux qu'un schéma en volumes finis brut. Le côté temporel doit-il être [implicite](Implicit-solvers) ou peut-il rester [explicite](Explicit-solvers) : tout dépend de l'échelle de temps propre de la cinétique d'adsorption par rapport à la convection — un équilibre local rapide (un terme d'adsorption $F_{\text{ads}}$ raide) appelle Euler implicite ou la formule de différentiation rétrograde d'ordre 2 ; une cinétique réellement limitante (pas raide) laisse la méthode de Runge-Kutta d'ordre 4 ou la méthode de Dormand-Prince s'associer naturellement au même schéma spatial d'ordre élevé, en suivant le [principe d'appariement des ordres](Numerical-integrators).

---

## Transfert thermique transitoire

**Phénomène.** La chaleur se conserve : la variation d'énergie interne d'un volume de contrôle est égale au flux conductif net entrant (loi de Fourier : $\mathbf{q} = -\lambda\nabla T$) plus les sources volumiques (effet Joule, réaction chimique, rayonnement absorbé…).

**Équation originelle** (bilan d'énergie) :

$$\rho C_p \frac{\partial T}{\partial t} = \nabla \cdot (\lambda \nabla T) + Q(\mathbf{x}, t)$$

**Transformation.** On divise par $\rho C_p$ et on transfère le terme de flux au membre gauche :

$$\frac{\partial T}{\partial t} + \nabla \cdot \underbrace{\ \left(-\frac{\lambda}{\rho C_p}\nabla T\right)}_{F} = \underbrace{\frac{Q}{\rho C_p}}_{S}$$

En isolant $\partial T/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ est le flux conductif — la chaleur se déplaçant dans l'espace, du chaud vers le froid, selon la loi de Fourier — sans rien créer ni détruire par lui-même. $S$ est la source volumique — effet Joule, réaction, rayonnement absorbé — ajoutée ou retirée localement, indépendamment de la conduction. Avec $\alpha = \lambda/\rho C_p$ (diffusivité thermique) constante, substituer les deux effondre la divergence de flux en un laplacien :

$$f(u,\mathbf{x},t) = \frac{Q}{\rho C_p} + \alpha\ \nabla^2 T$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $u(\mathbf{x},t) = T(\mathbf{x}, t)$ | champ de température | `ContextValue::ScalarField` |
| $\alpha = \lambda/\rho C_p$ | diffusivité thermique | `ContextVariable::External { name: "alpha" }` → `ContextValue::Scalar` |
| conditions aux limites | Dirichlet · Neumann · Robin | `BoundaryCondition` ([v0.2.0](https://github.com/biface/oxiflow/milestone/13)) |
| $f(u,\mathbf{x},t) = \dfrac{Q}{\rho C_p} + \alpha\ \nabla^2 T$ | membre de droite réellement intégré | assemblé par `PhysicalModel::compute_physics()` |

**Outillage recommandé.** C'est de la diffusion pure, sans front à capturer, donc un simple schéma en différences finies ou en volumes finis, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), suffit — un schéma WENO ou un limiteur ajouterait du coût sans rien apporter. La limite de stabilité diffusive (le pas de temps doit décroître avec le carré du pas d'espace) rend un intégrateur explicite prohibitivement coûteux sur un maillage fin ; [Euler implicite ou Crank-Nicolson](Implicit-solvers) supprime entièrement cette restriction. La précision au second ordre de Crank-Nicolson en fait généralement le meilleur choix par défaut ici — rien dans ce domaine ne force un comportement assez raide pour que son absence de L-stabilité pose un problème en pratique.

---

## Systèmes réaction-diffusion

**Phénomène.** Deux espèces chimiques (ou biologiques) diffusent dans un milieu et réagissent localement. Selon le rapport des diffusivités $D_u/D_v$ et la cinétique choisie, ces systèmes produisent spontanément des structures spatiales périodiques (instabilité de Turing, motifs de Gray–Scott, oscillations de type FitzHugh–Nagumo). Ils sont le paradigme du phénomène d'auto-organisation en milieu réactif.

**Équations originelles** (système couplé ; cinétique de réaction renommée $R_u$/$R_v$ ici, puisque $f$/$g$ entrerait sinon en collision avec le $f(u,\mathbf{x},t)$ canonique utilisé sur toute cette page) :

$$\frac{\partial u}{\partial t} = D_u\ \nabla^2 u + R_u(u, v), \qquad \frac{\partial v}{\partial t} = D_v\ \nabla^2 v + R_v(u, v)$$

**Transformation.** Chaque équation se met sous forme canonique indépendamment ; le couplage passe par $S$ :

$$\frac{\partial u}{\partial t} + \nabla \cdot \underbrace{(-D_u\ \nabla u)}_{F_u} = \underbrace{R_u(u, v)}_{S_u}$$

$$\frac{\partial v}{\partial t} + \nabla \cdot \underbrace{(-D_v\ \nabla v)}_{F_v} = \underbrace{R_v(u, v)}_{S_v}$$

En isolant les deux dérivées temporelles, on obtient la forme vectorielle réellement transmise à un solveur :

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u},\mathbf{x},t), \qquad \mathbf{u} = (u,v)^\top$$

$F_u$/$F_v$ sont ce que la diffusion de chaque espèce déplace dans l'espace, chacune de son côté ; $S_u = R_u$/$S_v = R_v$ sont ce que la cinétique de réaction locale crée ou consomme, indépendamment du transport — exactement là où les deux espèces se couplent, puisque $R_u$ dépend de $v$ et $R_v$ de $u$. En substituant les deux composantes :

$$f(\mathbf{u},\mathbf{x},t) = \bigl(\ R_u(u,v) + D_u\ \nabla^2 u,\ \ R_v(u,v) + D_v\ \nabla^2 v\ \bigr)^\top$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $\mathbf{u}(\mathbf{x},t) = (u, v)^\top$ | état multi-composant | `ContextValue::VectorField` ($n_\text{nœuds} \times 2$) |
| $D_u,\ D_v$ | diffusivités des espèces | `ContextVariable::External { name: "D_u" }`, `"D_v"` → `ContextValue::Scalar` |
| $f(\mathbf{u},\mathbf{x},t) = \bigl(R_u(u,v)+D_u\nabla^2 u,\ \ R_v(u,v)+D_v\nabla^2 v\bigr)^\top$ | membre de droite réellement intégré — couplage non linéaire via $R_u$/$R_v$ | assemblé par `PhysicalModel::compute_physics()` |

Support multi-composant complet au jalon [v0.3.0](https://github.com/biface/oxiflow/milestone/14).

**Outillage recommandé.** Les régimes excitables ou à motifs (Gray–Scott, FitzHugh–Nagumo) développent des fronts mobiles assez raides pour nécessiter un schéma WENO ou le mélange adaptatif, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), plutôt qu'un simple schéma en différences finies ou en volumes finis. Les cinétiques de réaction $R_u$ et $R_v$ sont souvent bien plus rapides que la diffusion — réellement raides — exactement le cas pour lequel existent les [intégrateurs implicites](Implicit-solvers). Si seul le terme de réaction est raide tandis que la diffusion reste modérée, l'[approche mixte implicite-explicite](Temporal-integration) (diffusion explicite, réaction implicite) évite de payer une résolution implicite complète sur tout le membre de droite.

---

## Écoulement en milieu poreux — Darcy / Richards

**Phénomène.** L'eau s'écoule dans un sol sous l'effet d'un gradient de potentiel hydraulique $\psi$ (pression + gravité). En zone saturée, la loi de Darcy est linéaire. En zone non saturée, la conductivité hydraulique $K(\theta)$ dépend fortement de la teneur en eau $\theta$ — c'est l'équation de Richards, qui gouverne l'infiltration, le drainage et la redistribution de l'eau dans les sols.

**Équation originelle** (conservation du volume d'eau) :

$$\frac{\partial \theta}{\partial t} = \nabla \cdot \bigl(K(\theta)\ \nabla \psi\bigr)$$

**Transformation.** On transfère le terme de flux au membre gauche :

$$\frac{\partial \theta}{\partial t} + \nabla \cdot \underbrace{\bigl(-K(\theta)\ \nabla \psi\bigr)}_{F} = \underbrace{0}_{S}$$

En isolant $\partial\theta/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ est le flux de Darcy — l'eau se déplaçant dans l'espace poral sous le gradient de potentiel hydraulique, seul mécanisme à l'œuvre ici. $S = 0$ : rien n'est créé ni détruit localement, le volume d'eau est exactement conservé. En substituant :

$$f(u,\mathbf{x},t) = \nabla\cdot\bigl(K(\theta)\ \nabla\psi\bigr)$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $u(\mathbf{x},t) = \theta(\mathbf{x}, t)$ | teneur en eau volumique | `ContextValue::ScalarField` |
| $\psi$ | potentiel hydraulique | `ContextValue::ScalarField` |
| $K(\theta)$ | conductivité non linéaire | `ContextCalculator` dédié → `ContextValue::ScalarField` |
| $f(u,\mathbf{x},t) = \nabla\cdot\bigl(K(\theta)\ \nabla\psi\bigr)$ | membre de droite réellement intégré — pas de source, conservation exacte | assemblé par `PhysicalModel::compute_physics()` |

**Outillage recommandé.** Un schéma en volumes finis, décrit sur la page des [intégrateurs spatiaux](Spatial-integrators), est le choix naturel — le flux de Darcy est conservatif par construction, et le front d'humidification, parfois raide, a rarement besoin de la puissance de capture de choc d'un schéma WENO. La forte non-linéarité de $K(\theta)$ est la vraie difficulté : c'est un problème raide d'école, et [Euler implicite ou la formule de différentiation rétrograde d'ordre 2](Implicit-solvers) — choisi pour la stabilité, pas la précision, en suivant le raisonnement général ci-dessus — est la pratique standard pour l'équation de Richards. Un schéma explicite exigerait un pas de temps d'une petitesse impraticable partout où $K(\theta)$ est grand.

---

## Écoulement à surface libre — Saint-Venant

**Phénomène.** Les équations de Saint-Venant (1871) décrivent l'écoulement d'une lame d'eau peu profonde : crues, tsunamis, lahars, vidange de lacs. Elles résultent de l'intégration verticale des équations de Navier–Stokes sous hypothèse hydrostatique. Le système couple la conservation de la masse (continuité) et la conservation de la quantité de mouvement.

**Équations originelles** (profondeur $h$, vitesse profil-moyenne $\mathbf{v}$) :

$$\frac{\partial h}{\partial t} + \nabla \cdot (h\mathbf{v}) = 0$$

$$\frac{\partial (h\mathbf{v})}{\partial t} + \nabla \cdot \!\left(h\mathbf{v} \otimes \mathbf{v} + \frac{g h^2}{2}\ \mathbf{I}\right) = -gh\ \nabla z_b + \frac{1}{\rho}\ \boldsymbol{\tau}_b$$

**Transformation.** L'état est le vecteur conservatif $\mathbf{U} = (h,\  h v_x,\  h v_y)^\top$ :

$$\frac{\partial \mathbf{U}}{\partial t} + \nabla \cdot \underbrace{\mathcal{F}(\mathbf{U})}_{F} = \underbrace{\mathbf{S}(h, \mathbf{v})}_{S}$$

avec $\mathcal{F}$ le tenseur de flux hyperbolique (flux de masse + pression hydrostatique + advection de quantité de mouvement) et $S$ le terme source topographique et de frottement basal.

En isolant $\partial\mathbf{U}/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial \mathbf{U}}{\partial t} = f(\mathbf{U},\mathbf{x},t), \qquad f(\mathbf{U},\mathbf{x},t) = S - \nabla\cdot F$$

**Ce qu'est réellement le tenseur de flux $\mathcal{F}(\mathbf{U})$.** L'état $\mathbf{U}$ a 3 composantes (masse, quantité de mouvement en $x$, en $y$) sur un domaine 2D ($x,y$) — son flux n'est donc pas un simple vecteur mais un tableau $3\times2$ $F_{i,j}$ : $i$ indexe la grandeur conservée (la ligne), $j$ indexe la direction spatiale (la colonne) :

| $i$ — grandeur conservée | $j=x$ | $j=y$ |
|---|---|---|
| $i=1$ — masse | $F_{1,x} = hv_x$ | $F_{1,y} = hv_y$ |
| $i=2$ — quantité de mouvement en $x$ | $F_{2,x} = hv_x^2+\tfrac12 gh^2$ | $F_{2,y} = hv_xv_y$ |
| $i=3$ — quantité de mouvement en $y$ | $F_{3,x} = hv_xv_y$ | $F_{3,y} = hv_y^2+\tfrac12 gh^2$ |

Les lignes 2 et 3 portent chacune un terme advectif (type $hv_xv_y$) et le terme de pression hydrostatique ($\tfrac12 gh^2$, issu du terme $\tfrac{gh^2}{2}\mathbf{I}$ de l'équation originelle). $\nabla\cdot\mathcal{F}(\mathbf{U})$ ne contracte que l'indice spatial $j$ (les colonnes) — la ligne $i$ devient $\partial_x F_{i,x} + \partial_y F_{i,y}$ — redonnant un simple vecteur à 3 composantes, une équation de bilan par grandeur conservée, correspondant exactement aux 3 composantes de $\partial\mathbf{U}/\partial t$ elles-mêmes. Même règle "la divergence réduit le rang d'un cran" que pour tout autre domaine de cette page ; la seule différence est que l'état lui-même est déjà vectoriel, donc le flux porte un indice spatial *en plus* des composantes propres de l'état, et la divergence retire exactement cet indice-là.

$F=\mathcal{F}(\mathbf{U})$ est ce que la masse et la quantité de mouvement transportent dans l'espace de cette façon — advection, pression — ne créant ni ne détruisant rien par elles-mêmes. $S$ est ce qui change localement, indépendamment du transport : la gravité agissant sur le fond en pente, et le frottement au fond du chenal. En substituant les deux :

$$f(\mathbf{U},\mathbf{x},t) = -gh\ \nabla z_b + \frac{1}{\rho}\ \boldsymbol{\tau}_b - \nabla\cdot\mathcal{F}(\mathbf{U})$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $\mathbf{U}(\mathbf{x},t) = (h, hv_x, hv_y)^\top$ | vecteur conservatif | `ContextValue::VectorField` ($n_\text{nœuds} \times 3$) |
| $z_b$ | topographie du fond | `ContextVariable::External { name: "z_b" }` → `ContextValue::ScalarField` |
| $\boldsymbol{\tau}_b$ | frottement basal | `ContextVariable::External { name: "tau_b" }` → `ContextValue::VectorField` |
| $f(\mathbf{U},\mathbf{x},t) = -gh\ \nabla z_b + \frac{1}{\rho}\boldsymbol{\tau}_b - \nabla\cdot\mathcal{F}(\mathbf{U})$ | membre de droite réellement intégré | `PhysicalModel::compute_physics()` — schéma FV avec limiteur |

Ce cas illustre la pleine puissance du framework : un système hyperbolique non linéaire couplé entre dans la forme canonique sans modification de l'infrastructure numérique.

Critère de sortie au jalon [v0.3.0](https://github.com/biface/oxiflow/milestone/14) : proto lahar–lac sur grilles structurées couplées.

**Outillage recommandé.** Ce système est hyperbolique et forme des chocs par nature (ressauts hydrauliques, fronts de rupture de barrage), donc il faut un schéma en volumes finis avec limiteur, ou un schéma WENO, tous deux décrits sur la page des [intégrateurs spatiaux](Spatial-integrators) — jamais un schéma en volumes finis centré brut, qui oscillerait au niveau du front. Côté temporel, ceci s'associe naturellement à un [intégrateur explicite](Explicit-solvers) comme la méthode de Runge-Kutta d'ordre 4 ou la méthode de Dormand-Prince : la condition de stabilité advective (la condition de Courant-Friedrichs-Lewy, définie plus bas) plafonne déjà le pas de temps à une valeur raisonnable pour des raisons de précision, donc il ne reste généralement aucune raideur justifiant le coût d'une résolution implicite — à moins que le frottement basal ne devienne localement très fort, auquel cas traiter ce terme source implicitement (une variante point-implicite, non couverte par les intégrateurs de ce wiki en l'état) mérite d'être envisagé.

---

## Transport électrochimique — Nernst-Planck

**Phénomène.** Dans un électrolyte, les ions migrent sous deux forces simultanées : le gradient de concentration (diffusion de Fick) et le gradient de potentiel électrique (migration sous champ). L'équation de Nernst–Planck (1888–1890) est la loi de transport fondamentale des cellules électrochimiques, des membranes biologiques et des supercondensateurs.

**Équation originelle** (espèce ionique $i$ de charge $z_i$) :

$$\frac{\partial c_i}{\partial t} = \nabla \cdot \!\left(D_i\ \nabla c_i + \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right) + R_i(\mathbf{c})$$

**Transformation.** On regroupe diffusion et migration en un flux unique et on transfère au membre gauche :

$$\frac{\partial c_i}{\partial t} + \nabla \cdot \underbrace{\!\left(-D_i\ \nabla c_i - \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right)}_{F_i} = \underbrace{R_i(\mathbf{c})}_{S_i}$$

En isolant $\partial c_i/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S_i - \nabla\cdot F_i$$

$F_i$ est ce qui déplace l'ion $i$ dans l'espace sous deux forces combinées — diffusion de Fick et migration sous champ — sans le créer ni le détruire. $S_i = R_i(\mathbf{c})$ est ce que les réactions électrochimiques locales produisent ou consomment, indépendamment du transport. En substituant :

$$f(u,\mathbf{x},t) = R_i(\mathbf{c}) + \nabla\cdot\left(D_i\ \nabla c_i + \frac{z_i D_i}{RT}\ c_i\ \nabla\varphi\right)$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $u(\mathbf{x},t) = c_i(\mathbf{x}, t)$ | concentration de l'espèce $i$ | `ContextValue::ScalarField` (par espèce) |
| $D_i$ | coefficient de diffusion ionique | `ContextVariable::External { name: "D_i" }` → `ContextValue::Scalar` |
| $\varphi$ | potentiel électrique | `ContextValue::ScalarField` — domaine couplé [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| $f(u,\mathbf{x},t) = R_i(\mathbf{c}) + \nabla\cdot\left(D_i\nabla c_i + \frac{z_iD_i}{RT}c_i\nabla\varphi\right)$ | membre de droite réellement intégré — non linéaire via $R_i$ | assemblé par `PhysicalModel::compute_physics()` |

Le potentiel $\varphi$ est lui-même solution d'une équation de Poisson couplée — cas typique de couplage fort inter-domaines [v0.3.0](https://github.com/biface/oxiflow/milestone/14).

**Outillage recommandé.** La migration sous champ électrique fort produit des couches limites raides près des électrodes — un schéma WENO ou le mélange adaptatif, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), les résout sans osciller, ce qu'un simple schéma en différences finies ou en volumes finis ne parvient généralement pas à faire. Le couplage à l'équation de Poisson pour le potentiel $\varphi$, ajouté à la cinétique de réaction d'électrode intégrée dans $R_i$, est habituellement assez raide pour que [Euler implicite ou la formule de différentiation rétrograde d'ordre 2](Implicit-solvers) soit le choix par défaut le plus sûr face à un schéma explicite — en particulier une fois le maillage raffiné près de la couche limite, ce qui rend la condition de stabilité diffusive punitive pour un intégrateur explicite.

---

## Diffusion magnétique résistive

**Phénomène.** Dans un milieu conducteur (plasma, métal en fusion, noyau terrestre), un champ magnétique variable induit des courants (loi de Faraday) qui à leur tour génèrent un champ magnétique (loi d'Ampère). La résistivité du milieu dissipe ces courants : le champ diffuse et s'atténue. C'est la magnétohydrodynamique basse fréquence, pertinente pour la conception de tokamaks, le chauffage par induction et la géodynamo.

**Équation originelle** (régime diffusif, $\mathbf{B}$ champ magnétique, $\mu$ perméabilité, $\sigma$ conductivité) :

$$\frac{\partial \mathbf{B}}{\partial t} = \frac{1}{\mu\sigma}\ \nabla^2 \mathbf{B}$$

**Transformation.** En réécrivant $\nabla^2\mathbf{B} = \nabla(\nabla\cdot\mathbf{B}) - \nabla\times(\nabla\times\mathbf{B})$ et en utilisant $\nabla\cdot\mathbf{B}=0$ :

$$\nabla^2\mathbf{B} = -\nabla\times(\nabla\times\mathbf{B}) = \nabla\cdot(\nabla\mathbf{B})$$

ce qui donne :

$$\frac{\partial \mathbf{B}}{\partial t} + \nabla \cdot \underbrace{\!\left(-\frac{1}{\mu\sigma}\ \nabla\mathbf{B}\right)}_{F} = \underbrace{0}_{S}$$

En isolant $\partial\mathbf{B}/\partial t$, on obtient la forme réellement transmise à un solveur :

$$\frac{\partial u}{\partial t} = f(u,\mathbf{x},t), \qquad f(u,\mathbf{x},t) = S - \nabla\cdot F$$

$F$ est le flux diffusif résistif — le champ se propageant et s'atténuant dans le milieu conducteur, rien de plus. $S=0$ : dans ce régime libre (sans source), rien ne génère ni ne détruit de champ par lui-même. Avec $\eta = 1/\mu\sigma$ (diffusivité magnétique) constante, substituer effondre la divergence de flux en un laplacien :

$$f(u,\mathbf{x},t) = \eta\ \nabla^2\mathbf{B}$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $u(\mathbf{x},t) = \mathbf{B}(\mathbf{x}, t)$ | champ magnétique | `ContextValue::VectorField` (3D) |
| $\eta = 1/\mu\sigma$ | diffusivité magnétique | `ContextVariable::External { name: "eta" }` → `ContextValue::Scalar` |
| $f(u,\mathbf{x},t) = \eta\ \nabla^2\mathbf{B}$ | membre de droite réellement intégré — pas de source, régime libre | assemblé par `PhysicalModel::compute_physics()` |

La méthode des éléments finis sur maillage non structuré est requise pour les géométries réalistes — jalon v0.11.0 (J11, [DA-049](https://github.com/biface/oxiflow/issues/150)/[DD-050](https://github.com/biface/oxiflow/issues/151)).

**Outillage recommandé.** Même caractère que le transfert thermique — diffusion pure, régulière en dehors de toute nappe de courant — donc un simple schéma en différences finies ou en volumes finis, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), suffit dans le régime libre couvert par cette section. La limite de stabilité diffusive rend à nouveau [Euler implicite ou Crank-Nicolson](Implicit-solvers) le choix pratique face à un intégrateur explicite, puisque le terme diffusif imposerait sinon un pas de temps d'une petitesse punitive.

---

## Dynamique structurale — systèmes du second ordre

**Phénomène.** Les structures mécaniques (poutres, plaques, coques) soumises à des charges dynamiques obéissent à la deuxième loi de Newton généralisée. L'équation résultante est du second ordre en temps. En introduisant la vitesse comme variable auxiliaire, on la ramène à un système du premier ordre compatible avec la forme canonique — sans perte de généralité et sans modifier l'intégrateur.

**Équation originelle** (vibrations amorties avec raideur $K$, amortissement $C$, force $F$) :

$$\frac{\partial^2 u}{\partial t^2} + C\frac{\partial u}{\partial t} + Ku = F(\mathbf{x}, t)$$

**Transformation.** On introduit $w = \partial u/\partial t$ et on écrit le système du premier ordre :

$$\frac{\partial u}{\partial t} + \nabla \cdot \underbrace{0}_{F_u} = \underbrace{w}_{S_u}$$

$$\frac{\partial w}{\partial t} + \nabla \cdot \underbrace{(-\alpha\ \nabla u)}_{F_w} = \underbrace{F/\rho - Cw}_{S_w}$$

où $K$ est l'opérateur de raideur spatiale (pour l'élasticité linéaire : $K = -\nabla\cdot(\mathbb{C}:\nabla)$, tenseur des rigidités $\mathbb{C}$).

En empilant $\mathbf{u} = (u, w)^\top$, on obtient la forme vectorielle réellement transmise à un solveur — c'est le cas $\delta \ne 0$ de la [forme canonique](#forme-canonique) ci-dessus ($\gamma=C$, $\delta=1$) :

$$\frac{\partial \mathbf{u}}{\partial t} = f(\mathbf{u},\mathbf{x},t)$$

La première ligne est définitionnelle (la variation de $u$ *est*, par construction, $w$ — ni flux ni source). Dans la seconde ligne, $F_w = -\alpha\ \nabla u$ est le flux élastique qui transporte la contrainte à travers la structure ; $S_w$ est ce qui change la vitesse localement, indépendamment de ce transport interne — la force externe $F/\rho$ et l'amortissement $-Cw$. En substituant les deux composantes :

$$f(\mathbf{u},\mathbf{x},t) = \Bigl(\ w,\ \ \dfrac{F}{\rho} - Cw + \nabla\cdot(\alpha\ \nabla u)\ \Bigr)^\top$$

**Forme canonique :**

| Terme | Rôle | Abstraction oxiflow |
|---|---|---|
| $\mathbf{u}(\mathbf{x},t) = (u, w)^\top$ | déplacement + vitesse | `ContextValue::VectorField` ($n_\text{nœuds} \times 2$) |
| $\alpha$ | module de raideur effectif | `ContextVariable::External { name: "alpha" }` → `ContextValue::Scalar` |
| $C$ | coefficient d'amortissement | `ContextVariable::External { name: "C" }` → `ContextValue::Scalar` |
| $f(\mathbf{u},\mathbf{x},t) = \bigl(w,\ \ \frac{F}{\rho}-Cw+\nabla\cdot(\alpha\nabla u)\bigr)^\top$ | membre de droite réellement intégré | assemblé par `PhysicalModel::compute_physics()` |

Intégrateurs Newmark $\beta$ et HHT $\alpha$ prévus au jalon [v0.4.0](https://github.com/biface/oxiflow/milestone/15), qui conservent les propriétés de stabilité des schémas implicites nécessaires à la dynamique structurale.

**Outillage recommandé.** Ce domaine inverse le défaut habituel piloté par la stabilité. Les ondes élastiques oscillent réellement, et cette oscillation *est* la physique — la forte propriété d'amortissement de l'[Euler implicite](Implicit-solvers) (appelée L-stabilité, un atout partout ailleurs sur cette page) supprime activement les modes de vibration que la simulation est censée capturer. En attendant l'arrivée des intégrateurs Newmark ou HHT (ciblés pour v0.10.0, DD-030/[DD-030](https://github.com/biface/oxiflow/issues/81)), un [intégrateur explicite](Explicit-solvers) — la méthode de Runge-Kutta d'ordre 4, ou la méthode de Dormand-Prince pour son pas adaptatif — est le choix le plus honnête pour suivre correctement amplitude et phase, au prix habituel, pour un intégrateur explicite, d'un pas de temps limité par la condition de stabilité. Spatialement, un simple schéma en différences finies ou en volumes finis, décrits sur la page des [intégrateurs spatiaux](Spatial-integrators), suffit pour des champs élastiques réguliers ; seule une véritable discontinuité de contrainte appellerait quelque chose de plus pointu.

---

## Stabilité numérique — la condition de Courant-Friedrichs-Lewy

Pour les intégrateurs explicites (Euler, Runge-Kutta d'ordre 4), la stabilité exige que l'information physique ne parcoure pas plus d'une maille par pas de temps :

$$\text{Nombre de Courant} = \frac{v\ \Delta t}{\Delta x} \leq 1$$

`Mesh::characteristic_length()` fournit $\Delta x$ sans exposer la structure interne du maillage [v0.1.0](https://github.com/biface/oxiflow/milestone/12). `TimeConfiguration::save_every` limite la taille de `SimulationResult` sur les longues simulations.
