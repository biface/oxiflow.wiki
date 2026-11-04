<a name="English"></a>
# Spatial integrators

🇬🇧 English | [🇫🇷 Français](#French)

A time integrator advances $d\mathbf{u}/dt = \mathbf{f}(\mathbf{u}, t)$; this page is about how $\mathbf{f}$ is obtained in the first place, by replacing the spatial derivatives of the equation with arithmetic on a finite set of numbers. It starts with the theory (which families of methods exist, why oxiflow uses finite differences and finite volumes, and what any scheme for transport has to deal with), then describes how oxiflow organises and runs its schemes.

- [The subject: discretising space](#the-subject-discretising-space)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: discretising space

In the method of lines described in [Numerical integrators](Numerical-integrators#English), space is discretised first. A **spatial scheme** takes the $N$ numbers that stand for the field and returns, for each of them, an approximation of the spatial part of the equation, here the flux divergence $\nabla \cdot F$. Three questions define a scheme:

1. **What the numbers represent.** The value of the field at a point, its average over a small volume, or the coefficients of the field written as a sum of known functions.
2. **How a derivative is built from them.** By combining neighbouring values (a *stencil*), or by differentiating the known functions exactly.
3. **How the edges are closed.** A stencil centred on the last node reaches outside the domain; something has to replace the missing neighbours.

### The families of spatial discretisation

Each answer to the first question gives a family of methods:

| Family | The numbers are | A derivative comes from | Strengths | In oxiflow |
|---|---|---|---|---|
| Finite differences | point values at the nodes | Taylor expansion between neighbouring nodes | simplest to write and analyse | implemented, 1D uniform grid |
| Finite volumes | averages over cells | fluxes through the cell faces | conserves the transported quantity exactly | implemented, 1D uniform grid |
| Finite elements | coefficients of piecewise polynomials on a mesh | the weak (integrated) form of the equation | arbitrary geometry, unstructured meshes | unstructured meshes at v0.11.0 [J11] ([DD-050](https://github.com/biface/oxiflow/issues/151)), assembly at v0.12.0 [J12] |
| Spectral methods | coefficients of global functions (Fourier, Chebyshev) | exact differentiation of those functions | very high accuracy on smooth solutions | v0.19.0 [J19] ([DA-024](https://github.com/biface/oxiflow/issues/63)) |

A different route avoids discretising the derivative at all: the **method of characteristics** follows the curves along which a transport equation carries information. It gives exact solutions for simple transport problems and is useful as a reference, but it does not extend to diffusion or to general multi-dimensional problems; oxiflow does not implement it and no milestone carries it.

### Why finite differences and finite volumes first

oxiflow's first mesh is a uniform 1D grid (`UniformGrid1D`), and its first problems (chromatography, heat transfer, reaction–diffusion, lahars) mix diffusion with transport that forms sharp fronts. Three reasons follow from that:

- **They match the mesh.** On a uniform grid, a stencil is a fixed combination of neighbours with known weights. Finite elements need an assembly step (basis functions, quadrature, global matrices) that pays off on unstructured meshes, which arrive with the finite-element milestones above.
- **They handle fronts.** A spectral method represents the solution by smooth global functions; at a discontinuity those functions oscillate across the whole domain (the Gibbs phenomenon). Finite volumes, combined with the nonlinear schemes described below, keep a front sharp without oscillating.
- **They give banded systems.** Each unknown depends only on a few neighbours, so the Jacobian an implicit integrator needs has a narrow band around its diagonal. The implicit solvers exploit that band directly ([Solving machinery](Solving-machinery#English)).

The two families are used for different jobs. A finite-difference derivative is a building block a model combines as it needs, for example $u \cdot \partial u / \partial x$ in Burgers' equation. A finite-volume scheme computes the whole flux divergence and guarantees conservation, which the next section explains.

## Mathematical formulation

### Conservation laws

The canonical form of oxiflow is a **conservation law**:

```math
\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)
```

$u$ is the density of a quantity (mass, heat, momentum), $F$ its flux (how much crosses a unit area per unit time) and $S$ a source. Integrated over a segment $`C_i = (x_{i-1/2}, x_{i+1/2})`$ of length $\Delta x$, the divergence becomes the difference of the fluxes at the two ends:

```math
\frac{d}{dt} \int_{C_i} u \, dx = F(x_{i-1/2}) - F(x_{i+1/2}) + \int_{C_i} S \, dx
```

This **integral form** says what the equation means physically: the amount in a segment changes only by what flows in or out through its ends, plus what the source creates. It also stays valid where $u$ jumps, at a shock or a concentration front, where the derivatives of the local form do not exist. The Lax–Wendroff theorem (1960) makes this a practical rule: a scheme written in conservative form that converges does converge to a solution of the integral form, with the correct speed for its fronts; a scheme that is not conservative can converge to a front that travels at the wrong speed.

### Finite differences: consistency and order

A finite-difference scheme works with the point values $`u_i = u(x_i)`$ on nodes spaced $\Delta x$ apart. Taylor's formula relates a neighbour to the node:

```math
u_{i+1} = u_i + \Delta x \cdot u'_i + \frac{\Delta x^2}{2} \cdot u''_i + \frac{\Delta x^3}{6} \cdot u'''_i + \dots
```

Rearranging gives the three stencils oxiflow uses, with the leading term of their error:

```math
\frac{u_{i+1} - u_i}{\Delta x} = u'_i + \frac{\Delta x}{2} \cdot u''_i + \dots \qquad \frac{u_{i+1} - u_{i-1}}{2 \cdot \Delta x} = u'_i + \frac{\Delta x^2}{6} \cdot u'''_i + \dots
```

```math
\frac{u_{i-1} - 2 \cdot u_i + u_{i+1}}{\Delta x^2} = u''_i + \frac{\Delta x^2}{12} \cdot u''''_i + \dots
```

The difference between a stencil and the exact derivative is its **truncation error**. A scheme is **consistent** if that error goes to zero with $\Delta x$, and of **order** $p$ if it behaves like $\Delta x^p$: halving $\Delta x$ divides the error by $2^p$. The one-sided difference is of order 1, the centred gradient and the Laplacian of order 2. A check on $u = \sin x$ at $x = 1$:

| $\Delta x$ | one-sided gradient error | centred gradient error | Laplacian error |
|---|---|---|---|
| 0.1 | $-4.29 \cdot 10^{-2}$ | $-9.00 \cdot 10^{-4}$ | $7.01 \cdot 10^{-4}$ |
| 0.05 | $-2.13 \cdot 10^{-2}$ | $-2.25 \cdot 10^{-4}$ | $1.75 \cdot 10^{-4}$ |
| ratio | 2.0 (order 1) | 4.0 (order 2) | 4.0 (order 2) |

The first row also matches the leading terms above: $`-\frac{0.1}{2} \cdot \sin 1 = -4.21 \cdot 10^{-2}`$ and $`-\frac{0.01}{6} \cdot \cos 1 = -9.01 \cdot 10^{-4}`$.

### Finite volumes: cell averages and face fluxes

A finite-volume scheme works with the averages $`\bar{u}_i`$ of $u$ over the cells $`C_i`$. Dividing the integral form by $\Delta x$ gives, with no approximation at all,

```math
\frac{d\bar{u}_i}{dt} = -\frac{F_{i+1/2} - F_{i-1/2}}{\Delta x} + \bar{S}_i
```

where $`F_{i+1/2}`$ is the flux through the face between cells $i$ and $i+1$. The only approximation is the **face flux**: the exact flux needs the value of $u$ on the face, which has to be *reconstructed* from the neighbouring averages. The order of a finite-volume scheme is the order of that reconstruction.

**Discrete conservation.** Each face flux appears twice, with a plus sign for one cell and a minus sign for the other, so summing over all cells cancels every interior face. With three cells, $\Delta x = 1$ and face fluxes 2, 5, 3 and 1 (left to right), the cells change at rates $-(5 - 2) = -3$, $-(3 - 5) = 2$ and $-(1 - 3) = 2$; their sum, 1, is exactly what enters on the left minus what leaves on the right, $2 - 1$. On a periodic domain the two ends are the same face and the total stays constant. This holds whatever the reconstruction, which is why finite volumes are the natural choice for conservation laws.

### Monotonicity and Godunov's theorem

Transport is where the choice of stencil matters most. Take pure advection to the right, $`\partial u / \partial t + v \cdot \partial u / \partial x = 0`$ with $v \gt 0$, and a front sampled as 1, 1, 0, 0 on four consecutive nodes. Look at the second node, which holds the maximum, 1:

- With the **centred** gradient, $`du_2/dt = -v \cdot (u_3 - u_1)/(2 \cdot \Delta x) = v / (2 \cdot \Delta x)`$, which is positive: the maximum grows, and the solution overshoots a value it never had. The same stencil pushes the third node below its neighbours a little later, and the front ends up trailing oscillations.
- With the **upwind** difference, which looks only at the side the flow comes from, $`du_2/dt = -v \cdot (u_2 - u_1)/\Delta x = 0`$: the maximum stays where it is.

A scheme is **monotone** if each new value is a combination of old values with non-negative coefficients; such a scheme never creates a new maximum or minimum. The upwind difference is monotone, but it is only of order 1, and its error acts like an extra diffusion: to second order, it solves $`\partial u / \partial t + v \cdot \partial u / \partial x = (v \cdot \Delta x / 2) \cdot \partial^2 u / \partial x^2`$. With $v$ = 1 mm/s and $\Delta x$ = 1 mm, that numerical diffusion is $5 \cdot 10^{-7}$ m²/s, five hundred times the molecular diffusion of a small solute in water (about $10^{-9}$ m²/s): the front is smeared by the scheme, not by the physics.

**Godunov's theorem (1959)** says this trade-off cannot be escaped with a linear scheme, one whose coefficients do not depend on the solution: a linear scheme that is monotone is at most first-order accurate. Getting both accuracy and no oscillation therefore requires a **nonlinear** scheme, whose stencil adapts to the solution: high order where the field is smooth, upwind-like at a front. The limiters and WENO below are two ways of doing this. Others exist and are not in oxiflow: adding an explicit artificial viscosity to a high-order scheme, flux-corrected transport (Boris and Book), or the essentially non-oscillatory (ENO) schemes that preceded WENO.

The upwind flux also has a second reading. Godunov's method solves, at each face, the exact problem of two constant states meeting (a *Riemann problem*) and takes its flux; for linear advection that exact flux is the upwind one. For nonlinear systems an exact Riemann solver is expensive, and approximate ones are used instead; the lahar reference model, outside the crate, uses one of them (the Rusanov flux) in its own flux operator.

### Total variation and limiters

The **total variation** of a discrete field, $`TV(u) = \sum_i \lvert u_{i+1} - u_i \rvert`$, measures how much it goes up and down. A scheme is **total variation diminishing** (TVD, Harten 1983) if that quantity never grows; it then cannot create oscillations.

A **MUSCL** reconstruction (monotone upstream-centred scheme for conservation laws, van Leer 1979) builds the face value from three cells $a$, $b$, $c$ in the flow direction, starting from the upwind value $b$ and adding a fraction of the downstream slope:

```math
u_{face} = b + \frac{1}{2} \cdot \varphi(r) \cdot (c - b), \qquad r = \frac{b - a}{c - b}
```

$r$ compares the upstream slope with the downstream one. On a smooth, nearly linear field the two slopes agree, $r \approx 1$, and $\varphi(1) = 1$ gives $(b + c)/2$, a second-order reconstruction. At the front 1, 1, 0, $r = 0 / (-1) = 0$, and $\varphi(0) = 0$ gives $b$: the upwind value, which cannot overshoot. The **limiter** $\varphi$ moves continuously between the two. Sweby (1984) showed that the scheme is TVD for an explicit step under the Courant–Friedrichs–Lewy condition when $`0 \le \varphi(r) \le \min(2 \cdot r, 2)`$, and second order where the solution is smooth when $\varphi$ also lies between the MinMod and Superbee limiters. oxiflow implements those two bounds and van Leer's smooth limiter between them:

| Limiter | $\varphi(r)$ | Behaviour |
|---|---|---|
| `MinMod` | $\max(0, \min(1, r))$ | lower bound of the second-order region, the most diffusive |
| `VanLeer` | $`\frac{r + \lvert r \rvert}{1 + \lvert r \rvert}`$ | smooth, between the two |
| `Superbee` | $\max(0, \min(2 \cdot r, 1), \min(r, 2))$ | upper bound, the most compressive |

TVD has a price. At a smooth maximum, say 0.9, 1.0, 0.9, the two slopes have opposite signs, $r = -1$, and every limiter returns $\varphi = 0$: the scheme falls back to first order exactly at the peaks of a smooth solution, and clips them a little at every step. Measured on a periodic sine wave, `MinMod` and `VanLeer` converge at order 1.5 in the mean (L2) and only 1 in the maximum (L∞), the error at the two peaks dominating.

### WENO: weighting candidate reconstructions

Weighted essentially non-oscillatory schemes (WENO; Liu, Osher and Chan 1994, Jiang and Shu 1996) take another route. They compute several low-order reconstructions on shifted sub-stencils and combine them with weights that depend on how smooth each sub-stencil is. With cells $a$, $b$, $c$, the third-order scheme WENO3 uses two candidates and their **ideal weights**:

```math
q_0 = \frac{-a + 3 \cdot b}{2}, \quad q_1 = \frac{b + c}{2}, \qquad d_0 = \frac{1}{3}, \quad d_1 = \frac{2}{3}
```

With the ideal weights the combination is $(-a + 5 \cdot b + 2 \cdot c)/6$, a fixed third-order reconstruction. Each candidate also gets a **smoothness indicator**, $`\beta_0 = (b - a)^2`$ and $`\beta_1 = (c - b)^2`$, large when its sub-stencil crosses a jump. oxiflow uses the WENO-Z weights (Borges, Carmona, Costa and Don, 2008), normalised to sum to 1:

```math
\alpha_k = d_k \cdot \left(1 + \frac{\tau}{\varepsilon + \beta_k}\right), \qquad \tau = \lvert \beta_0 - \beta_1 \rvert, \qquad \varepsilon = 10^{-6}
```

Three windows, computed with these formulas, show the behaviour:

| Cells $a, b, c$ | Fixed third order | WENO-Z | Weight of $`q_0`$ |
|---|---|---|---|
| 1, 0, 0 (just past a front) | $-0.167$ (undershoot) | $\approx 0$ | $\approx 10^{-6}$ |
| 0.1, 0.2, 0.3 (linear) | 0.25 | 0.25 | 1/3 (ideal) |
| 0.9, 1.0, 0.9 (smooth maximum) | 0.983 | 0.983 | 1/3 (ideal) |

The sub-stencil that crosses the front gets almost no weight, so no undershoot appears; where the field is smooth the ideal weights come back, including at the maximum where a limiter would have clipped. WENO-Z was preferred over the original Jiang–Shu weights, $`\alpha_k = d_k / (\varepsilon + \beta_k)^2`$, because those lose accuracy at critical points, where a derivative vanishes: there the $`\beta_k`$ become small for a reason that has nothing to do with a jump. In WENO-Z all $`\beta_k`$ are then comparably small, $\tau$ is small, and the weights stay close to ideal.

WENO5 uses three candidates on five cells and is of order 5; measured on a periodic sine wave sampled as cell averages, its apparent order is 5.0. WENO3 reaches its third order only on fine grids. On the same wave, its mean (L2) error falls from $2.3 \cdot 10^{-1}$ at 21 cells to $3.9 \cdot 10^{-3}$ at 161, apparent orders between 1.5 and 2.8: on a coarse grid the weights are still far from their ideal values, and that deviation dominates the error. Between 161 and 1 281 cells the deviation vanishes faster than the third-order error, so the apparent order goes above 5, and on the finest grids it comes back towards 3 (3.2 between 1 281 and 2 561 cells). On a coarse grid, WENO3 is therefore less accurate than its order suggests.

### The Courant–Friedrichs–Lewy condition

An explicit step of a transport scheme can only be stable if information does not travel further in one step than the stencil can see. In one step a wave moves by $\lvert v \rvert \cdot \Delta t$; a stencil of radius one cell sees $\Delta x$. The Courant–Friedrichs–Lewy condition (1928) states that the numerical domain of dependence must contain the physical one, here

```math
\nu = \frac{\lvert v \rvert \cdot \Delta t}{\Delta x} \le 1
```

where $\nu$ is the Courant number. Diffusion has its own explicit limit, $`D \cdot \Delta t / \Delta x^2 \le 1/2`$ for the centred Laplacian with Forward Euler. Both are conditions on the time integrator paired with the scheme, not on the spatial scheme alone: an implicit integrator does not need them for stability ([Temporal integration](Temporal-integration#English)).

## How oxiflow organises it

oxiflow keeps the two families apart with two sibling traits (invariant INV-2), chosen by one criterion: does the scheme need the physical parameters of the flux, or only the field and the mesh?

| Trait | Computes | Needs | Reached through | Implementations |
|---|---|---|---|---|
| `DiscreteOperator` | one derivative ($\partial u / \partial x$, $\partial^2 u / \partial x^2$) | the field and the mesh | a context calculator (`FDGradientCalculator`, `FDLaplacianCalculator`) | `UpwindGradient`, `CenteredGradient`, `CenteredLaplacian` |
| `FluxDivergenceOperator` | the whole $\nabla \cdot F(u, \nabla u)$ | the physical parameters of $F$, and the context | `DiscretizedModel`, an ordinary `PhysicalModel` | `FVCenteredFlux`, `FVUpwindFlux`, `WENO3`, `WENO5`, `LimitedFlux`, `AdaptiveFlux` |

The finite-difference trait never sees the physics: a model declares the derivative it needs as a context variable and does not know which stencil produced it ([DA-012](https://github.com/biface/oxiflow/issues/12)). The flux trait carries the physics and returns exactly what `compute_physics` must return, so `DiscretizedModel` wraps it as a model; a source term is added beside it with `CompositeModel` ([DA-038](https://github.com/biface/oxiflow/issues/92), [DA-039](https://github.com/biface/oxiflow/issues/95)). Plugging a finite-difference operator into `DiscretizedModel` is a compile error.

```mermaid
flowchart TD
    M["Mesh\nUniformGrid1D"] --> FD["Finite-difference calculator\nFDGradientCalculator, FDLaplacianCalculator"]
    M --> DM
    FD --> CTX["ComputeContext\nderivative stored as a context variable"]
    CTX --> PM["Model written by the user\ncombines u and its derivatives"]
    OP["Flux scheme\nfinite volumes, WENO, limiter, adaptive"] --> FB["FluxBoundary\nclosure at the two ends"]
    FB --> DM["DiscretizedModel\nreturns −∇·F"]
    DM --> CM["CompositeModel\n−∇·F + S"]
    PM --> CM
    CM --> INT["Time integrator\nexplicit, implicit or composed"]
```

Both paths end in the same place: a `PhysicalModel` whose `compute_physics` returns $d\mathbf{u}/dt$, which any integrator can advance.

## How oxiflow solves it

### Finite-difference calculators

| Stencil | Type | Formula | Order |
|---|---|---|---|
| one-sided gradient | `UpwindGradient` (`Direction::Forward` or `Backward`), `FDScheme::Forward` or `Backward` in the calculator | $`(u_{i+1} - u_i)/\Delta x`$ or $`(u_i - u_{i-1})/\Delta x`$ | 1 |
| centred gradient | `CenteredGradient`, `FDScheme::Central` | $`(u_{i+1} - u_{i-1})/(2 \cdot \Delta x)`$ | 2 |
| Laplacian | `CenteredLaplacian` | $`(u_{i-1} - 2 \cdot u_i + u_{i+1})/\Delta x^2`$ | 2 |

The end nodes have a neighbour on one side only. Rather than inventing a value outside the domain, each stencil reuses a one-sided formula there: the one-sided gradients swap direction at the far end, the centred gradient uses a one-sided difference, and the Laplacian reuses the three-point formula of its nearest interior node. These end values are of order 1.

![Finite-difference stencils: upwind forward and backward, centred gradient](fd-stencils.svg)

**Uniform-mesh guard.** The stencils find neighbours by index and use a single step, so they are only correct on a 1D mesh whose nodes are equally spaced. A calculator checks this once, at construction: every gap between consecutive nodes must equal `characteristic_length()` within a relative tolerance of $10^{-6}$. On any other mesh, `compute()` returns `PreconditionFailed` with the reason instead of a silently wrong derivative ([#186](https://github.com/biface/oxiflow/issues/186)). The tolerance is far below the truncation error of the stencils, and far above the rounding of a uniform grid built as $`x_0 + i \cdot \Delta x`$. Generalising the stencils to nD structured grids is [DD-051](https://github.com/biface/oxiflow/issues/152), at v0.11.5 [J11].

**Vector fields.** A calculator built with a component index (`with_component` for the Laplacian, the `component` argument of the gradient) reads one component of a `VectorField`, so a multi-field model gets one derivative per species or per field.

```mermaid
flowchart TD
    A["FDGradientCalculator::new or FDLaplacianCalculator::new"] --> B{"1D mesh, at least 2 nodes,\nuniform spacing?"}
    B -->|yes| C["step Δx stored"]
    B -->|no| D["reason stored"]
    C --> E["compute(state, ctx)"]
    D --> F["compute returns PreconditionFailed"]
    E --> G{"n ≥ parallel_threshold?"}
    G -->|yes, parallel feature| H["stencil over the nodes in parallel"]
    G -->|no| I["stencil over the nodes in sequence"]
    H --> J["ScalarField stored in the context"]
    I --> J
```

### Flux schemes

All the flux schemes of the crate share one flux, linear advection with Fick's-law diffusion and constant coefficients:

```math
F(u, \nabla u) = v \cdot u - D \cdot \frac{\partial u}{\partial x}
```

Only the advective face value is reconstructed. The diffusive part is always the centred difference between the two cells adjacent to the face, since diffusion has no preferred direction. Because $v$ is constant, the upwind side is chosen once from its sign and applied at every face. The state value $i$ is the average over cell $i$ ([DD-040](https://github.com/biface/oxiflow/issues/96)); WENO uses the same convention ([DD-041](https://github.com/biface/oxiflow/issues/98)), because with point values the difference of two reconstructed face values carries a second-order error of its own whatever the reconstruction.

| Type | Face value | Order | `stencil_radius()` |
|---|---|---|---|
| `FVCenteredFlux` | $`(u_{left} + u_{right})/2`$ | 2, oscillates at fronts | 1 |
| `FVUpwindFlux` | upwind cell | 1, monotone | 1 |
| `WENO3` | two candidates, WENO-Z weights | 3, reached on fine grids | 2 |
| `WENO5` | three candidates, WENO-Z weights | 5 | 3 |
| `LimitedFlux` | MUSCL with `Limiter::MinMod`, `VanLeer` or `Superbee` | 2, 1 at extrema | 2 |
| `AdaptiveFlux` | blend of `WENO3` and `LimitedFlux` | between the two | 2 |

`stencil_radius()` is the number of cells a scheme reads on each side. It is also the half-bandwidth of the Jacobian of the model: cell $i$ depends on cells $i - r$ to $i + r$ only. A caller passes it to an implicit solver with `with_jacobian_bandwidth(scheme.stencil_radius())`, which lets the solver build and factor a banded matrix instead of a dense one ([DA-043](https://github.com/biface/oxiflow/issues/103)). It is read on the scheme, never on the model: the bandwidth is a property of the numerical method.

![Finite-volume cell averages and face flux](fv-cells.svg)

![WENO reconstruction from weighted candidates](weno-reconstruction.svg)

![An unlimited reconstruction overshoots at a front; a limited one falls back to upwind](limiter-reconstruction.svg)

**The limiter ratio.** When the downstream slope $c - b$ is zero, $r$ is undefined. `LimitedFlux` then takes $r = 0$, hence $\varphi = 0$ and the upwind value: on a constant field the result does not depend on $\varphi$, and at an extremum the upwind value is what every limiter would choose anyway.

### Closing the stencil at the edges

A flux scheme on $n$ cells needs neighbours beyond the first and last cells. `FluxBoundary`, a constructor argument of every flux scheme, makes that choice explicit:

| Variant | At the edges | Conservation | Minimum size |
|---|---|---|---|
| `Periodic` | the domain wraps around | exact, the face fluxes telescope | stencil width |
| `Truncation` | each edge cell takes the value computed for the nearest cell with a full stencil | lost at the two outer faces ([DD-042](https://github.com/biface/oxiflow/issues/100)) | 3 cells (finite volumes, WENO3, limiter), 5 (WENO5) |
| `GhostCell(left, right)` | the missing neighbours come from `ghost_value()` of the boundary conditions of the domain | depends on the condition | as `Truncation` |

`GhostCell` is the only variant tied to the physics of the boundary. A condition that does not provide `ghost_value()` makes `apply()` fail with `PreconditionFailed`; no generic substitute is computed. Among the conditions of the crate, `InjectionInlet` provides one today ([Boundary conditions](Boundary-conditions#the-two-ways-of-closing-a-boundary)).

```mermaid
flowchart LR
    A["state u, cell averages"] --> C["face fluxes\nreconstruction of the scheme"]
    C --> D{"FluxBoundary"}
    D -->|Periodic| E["wrapped neighbours"]
    D -->|Truncation| F["edge cells copy the nearest full stencil"]
    D -->|GhostCell| G["ghost_value of the boundary conditions"]
    E --> H["(F right − F left) / Δx per cell"]
    F --> H
    G --> H
    H --> I["DiscretizedModel returns −∇·F"]
```

### The adaptive blend

`AdaptiveFlux` uses `WENO3` where the field is smooth and a limiter where it is steep, through two gates:

1. **A global gate, the mesh Péclet number** $`\text{Pe} = \lvert v \rvert \cdot \Delta x / D`$, which compares transport with diffusion over one cell. If $`\text{Pe} \le`$ `peclet_threshold`, diffusion already damps what the limiter would correct, and every face uses `WENO3` alone. With $v$ = 1 mm/s, $\Delta x$ = 0.5 mm and $D = 10^{-6}$ m²/s, $\text{Pe} = 0.5$: below a threshold of 2, the limiter is never evaluated. With $D = 0$, $\text{Pe}$ is infinite and the gate is always open.
2. **A per-face gate**, the smoothness of the `WENO3` window, $`g = \lvert \beta_0 - \beta_1 \rvert / (\beta_0 + \beta_1 + \varepsilon)`$, between 0 on a smooth or linear window and nearly 1 next to a kink.

```math
F_{face} = (1 - g) \cdot F_{WENO3} + g \cdot F_{limited}
```

The blend is a convex combination of two face fluxes, with a weight that varies continuously with the data, so it introduces no switch of its own between the two schemes.

```mermaid
flowchart TD
    A["Pe = abs(v)·Δx / D"] --> B{"Pe ≤ peclet_threshold?"}
    B -->|yes| C["g = 0 at every face\nWENO3 alone"]
    B -->|no| D["g = smoothness of the WENO3 window"]
    C --> E["F = (1 − g)·F_WENO3 + g·F_limited"]
    D --> E
```

![Adaptive blend driven by smoothness, gated by the Péclet number](adaptive-blend.svg)

### Stability check

A flux scheme does not check the Courant–Friedrichs–Lewy condition. The limit belongs to the pair formed by a spatial scheme and a time integrator, and a scheme sees neither the integrator nor its step control, so the explicit integrators check it ([DA-073](https://github.com/biface/oxiflow/issues/229), [#228](https://github.com/biface/oxiflow/issues/228)). The scheme states what the check needs: `FluxDivergenceOperator::max_wave_speed`, a required method, returns the largest absolute wave speed of the scheme on a field. It takes the field and the context, so that a speed read from the state or from a context variable is possible; the schemes of the crate return $\lvert v \rvert$, the same on any field.

`PhysicalModel::max_wave_speed` relays the speed to the solver, which only sees a model. `DiscretizedModel` returns the speed of its scheme; `CompositeModel` returns the sum of the speeds its contributions declare, a bound for a sum of advective terms; `PrescribedInitialState` returns the speed of the model it wraps. A model without an advective term declares none, the default, and is not checked. A model that wraps another one must forward the method, or the model it wraps is not checked either. The lahar reference model implements it with the speed of its fastest cell, $`\lvert u \rvert + \sqrt{g \cdot h}`$, where $u$ is the flow velocity, $h$ the flow depth and $g$ the acceleration of gravity.

The explicit integrators evaluate that speed $`v_{max}`$ on the state at the start of each step and compare the step with $`\Delta x / v_{max}`$, $\Delta x$ being the characteristic length of the mesh. Forward Euler and RK4 refuse a larger step with `PreconditionFailed`; DoPri45 shortens its step to the limit ([Explicit solvers](Explicit-solvers#English)). The implicit integrators do not check: they run any flux scheme above a Courant number of 1. The diffusive limit is not checked.

### Building a scheme from configuration

`FluxSchemeSpec` describes a flux scheme as data, one variant per scheme with the arguments of its constructor (`FVCentered`, `FVUpwind`, `WENO3`, `WENO5`, `Limited`, `Adaptive`), and `FluxBoundarySpec` the closures that hold no data (`Periodic`, `Truncation`). A `ModelSpec::Discretized` wraps the scheme in a `DiscretizedModel`, as part of a `DomainSpec` ([DT-027](https://github.com/biface/oxiflow/issues/75), [#108](https://github.com/biface/oxiflow/issues/108)). With the `serde` feature, a scheme reads from a configuration file:

```yaml
scheme:
  Limited: { velocity: 1.0, diffusion: 1.0e-3, limiter: VanLeer, boundary: Truncation }
```

`GhostCell` has no spec: it holds the boundary conditions of the domain by position, a form that [DD-051](https://github.com/biface/oxiflow/issues/152) is to revisit.

### Cost and parallel dispatch

Every scheme is $O(n)$ per call, one pass over the nodes or the faces. The work per face grows with the scheme: one value for finite volumes, one ratio and one limiter evaluation for `LimitedFlux`, two or three candidates and their indicators for WENO, and both `WENO3` and the limiter for `AdaptiveFlux` once its Péclet gate is open.

With the `parallel` feature, the loops run in parallel above a node count, `parallel_threshold`. The finite-difference calculators default to 49 999 and can be set per calculator (`with_parallel_threshold`) or at run time (`set_parallel_threshold`); the flux schemes use the same default, with no per-scheme setting. The default is a starting point, not a measured crossover: a stencil loop is limited by memory bandwidth, and in the reference run of v0.10.0 the Laplacian was 1.7 times slower in parallel at 100 000 nodes and broke even around $10^7$ ([DA-048](https://github.com/biface/oxiflow/issues/140), [#214](https://github.com/biface/oxiflow/issues/214)). [Dispatch abaques](Dispatch-abaques#English) gives the charts for each site.

### Errors

| Situation | Error |
|---|---|
| fewer nodes than the stencil needs (2 for the gradients, 3 for the Laplacian) | `InvalidDomain` from the operator, reported as `PreconditionFailed` by the calculators |
| non-uniform or non-1D mesh under a calculator | `PreconditionFailed`, with the reason found at construction |
| too few cells for the chosen `FluxBoundary` | `InvalidDomain` or `PreconditionFailed` |
| Courant number above 1 under Forward Euler or RK4 | `PreconditionFailed` from the solver (contexts `ForwardEulerSolver::step`, `RK4Solver::step`); DoPri45 shortens its step instead |
| wave speed declared NaN, infinite or negative | `PreconditionFailed` from the explicit solver (context `PhysicalModel::max_wave_speed`) |
| boundary condition without `ghost_value()` under `GhostCell` | `PreconditionFailed` |

Numerical blow-up from a step that is too large for the integrator is not detected here; the solver's `check_finite` catches it after the step.

## Limits

- **1D uniform grids only.** Every scheme targets `UniformGrid1D`; nD structured grids come with [DD-051](https://github.com/biface/oxiflow/issues/152) (v0.11.5 [J11]), finite elements with the v0.11.0 and v0.12.0 milestones.
- **Linear flux with constant coefficients.** The flux schemes of the crate cover $v \cdot u - D \cdot \partial u / \partial x$ with constant $v$ and $D$ on a scalar field. A nonlinear flux or a system is written as its own `FluxDivergenceOperator`, as the lahar reference model does (Rusanov flux, MinMod-limited MUSCL on three fields), or with finite-difference derivatives inside the model, as the Burgers reference model does.
- **Courant–Friedrichs–Lewy check through the declared speed only.** A model that declares no wave speed (an advection written with finite-difference derivatives, for instance) is not checked; the check uses one speed and one length for the whole mesh, and per-axis speeds and lengths come with the nD structured grid ([DD-051](https://github.com/biface/oxiflow/issues/152)). See [Stability check](#stability-check).
- **`AdaptiveFlux` blends `WENO3` only**; no use has needed `WENO5` in the blend.

## Where to go next

- [Numerical integrators](Numerical-integrators#English) — the method of lines and how the three choices fit together
- [Temporal integration](Temporal-integration#English) — order, stability and the Courant–Friedrichs–Lewy condition on the time side
- [Implicit solvers](Implicit-solvers#English) and [Solving machinery](Solving-machinery#English) — how the bandwidth of a scheme is used
- [Boundary conditions](Boundary-conditions#English) — the conditions behind `FluxBoundary::GhostCell`
- [Architecture](Architecture#spatial-discretization-operators--inv-2) — the INV-2 invariant
- [Dispatch abaques](Dispatch-abaques#English) — when the parallel loops pay off

---

<a name="French"></a>
# Intégrateurs spatiaux

[🇬🇧 English](#English) | 🇫🇷 Français

Un intégrateur temporel fait avancer $d\mathbf{u}/dt = \mathbf{f}(\mathbf{u}, t)$ ; cette page explique comment on obtient $\mathbf{f}$, en remplaçant les dérivées spatiales de l'équation par des opérations sur un nombre fini de valeurs. Elle commence par la théorie (les familles de méthodes, pourquoi oxiflow utilise les différences finies et les volumes finis, ce que tout schéma de transport doit affronter), puis décrit comment oxiflow organise et exécute ses schémas.

- [Le sujet : discrétiser l'espace](#le-sujet--discrétiser-lespace)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : discrétiser l'espace

Dans la méthode des lignes décrite dans [Intégration et solveurs numériques](Numerical-integrators#French), l'espace est discrétisé en premier. Un **schéma spatial** prend les $N$ valeurs qui représentent le champ et renvoie, pour chacune, une approximation de la partie spatiale de l'équation, ici la divergence du flux $\nabla \cdot F$. Trois questions définissent un schéma :

1. **Ce que représentent les valeurs.** La valeur du champ en un point, sa moyenne sur un petit volume, ou les coefficients du champ écrit comme une somme de fonctions connues.
2. **Comment on en tire une dérivée.** En combinant des valeurs voisines (un *stencil*), ou en dérivant exactement les fonctions connues.
3. **Comment on ferme les bords.** Un stencil centré sur le dernier nœud déborde du domaine ; il faut remplacer les voisins manquants.

### Les familles de discrétisation spatiale

Chaque réponse à la première question donne une famille de méthodes :

| Famille | Les valeurs sont | Une dérivée vient de | Points forts | Dans oxiflow |
|---|---|---|---|---|
| Différences finies | les valeurs aux nœuds | un développement de Taylor entre nœuds voisins | la plus simple à écrire et à analyser | implémentée, grille uniforme 1D |
| Volumes finis | des moyennes sur des cellules | les flux à travers les faces des cellules | conserve exactement la grandeur transportée | implémentée, grille uniforme 1D |
| Éléments finis | les coefficients de polynômes par morceaux sur un maillage | la forme faible (intégrée) de l'équation | géométrie quelconque, maillages non structurés | maillages non structurés en v0.11.0 [J11] ([DD-050](https://github.com/biface/oxiflow/issues/151)), assemblage en v0.12.0 [J12] |
| Méthodes spectrales | les coefficients de fonctions globales (Fourier, Tchebychev) | la dérivation exacte de ces fonctions | précision très élevée sur les solutions régulières | v0.19.0 [J19] ([DA-024](https://github.com/biface/oxiflow/issues/63)) |

Une autre voie évite de discrétiser la dérivée : la **méthode des caractéristiques** suit les courbes le long desquelles une équation de transport porte l'information. Elle donne des solutions exactes pour des problèmes de transport simples et sert de référence, mais ne s'étend ni à la diffusion ni aux problèmes multidimensionnels généraux ; oxiflow ne l'implémente pas et aucun jalon ne la porte.

### Pourquoi les différences finies et les volumes finis d'abord

Le premier maillage d'oxiflow est une grille uniforme 1D (`UniformGrid1D`), et ses premiers problèmes (chromatographie, transfert thermique, réaction–diffusion, lahars) mêlent la diffusion à un transport qui forme des fronts raides. Trois raisons en découlent :

- **Elles correspondent au maillage.** Sur une grille uniforme, un stencil est une combinaison fixe de voisins aux poids connus. Les éléments finis demandent une étape d'assemblage (fonctions de base, quadrature, matrices globales) qui se justifie sur les maillages non structurés, prévus avec les jalons éléments finis ci-dessus.
- **Elles tiennent les fronts.** Une méthode spectrale représente la solution par des fonctions globales régulières ; à une discontinuité, ces fonctions oscillent sur tout le domaine (phénomène de Gibbs). Les volumes finis, associés aux schémas non linéaires décrits plus bas, gardent un front raide sans osciller.
- **Elles donnent des systèmes bande.** Chaque inconnue ne dépend que de quelques voisines, si bien que le jacobien dont a besoin un intégrateur implicite a une bande étroite autour de sa diagonale. Les solveurs implicites exploitent directement cette bande ([Machinerie de résolution](Solving-machinery#French)).

Les deux familles servent à des usages différents. Une dérivée par différences finies est une brique qu'un modèle combine comme il l'entend, par exemple $u \cdot \partial u / \partial x$ dans l'équation de Burgers. Un schéma de volumes finis calcule la divergence du flux entière et garantit la conservation, ce que la section suivante explique.

## Formulation mathématique

### Lois de conservation

La forme canonique d'oxiflow est une **loi de conservation** :

```math
\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)
```

$u$ est la densité d'une grandeur (masse, chaleur, quantité de mouvement), $F$ son flux (ce qui traverse une surface unité par unité de temps) et $S$ une source. Intégrée sur un segment $`C_i = (x_{i-1/2}, x_{i+1/2})`$ de longueur $\Delta x$, la divergence devient la différence des flux aux deux extrémités :

```math
\frac{d}{dt} \int_{C_i} u \, dx = F(x_{i-1/2}) - F(x_{i+1/2}) + \int_{C_i} S \, dx
```

Cette **forme intégrale** dit ce que l'équation signifie physiquement : la quantité contenue dans un segment ne change que par ce qui entre ou sort par ses extrémités, plus ce que crée la source. Elle reste valable là où $u$ saute, à un choc ou à un front de concentration, là où les dérivées de la forme locale n'existent pas. Le théorème de Lax–Wendroff (1960) en fait une règle pratique : un schéma écrit sous forme conservative qui converge converge vers une solution de la forme intégrale, avec la bonne vitesse pour ses fronts ; un schéma non conservatif peut converger vers un front qui se déplace à la mauvaise vitesse.

### Différences finies : consistance et ordre

Un schéma de différences finies travaille sur les valeurs ponctuelles $`u_i = u(x_i)`$ de nœuds espacés de $\Delta x$. La formule de Taylor relie un voisin au nœud :

```math
u_{i+1} = u_i + \Delta x \cdot u'_i + \frac{\Delta x^2}{2} \cdot u''_i + \frac{\Delta x^3}{6} \cdot u'''_i + \dots
```

En réarrangeant, on obtient les trois stencils qu'utilise oxiflow, avec le terme principal de leur erreur :

```math
\frac{u_{i+1} - u_i}{\Delta x} = u'_i + \frac{\Delta x}{2} \cdot u''_i + \dots \qquad \frac{u_{i+1} - u_{i-1}}{2 \cdot \Delta x} = u'_i + \frac{\Delta x^2}{6} \cdot u'''_i + \dots
```

```math
\frac{u_{i-1} - 2 \cdot u_i + u_{i+1}}{\Delta x^2} = u''_i + \frac{\Delta x^2}{12} \cdot u''''_i + \dots
```

L'écart entre un stencil et la dérivée exacte est son **erreur de troncature**. Un schéma est **consistant** si cette erreur tend vers zéro avec $\Delta x$, et d'**ordre** $p$ si elle se comporte comme $\Delta x^p$ : diviser $\Delta x$ par deux divise l'erreur par $2^p$. La différence décentrée est d'ordre 1, le gradient centré et le laplacien d'ordre 2. Vérification sur $u = \sin x$ en $x = 1$ :

| $\Delta x$ | erreur du gradient décentré | erreur du gradient centré | erreur du laplacien |
|---|---|---|---|
| 0,1 | $-4{,}29 \cdot 10^{-2}$ | $-9{,}00 \cdot 10^{-4}$ | $7{,}01 \cdot 10^{-4}$ |
| 0,05 | $-2{,}13 \cdot 10^{-2}$ | $-2{,}25 \cdot 10^{-4}$ | $1{,}75 \cdot 10^{-4}$ |
| rapport | 2,0 (ordre 1) | 4,0 (ordre 2) | 4,0 (ordre 2) |

La première ligne correspond aussi aux termes principaux ci-dessus : $`-\frac{0{,}1}{2} \cdot \sin 1 = -4{,}21 \cdot 10^{-2}`$ et $`-\frac{0{,}01}{6} \cdot \cos 1 = -9{,}01 \cdot 10^{-4}`$.

### Volumes finis : moyennes de cellule et flux aux faces

Un schéma de volumes finis travaille sur les moyennes $`\bar{u}_i`$ de $u$ sur les cellules $`C_i`$. En divisant la forme intégrale par $\Delta x$, on obtient, sans aucune approximation,

```math
\frac{d\bar{u}_i}{dt} = -\frac{F_{i+1/2} - F_{i-1/2}}{\Delta x} + \bar{S}_i
```

où $`F_{i+1/2}`$ est le flux à travers la face entre les cellules $i$ et $i+1$. La seule approximation porte sur le **flux à la face** : le flux exact demande la valeur de $u$ sur la face, qu'il faut *reconstruire* à partir des moyennes voisines. L'ordre d'un schéma de volumes finis est l'ordre de cette reconstruction.

**Conservation discrète.** Chaque flux de face apparaît deux fois, avec un signe plus pour une cellule et un signe moins pour l'autre, si bien que la somme sur toutes les cellules annule toutes les faces intérieures. Avec trois cellules, $\Delta x = 1$ et des flux de faces 2, 5, 3 et 1 (de gauche à droite), les cellules varient aux taux $-(5 - 2) = -3$, $-(3 - 5) = 2$ et $-(1 - 3) = 2$ ; leur somme, 1, est exactement ce qui entre à gauche moins ce qui sort à droite, $2 - 1$. Sur un domaine périodique, les deux extrémités sont la même face et le total reste constant. Cela vaut quelle que soit la reconstruction, et c'est pourquoi les volumes finis sont le choix naturel pour les lois de conservation.

### Monotonie et théorème de Godunov

C'est pour le transport que le choix du stencil compte le plus. Prenons l'advection pure vers la droite, $`\partial u / \partial t + v \cdot \partial u / \partial x = 0`$ avec $v \gt 0$, et un front échantillonné 1, 1, 0, 0 sur quatre nœuds consécutifs. Regardons le deuxième nœud, qui porte le maximum, 1 :

- Avec le gradient **centré**, $`du_2/dt = -v \cdot (u_3 - u_1)/(2 \cdot \Delta x) = v / (2 \cdot \Delta x)`$, qui est positif : le maximum croît, et la solution dépasse une valeur qu'elle n'a jamais eue. Le même stencil pousse un peu plus tard le troisième nœud sous ses voisins, et le front finit suivi d'oscillations.
- Avec la différence **amont**, qui ne regarde que le côté d'où vient l'écoulement, $`du_2/dt = -v \cdot (u_2 - u_1)/\Delta x = 0`$ : le maximum reste en place.

Un schéma est **monotone** si chaque nouvelle valeur est une combinaison des anciennes à coefficients positifs ou nuls ; un tel schéma ne crée jamais de nouveau maximum ni de nouveau minimum. La différence amont est monotone, mais elle n'est que d'ordre 1, et son erreur agit comme une diffusion supplémentaire : au second ordre près, elle résout $`\partial u / \partial t + v \cdot \partial u / \partial x = (v \cdot \Delta x / 2) \cdot \partial^2 u / \partial x^2`$. Avec $v$ = 1 mm/s et $\Delta x$ = 1 mm, cette diffusion numérique vaut $5 \cdot 10^{-7}$ m²/s, cinq cents fois la diffusion moléculaire d'un petit soluté dans l'eau (environ $10^{-9}$ m²/s) : le front est étalé par le schéma, pas par la physique.

**Le théorème de Godunov (1959)** dit qu'on ne peut pas échapper à ce compromis avec un schéma linéaire, dont les coefficients ne dépendent pas de la solution : un schéma linéaire monotone est au plus d'ordre 1. Obtenir à la fois la précision et l'absence d'oscillations demande donc un schéma **non linéaire**, dont le stencil s'adapte à la solution : d'ordre élevé là où le champ est régulier, proche de l'amont à un front. Les limiteurs et WENO décrits plus bas en sont deux façons. D'autres existent et ne sont pas dans oxiflow : ajouter une viscosité artificielle explicite à un schéma d'ordre élevé, le transport à flux corrigé (Boris et Book), ou les schémas essentiellement non oscillants (ENO) qui ont précédé WENO.

Le flux amont admet une seconde lecture. La méthode de Godunov résout, à chaque face, le problème exact de deux états constants qui se rencontrent (un *problème de Riemann*) et en prend le flux ; pour l'advection linéaire, ce flux exact est le flux amont. Pour les systèmes non linéaires, un solveur de Riemann exact coûte cher et on utilise des solveurs approchés ; le modèle de référence lahar, hors du crate, en utilise un (le flux de Rusanov) dans son propre opérateur de flux.

### Variation totale et limiteurs

La **variation totale** d'un champ discret, $`TV(u) = \sum_i \lvert u_{i+1} - u_i \rvert`$, mesure à quel point il monte et descend. Un schéma est **à variation totale décroissante** (TVD, *total variation diminishing*, Harten 1983) si cette quantité ne croît jamais ; il ne peut alors pas créer d'oscillations.

Une reconstruction **MUSCL** (*monotone upstream-centred scheme for conservation laws*, van Leer 1979) construit la valeur à la face à partir de trois cellules $a$, $b$, $c$ dans le sens de l'écoulement, en partant de la valeur amont $b$ et en ajoutant une fraction de la pente aval :

```math
u_{face} = b + \frac{1}{2} \cdot \varphi(r) \cdot (c - b), \qquad r = \frac{b - a}{c - b}
```

$r$ compare la pente amont à la pente aval. Sur un champ régulier, presque linéaire, les deux pentes concordent, $r \approx 1$, et $\varphi(1) = 1$ donne $(b + c)/2$, une reconstruction d'ordre 2. Au front 1, 1, 0, $r = 0 / (-1) = 0$, et $\varphi(0) = 0$ donne $b$ : la valeur amont, qui ne peut pas dépasser. Le **limiteur** $\varphi$ passe continûment de l'une à l'autre. Sweby (1984) a montré que le schéma est TVD pour un pas explicite sous la condition de Courant–Friedrichs–Lewy lorsque $`0 \le \varphi(r) \le \min(2 \cdot r, 2)`$, et d'ordre 2 là où la solution est régulière lorsque $\varphi$ se trouve aussi entre les limiteurs MinMod et Superbee. oxiflow implémente ces deux bornes et, entre elles, le limiteur régulier de van Leer :

| Limiteur | $\varphi(r)$ | Comportement |
|---|---|---|
| `MinMod` | $\max(0, \min(1, r))$ | borne inférieure de la région d'ordre 2, le plus diffusif |
| `VanLeer` | $`\frac{r + \lvert r \rvert}{1 + \lvert r \rvert}`$ | régulier, entre les deux |
| `Superbee` | $\max(0, \min(2 \cdot r, 1), \min(r, 2))$ | borne supérieure, le plus compressif |

TVD a un prix. À un maximum régulier, par exemple 0,9, 1,0, 0,9, les deux pentes sont de signes opposés, $r = -1$, et tous les limiteurs renvoient $\varphi = 0$ : le schéma retombe à l'ordre 1 exactement aux sommets d'une solution régulière, et les écrête un peu à chaque pas. Mesurés sur une sinusoïde périodique, `MinMod` et `VanLeer` convergent à l'ordre 1,5 en moyenne (L2) et seulement 1 en maximum (L∞), l'erreur aux deux sommets dominant.

### WENO : pondérer des reconstructions candidates

Les schémas essentiellement non oscillants pondérés (WENO ; Liu, Osher et Chan 1994, Jiang et Shu 1996) suivent une autre voie. Ils calculent plusieurs reconstructions d'ordre faible sur des sous-stencils décalés et les combinent avec des poids qui dépendent de la régularité de chaque sous-stencil. Avec les cellules $a$, $b$, $c$, le schéma d'ordre 3 WENO3 utilise deux candidats et leurs **poids idéaux** :

```math
q_0 = \frac{-a + 3 \cdot b}{2}, \quad q_1 = \frac{b + c}{2}, \qquad d_0 = \frac{1}{3}, \quad d_1 = \frac{2}{3}
```

Avec les poids idéaux, la combinaison vaut $(-a + 5 \cdot b + 2 \cdot c)/6$, une reconstruction fixe d'ordre 3. Chaque candidat reçoit aussi un **indicateur de régularité**, $`\beta_0 = (b - a)^2`$ et $`\beta_1 = (c - b)^2`$, grand quand son sous-stencil traverse un saut. oxiflow utilise les poids WENO-Z (Borges, Carmona, Costa et Don, 2008), normalisés pour que leur somme vaille 1 :

```math
\alpha_k = d_k \cdot \left(1 + \frac{\tau}{\varepsilon + \beta_k}\right), \qquad \tau = \lvert \beta_0 - \beta_1 \rvert, \qquad \varepsilon = 10^{-6}
```

Trois fenêtres, calculées avec ces formules, montrent le comportement :

| Cellules $a, b, c$ | Ordre 3 fixe | WENO-Z | Poids de $`q_0`$ |
|---|---|---|---|
| 1, 0, 0 (juste après un front) | $-0{,}167$ (sous la valeur basse) | $\approx 0$ | $\approx 10^{-6}$ |
| 0,1, 0,2, 0,3 (linéaire) | 0,25 | 0,25 | 1/3 (idéal) |
| 0,9, 1,0, 0,9 (maximum régulier) | 0,983 | 0,983 | 1/3 (idéal) |

Le sous-stencil qui traverse le front ne reçoit presque aucun poids, et aucun dépassement n'apparaît ; là où le champ est régulier, les poids idéaux reviennent, y compris au maximum qu'un limiteur aurait écrêté. WENO-Z a été préféré aux poids d'origine de Jiang et Shu, $`\alpha_k = d_k / (\varepsilon + \beta_k)^2`$, parce que ceux-ci perdent en précision aux points critiques, où une dérivée s'annule : les $`\beta_k`$ y deviennent petits pour une raison sans rapport avec un saut. Avec WENO-Z, tous les $`\beta_k`$ sont alors petits du même ordre, $\tau$ est petit, et les poids restent proches de l'idéal.

WENO5 utilise trois candidats sur cinq cellules et est d'ordre 5 ; mesuré sur une sinusoïde périodique échantillonnée en moyennes de cellule, son ordre apparent vaut 5,0. WENO3 n'atteint son ordre 3 que sur des grilles fines. Sur la même onde, son erreur moyenne (L2) passe de $2{,}3 \cdot 10^{-1}$ à 21 cellules à $3{,}9 \cdot 10^{-3}$ à 161, avec des ordres apparents entre 1,5 et 2,8 : sur une grille grossière, les poids sont encore loin de leurs valeurs idéales, et cet écart domine l'erreur. Entre 161 et 1 281 cellules, l'écart s'éteint plus vite que l'erreur d'ordre 3, si bien que l'ordre apparent dépasse 5, puis il revient vers 3 sur les grilles les plus fines (3,2 entre 1 281 et 2 561 cellules). Sur une grille grossière, WENO3 est donc moins précis que son ordre ne le laisse penser.

### La condition de Courant–Friedrichs–Lewy

Un pas explicite d'un schéma de transport ne peut être stable que si l'information ne parcourt pas, en un pas, plus de chemin que le stencil n'en voit. En un pas, une onde se déplace de $\lvert v \rvert \cdot \Delta t$ ; un stencil de rayon une cellule voit $\Delta x$. La condition de Courant–Friedrichs–Lewy (1928) exige que le domaine de dépendance numérique contienne le domaine physique, ici

```math
\nu = \frac{\lvert v \rvert \cdot \Delta t}{\Delta x} \le 1
```

où $\nu$ est le nombre de Courant. La diffusion a sa propre limite explicite, $`D \cdot \Delta t / \Delta x^2 \le 1/2`$ pour le laplacien centré avec Euler explicite. Ce sont deux conditions sur l'intégrateur temporel associé au schéma, pas sur le schéma spatial seul : un intégrateur implicite n'en a pas besoin pour être stable ([Intégration temporelle](Temporal-integration#French)).

## Comment oxiflow l'organise

oxiflow sépare les deux familles par deux traits frères (invariant INV-2), choisis selon un seul critère : le schéma a-t-il besoin des paramètres physiques du flux, ou seulement du champ et du maillage ?

| Trait | Calcule | A besoin de | Atteint par | Implémentations |
|---|---|---|---|---|
| `DiscreteOperator` | une dérivée ($\partial u / \partial x$, $\partial^2 u / \partial x^2$) | le champ et le maillage | un calculateur de contexte (`FDGradientCalculator`, `FDLaplacianCalculator`) | `UpwindGradient`, `CenteredGradient`, `CenteredLaplacian` |
| `FluxDivergenceOperator` | la divergence entière $\nabla \cdot F(u, \nabla u)$ | les paramètres physiques de $F$, et le contexte | `DiscretizedModel`, un `PhysicalModel` ordinaire | `FVCenteredFlux`, `FVUpwindFlux`, `WENO3`, `WENO5`, `LimitedFlux`, `AdaptiveFlux` |

Le trait des différences finies ne voit jamais la physique : un modèle déclare la dérivée dont il a besoin comme variable de contexte et ignore quel stencil l'a produite ([DA-012](https://github.com/biface/oxiflow/issues/12)). Le trait des flux porte la physique et renvoie exactement ce que `compute_physics` doit renvoyer ; `DiscretizedModel` l'enveloppe donc en modèle, et un terme source s'y ajoute avec `CompositeModel` ([DA-038](https://github.com/biface/oxiflow/issues/92), [DA-039](https://github.com/biface/oxiflow/issues/95)). Brancher un opérateur de différences finies dans `DiscretizedModel` est une erreur de compilation.

```mermaid
flowchart TD
    M["Maillage\nUniformGrid1D"] --> FD["Calculateur de différences finies\nFDGradientCalculator, FDLaplacianCalculator"]
    M --> DM
    FD --> CTX["ComputeContext\ndérivée rangée comme variable de contexte"]
    CTX --> PM["Modèle écrit par l'utilisateur\ncombine u et ses dérivées"]
    OP["Schéma de flux\nvolumes finis, WENO, limiteur, adaptatif"] --> FB["FluxBoundary\nfermeture aux deux extrémités"]
    FB --> DM["DiscretizedModel\nrenvoie −∇·F"]
    DM --> CM["CompositeModel\n−∇·F + S"]
    PM --> CM
    CM --> INT["Intégrateur temporel\nexplicite, implicite ou composé"]
```

Les deux chemins aboutissent au même endroit : un `PhysicalModel` dont `compute_physics` renvoie $d\mathbf{u}/dt$, que n'importe quel intégrateur peut faire avancer.

## Comment oxiflow le résout

### Calculateurs de différences finies

| Stencil | Type | Formule | Ordre |
|---|---|---|---|
| gradient décentré | `UpwindGradient` (`Direction::Forward` ou `Backward`), `FDScheme::Forward` ou `Backward` dans le calculateur | $`(u_{i+1} - u_i)/\Delta x`$ ou $`(u_i - u_{i-1})/\Delta x`$ | 1 |
| gradient centré | `CenteredGradient`, `FDScheme::Central` | $`(u_{i+1} - u_{i-1})/(2 \cdot \Delta x)`$ | 2 |
| laplacien | `CenteredLaplacian` | $`(u_{i-1} - 2 \cdot u_i + u_{i+1})/\Delta x^2`$ | 2 |

Les nœuds d'extrémité n'ont de voisin que d'un côté. Plutôt que d'inventer une valeur hors du domaine, chaque stencil y réutilise une formule décentrée : les gradients décentrés changent de sens à l'extrémité opposée, le gradient centré prend une différence décentrée, et le laplacien reprend la formule à trois points de son nœud intérieur le plus proche. Ces valeurs d'extrémité sont d'ordre 1.

![Stencils de différences finies : décentrés avant et arrière, gradient centré](fd-stencils.svg)

**Garde du maillage uniforme.** Les stencils trouvent les voisins par leur indice et utilisent un pas unique ; ils ne sont donc justes que sur un maillage 1D à nœuds équidistants. Un calculateur le vérifie une fois, à la construction : chaque écart entre nœuds consécutifs doit valoir `characteristic_length()` à une tolérance relative de $10^{-6}$ près. Sur tout autre maillage, `compute()` renvoie `PreconditionFailed` avec la raison, au lieu d'une dérivée fausse en silence ([#186](https://github.com/biface/oxiflow/issues/186)). La tolérance est très inférieure à l'erreur de troncature des stencils, et très supérieure aux arrondis d'une grille uniforme construite comme $`x_0 + i \cdot \Delta x`$. La généralisation des stencils aux grilles structurées nD relève de [DD-051](https://github.com/biface/oxiflow/issues/152), en v0.11.5 [J11].

**Champs vectoriels.** Un calculateur construit avec un indice de composante (`with_component` pour le laplacien, l'argument `component` du gradient) lit une composante d'un `VectorField` ; un modèle multi-champs obtient ainsi une dérivée par espèce ou par champ.

```mermaid
flowchart TD
    A["FDGradientCalculator::new ou FDLaplacianCalculator::new"] --> B{"Maillage 1D, au moins 2 nœuds,\npas uniforme ?"}
    B -->|oui| C["pas Δx conservé"]
    B -->|non| D["raison conservée"]
    C --> E["compute(state, ctx)"]
    D --> F["compute renvoie PreconditionFailed"]
    E --> G{"n ≥ parallel_threshold ?"}
    G -->|oui, feature parallel| H["stencil sur les nœuds en parallèle"]
    G -->|non| I["stencil sur les nœuds en séquence"]
    H --> J["ScalarField rangé dans le contexte"]
    I --> J
```

### Schémas de flux

Tous les schémas de flux du crate partagent un même flux, l'advection linéaire avec diffusion de Fick, à coefficients constants :

```math
F(u, \nabla u) = v \cdot u - D \cdot \frac{\partial u}{\partial x}
```

Seule la valeur advective à la face est reconstruite. La partie diffusive est toujours la différence centrée entre les deux cellules adjacentes à la face, puisque la diffusion n'a pas de direction privilégiée. Comme $v$ est constante, le côté amont est choisi une fois d'après son signe et appliqué à toutes les faces. La valeur d'état $i$ est la moyenne sur la cellule $i$ ([DD-040](https://github.com/biface/oxiflow/issues/96)) ; WENO suit la même convention ([DD-041](https://github.com/biface/oxiflow/issues/98)), parce qu'avec des valeurs ponctuelles la différence de deux valeurs de face reconstruites porte sa propre erreur d'ordre 2, quelle que soit la reconstruction.

| Type | Valeur à la face | Ordre | `stencil_radius()` |
|---|---|---|---|
| `FVCenteredFlux` | $`(u_{gauche} + u_{droite})/2`$ | 2, oscille aux fronts | 1 |
| `FVUpwindFlux` | cellule amont | 1, monotone | 1 |
| `WENO3` | deux candidats, poids WENO-Z | 3, atteint sur grille fine | 2 |
| `WENO5` | trois candidats, poids WENO-Z | 5 | 3 |
| `LimitedFlux` | MUSCL avec `Limiter::MinMod`, `VanLeer` ou `Superbee` | 2, 1 aux extremums | 2 |
| `AdaptiveFlux` | mélange de `WENO3` et `LimitedFlux` | entre les deux | 2 |

`stencil_radius()` est le nombre de cellules qu'un schéma lit de chaque côté. C'est aussi la demi-largeur de bande du jacobien du modèle : la cellule $i$ ne dépend que des cellules $i - r$ à $i + r$. L'appelant la transmet à un solveur implicite par `with_jacobian_bandwidth(scheme.stencil_radius())`, ce qui permet au solveur de construire et factoriser une matrice bande plutôt qu'une matrice dense ([DA-043](https://github.com/biface/oxiflow/issues/103)). Elle se lit sur le schéma, jamais sur le modèle : la largeur de bande est une propriété de la méthode numérique.

![Moyennes de cellule et flux à la face en volumes finis](fv-cells.svg)

![Reconstruction WENO à partir de candidats pondérés](weno-reconstruction.svg)

![Une reconstruction non limitée dépasse au front ; une reconstruction limitée revient à l'amont](limiter-reconstruction.svg)

**Le rapport du limiteur.** Quand la pente aval $c - b$ est nulle, $r$ n'est pas défini. `LimitedFlux` prend alors $r = 0$, donc $\varphi = 0$ et la valeur amont : sur un champ constant, le résultat ne dépend pas de $\varphi$, et à un extremum la valeur amont est de toute façon le choix de tous les limiteurs.

### Fermer le stencil aux bords

Un schéma de flux sur $n$ cellules a besoin de voisins au-delà de la première et de la dernière cellule. `FluxBoundary`, argument du constructeur de chaque schéma de flux, rend ce choix explicite :

| Variante | Aux extrémités | Conservation | Taille minimale |
|---|---|---|---|
| `Periodic` | le domaine se referme sur lui-même | exacte, les flux de faces se télescopent | largeur du stencil |
| `Truncation` | chaque cellule d'extrémité prend la valeur calculée pour la cellule la plus proche dotée d'un stencil complet | perdue aux deux faces extérieures ([DD-042](https://github.com/biface/oxiflow/issues/100)) | 3 cellules (volumes finis, WENO3, limiteur), 5 (WENO5) |
| `GhostCell(left, right)` | les voisins manquants viennent de `ghost_value()` des conditions aux limites du domaine | dépend de la condition | comme `Truncation` |

`GhostCell` est la seule variante liée à la physique du bord. Une condition qui ne fournit pas `ghost_value()` fait échouer `apply()` avec `PreconditionFailed` ; aucun substitut générique n'est calculé. Parmi les conditions du crate, `InjectionInlet` en fournit une aujourd'hui ([Conditions aux limites](Boundary-conditions#les-deux-façons-de-fermer-un-bord)).

```mermaid
flowchart LR
    A["état u, moyennes de cellule"] --> C["flux aux faces\nreconstruction du schéma"]
    C --> D{"FluxBoundary"}
    D -->|Periodic| E["voisins repliés"]
    D -->|Truncation| F["les cellules d'extrémité copient le stencil complet le plus proche"]
    D -->|GhostCell| G["ghost_value des conditions aux limites"]
    E --> H["(F droite − F gauche) / Δx par cellule"]
    F --> H
    G --> H
    H --> I["DiscretizedModel renvoie −∇·F"]
```

### Le mélange adaptatif

`AdaptiveFlux` utilise `WENO3` là où le champ est régulier et un limiteur là où il est raide, par deux portes :

1. **Une porte globale, le nombre de Péclet de maille** $`\text{Pe} = \lvert v \rvert \cdot \Delta x / D`$, qui compare le transport à la diffusion sur une cellule. Si $`\text{Pe} \le`$ `peclet_threshold`, la diffusion amortit déjà ce que le limiteur corrigerait, et toutes les faces utilisent `WENO3` seul. Avec $v$ = 1 mm/s, $\Delta x$ = 0,5 mm et $D = 10^{-6}$ m²/s, $\text{Pe} = 0{,}5$ : sous un seuil de 2, le limiteur n'est jamais évalué. Avec $D = 0$, $\text{Pe}$ est infini et la porte est toujours ouverte.
2. **Une porte par face**, la régularité de la fenêtre de `WENO3`, $`g = \lvert \beta_0 - \beta_1 \rvert / (\beta_0 + \beta_1 + \varepsilon)`$, comprise entre 0 sur une fenêtre régulière ou linéaire et presque 1 près d'une cassure.

```math
F_{face} = (1 - g) \cdot F_{WENO3} + g \cdot F_{limited}
```

Le mélange est une combinaison convexe de deux flux de face, avec un poids qui varie continûment avec les données ; il n'introduit donc aucune bascule propre entre les deux schémas.

```mermaid
flowchart TD
    A["Pe = abs(v)·Δx / D"] --> B{"Pe ≤ peclet_threshold ?"}
    B -->|oui| C["g = 0 à toutes les faces\nWENO3 seul"]
    B -->|non| D["g = régularité de la fenêtre WENO3"]
    C --> E["F = (1 − g)·F_WENO3 + g·F_limited"]
    D --> E
```

![Mélange adaptatif piloté par la régularité, filtré par le nombre de Péclet](adaptive-blend.svg)

### Contrôle de stabilité

Un schéma de flux ne vérifie pas la condition de Courant–Friedrichs–Lewy. La limite appartient au couple formé par un schéma spatial et un intégrateur temporel, et un schéma ne voit ni l'intégrateur ni son contrôle du pas ; ce sont donc les intégrateurs explicites qui la vérifient ([DA-073](https://github.com/biface/oxiflow/issues/229), [#228](https://github.com/biface/oxiflow/issues/228)). Le schéma fournit ce dont le contrôle a besoin : `FluxDivergenceOperator::max_wave_speed`, une méthode requise, renvoie la plus grande vitesse d'onde absolue du schéma sur un champ. Elle reçoit le champ et le contexte, pour qu'une vitesse lue dans l'état ou dans une variable de contexte soit possible ; les schémas du crate renvoient $\lvert v \rvert$, la même sur tout champ.

`PhysicalModel::max_wave_speed` transmet la vitesse au solveur, qui ne voit qu'un modèle. `DiscretizedModel` renvoie la vitesse de son schéma ; `CompositeModel` renvoie la somme des vitesses que déclarent ses contributions, une borne pour une somme de termes advectifs ; `PrescribedInitialState` renvoie la vitesse du modèle qu'il enveloppe. Un modèle sans terme advectif n'en déclare aucune, le défaut, et n'est pas contrôlé. Un modèle qui en enveloppe un autre doit transmettre la méthode, faute de quoi le modèle enveloppé n'est pas contrôlé non plus. Le modèle de référence lahar l'implémente avec la vitesse de sa cellule la plus rapide, $`\lvert u \rvert + \sqrt{g \cdot h}`$, où $u$ est la vitesse de l'écoulement, $h$ sa hauteur et $g$ l'accélération de la pesanteur.

Les intégrateurs explicites évaluent cette vitesse $`v_{max}`$ sur l'état au début de chaque pas et comparent le pas à $`\Delta x / v_{max}`$, $\Delta x$ étant la longueur caractéristique du maillage. Euler explicite et RK4 refusent un pas plus grand avec `PreconditionFailed` ; DoPri45 raccourcit son pas à la limite ([Solveurs explicites](Explicit-solvers#French)). Les intégrateurs implicites ne contrôlent pas : ils exécutent tout schéma de flux au-delà d'un nombre de Courant de 1. La limite diffusive n'est pas vérifiée.

### Construire un schéma par configuration

`FluxSchemeSpec` décrit un schéma de flux comme une donnée, une variante par schéma avec les arguments de son constructeur (`FVCentered`, `FVUpwind`, `WENO3`, `WENO5`, `Limited`, `Adaptive`), et `FluxBoundarySpec` les fermetures qui ne portent pas de données (`Periodic`, `Truncation`). Un `ModelSpec::Discretized` enveloppe le schéma dans un `DiscretizedModel`, au sein d'un `DomainSpec` ([DT-027](https://github.com/biface/oxiflow/issues/75), [#108](https://github.com/biface/oxiflow/issues/108)). Avec la feature `serde`, un schéma se lit dans un fichier de configuration :

```yaml
scheme:
  Limited: { velocity: 1.0, diffusion: 1.0e-3, limiter: VanLeer, boundary: Truncation }
```

`GhostCell` n'a pas de spec : elle porte les conditions aux limites du domaine par position, une forme que [DD-051](https://github.com/biface/oxiflow/issues/152) doit revoir.

### Coût et dispatch parallèle

Chaque schéma coûte $O(n)$ par appel, une passe sur les nœuds ou les faces. Le travail par face croît avec le schéma : une valeur pour les volumes finis, un rapport et une évaluation de limiteur pour `LimitedFlux`, deux ou trois candidats et leurs indicateurs pour WENO, et à la fois `WENO3` et le limiteur pour `AdaptiveFlux` une fois sa porte de Péclet ouverte.

Avec la feature `parallel`, les boucles passent en parallèle au-delà d'un nombre de nœuds, `parallel_threshold`. Les calculateurs de différences finies ont pour défaut 49 999, réglable par calculateur (`with_parallel_threshold`) ou à l'exécution (`set_parallel_threshold`) ; les schémas de flux utilisent le même défaut, sans réglage par schéma. Ce défaut est un point de départ, pas un croisement mesuré : une boucle de stencil est limitée par la bande passante mémoire, et dans le run de référence de v0.10.0, le laplacien était 1,7 fois plus lent en parallèle à 100 000 nœuds et à l'équilibre vers $10^7$ ([DA-048](https://github.com/biface/oxiflow/issues/140), [#214](https://github.com/biface/oxiflow/issues/214)). [Abaques de dispatch](Dispatch-abaques#French) donne les courbes de chaque site.

### Erreurs

| Situation | Erreur |
|---|---|
| moins de nœuds que le stencil n'en demande (2 pour les gradients, 3 pour le laplacien) | `InvalidDomain` de l'opérateur, rapportée en `PreconditionFailed` par les calculateurs |
| maillage non uniforme ou non 1D sous un calculateur | `PreconditionFailed`, avec la raison trouvée à la construction |
| trop peu de cellules pour la `FluxBoundary` choisie | `InvalidDomain` ou `PreconditionFailed` |
| nombre de Courant supérieur à 1 sous Euler explicite ou RK4 | `PreconditionFailed` du solveur (contextes `ForwardEulerSolver::step`, `RK4Solver::step`) ; DoPri45 raccourcit plutôt son pas |
| vitesse d'onde déclarée NaN, infinie ou négative | `PreconditionFailed` du solveur explicite (contexte `PhysicalModel::max_wave_speed`) |
| condition aux limites sans `ghost_value()` sous `GhostCell` | `PreconditionFailed` |

Une explosion numérique due à un pas trop grand pour l'intégrateur n'est pas détectée ici ; le `check_finite` du solveur l'intercepte après le pas.

## Limites

- **Grilles uniformes 1D seulement.** Tous les schémas ciblent `UniformGrid1D` ; les grilles structurées nD arrivent avec [DD-051](https://github.com/biface/oxiflow/issues/152) (v0.11.5 [J11]), les éléments finis avec les jalons v0.11.0 et v0.12.0.
- **Flux linéaire à coefficients constants.** Les schémas de flux du crate couvrent $v \cdot u - D \cdot \partial u / \partial x$ avec $v$ et $D$ constants sur un champ scalaire. Un flux non linéaire ou un système s'écrit comme son propre `FluxDivergenceOperator`, comme le fait le modèle de référence lahar (flux de Rusanov, MUSCL limité par MinMod sur trois champs), ou avec des dérivées par différences finies dans le modèle, comme le fait le modèle de référence Burgers.
- **Contrôle de Courant–Friedrichs–Lewy par la seule vitesse déclarée.** Un modèle qui ne déclare pas de vitesse d'onde (une advection écrite avec des dérivées par différences finies, par exemple) n'est pas contrôlé ; le contrôle utilise une vitesse et une longueur pour tout le maillage, et les vitesses et longueurs par axe arriveront avec la grille structurée nD ([DD-051](https://github.com/biface/oxiflow/issues/152)). Voir [Contrôle de stabilité](#contrôle-de-stabilité).
- **`AdaptiveFlux` ne mélange que `WENO3`** ; aucun usage n'a demandé `WENO5` dans le mélange.

## Pour aller plus loin

- [Intégration et solveurs numériques](Numerical-integrators#French) — la méthode des lignes et l'articulation des trois choix
- [Intégration temporelle](Temporal-integration#French) — ordre, stabilité et condition de Courant–Friedrichs–Lewy côté temps
- [Solveurs implicites](Implicit-solvers#French) et [Machinerie de résolution](Solving-machinery#French) — comment la largeur de bande d'un schéma est exploitée
- [Conditions aux limites](Boundary-conditions#French) — les conditions derrière `FluxBoundary::GhostCell`
- [Architecture](Architecture#opérateurs-de-discrétisation-spatiale--inv-2) — l'invariant INV-2
- [Abaques de dispatch](Dispatch-abaques#French) — quand les boucles parallèles deviennent rentables
