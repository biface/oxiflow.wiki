<a name="English"></a>
# Physical domains and equations

🇬🇧 English | [🇫🇷 Français](#French)

oxiflow solves physical problems from very different fields with one machinery. This page explains why that is possible: every problem is first written in the same mathematical form, then that form is turned into something a computer can advance in time. It is written for a reader who can read an equation but does not know the physics behind it; each symbol is explained where it first appears.

- [Canonical form](#canonical-form)
- [Physical domains](#physical-domains)
- [Second-order systems in time](#second-order-systems-in-time)
- [Numerical stability](#numerical-stability)
- [Where to go next](#where-to-go-next)

---

## Canonical form

### Fields, positions and rates of change

A **field** is a quantity that has a value at every point of a region and at every time: the temperature in a metal bar, the concentration of a dissolved substance in a column, the depth of water in a channel. It is written $u(\mathbf{x}, t)$:

- $t$ is time, in seconds unless stated otherwise;
- $\mathbf{x}$ is the position. Bold letters denote **vectors**, lists of numbers with a direction: in three dimensions $\mathbf{x} = (x, y, z)$, the three coordinates of a point. In one dimension, along a bar or a column, the position is a single number $x$ (or $z$ for a depth or a height).

The field changes with both position and time. Its **partial derivative** with respect to time, $\partial u / \partial t$, is its rate of change at a fixed position: how fast the temperature rises at one point of the bar, other variables held constant. The symbol $\partial$ (a rounded d) says that the function depends on several variables and only one of them varies. Likewise $\partial u / \partial x$ is the slope of the field along $x$ at a fixed time, and $`\partial^2 u / \partial x^2`$, the derivative of that slope, measures its **curvature**: positive where the profile is hollow, negative where it is humped.

### A conservation law

Most physical laws used here express the **conservation** of a quantity (mass, heat, momentum): it cannot appear or vanish, it can only move or be transformed. Their common form is

```math
\frac{\partial u}{\partial t} + \nabla \cdot F = S
```

and it reads: *the rate at which the amount changes at a point, plus what flows away from that point, equals what is created there.*

- $u$ is the **density** of the conserved quantity: an amount per unit volume (moles per litre, joules per cubic metre).
- $F$ is its **flux**: the amount that crosses a unit area per unit time. It has a direction, so in several dimensions it is a vector. In one dimension it is a number whose sign gives the direction: positive when the quantity flows towards increasing $x$.
- $\nabla \cdot F$ (read *divergence of F*) is the net amount leaving a point per unit volume and per unit time, explained below. In one dimension it is simply $\partial F / \partial x$: if the flux grows along $x$, more leaves on the right than enters on the left, and the amount in between decreases.
- $S$ is a **source**: an amount created (positive) or destroyed (negative) per unit volume and per unit time, by a chemical reaction, a heater, an injection.

### The ∇ operator

$\nabla$ (read *nabla*) is the list of the three partial derivatives in space, $(\partial / \partial x, \partial / \partial y, \partial / \partial z)$. It is a vector *of derivatives*, waiting to be applied to something. Three combinations appear on this page:

- Applied to a field $u$, it gives the **gradient** $\nabla u = (\partial u / \partial x, \partial u / \partial y, \partial u / \partial z)$, a vector that points where $u$ increases fastest, with a length equal to that rate of increase.
- Combined with a vector $`F = (F_x, F_y, F_z)`$ by a **dot product** (multiply the matching components and add), it gives the **divergence** $`\nabla \cdot F = \partial F_x / \partial x + \partial F_y / \partial y + \partial F_z / \partial z`$, a single number: what flows out of a small volume around the point, minus what flows in, per unit volume.
- Applied twice, divergence of the gradient, it gives the **Laplacian** $`\nabla^2 u = \nabla \cdot \nabla u`$, in one dimension the curvature $`\partial^2 u / \partial x^2`$.

When the field is itself a vector, a velocity for instance, its flux has one vector per component, a table of numbers indexed by two directions, called a **tensor** (here of rank 2, for its two indices). The divergence then applies row by row and gives a vector. The [shallow-water equations](#free-surface-flow-shallow-water) below are the example on this page.

### Two fluxes found everywhere

Two kinds of flux appear in almost every domain below.

- **Advection**: the quantity is carried by a flow of velocity $\mathbf{v}$ (in m/s), and $F = \mathbf{v} \cdot u$. In one dimension, a concentration of 2 mol/m³ carried at 1 mm/s gives a flux of $2 \cdot 10^{-3}$ mol per square metre and per second, proportional to both.
- **Diffusion**: the quantity spreads from where there is more of it to where there is less, at a rate proportional to the slope, $F = -D \cdot \nabla u$. The minus sign makes it flow down the slope. $D$ is the **diffusivity**, in m²/s; the same law is called Fick's law for matter, Fourier's law for heat. With a constant $D$, the divergence of this flux is $-D \cdot \nabla^2 u$, so diffusion makes a hollow profile fill up and a humped one flatten.

Adding the two gives the **advection–diffusion** equation, in one dimension

```math
\frac{\partial u}{\partial t} + \frac{\partial}{\partial x}\left(v \cdot u - D \cdot \frac{\partial u}{\partial x}\right) = S
```

### Other ways to write a physical law

The conservation form is not the only one, and the choice is not neutral:

- **Non-conservative (advective) form.** With a constant velocity, $`\partial (v \cdot u) / \partial x = v \cdot \partial u / \partial x`$, and the advection–diffusion equation can be written $`\partial u / \partial t + v \cdot \partial u / \partial x = D \cdot \partial^2 u / \partial x^2 + S`$. Both forms say the same thing where $u$ is smooth; at a jump (a shock, a concentration front) only the conservation form keeps the right front speed ([Spatial integrators](Spatial-integrators#conservation-laws)). oxiflow accepts both: a model computes its right-hand side as it wishes, and several reference examples use the advective form where nothing jumps.
- **Second order in time.** Waves and vibrations involve an acceleration, $`\partial^2 u / \partial t^2`$. oxiflow rewrites them as first-order systems; see [Second-order systems in time](#second-order-systems-in-time).
- **Energy (variational) form.** A structure at rest takes the shape that minimises its energy; a law can be written as that minimisation instead of a balance. This is the natural starting point of finite elements, which arrive with the v0.11.0 and v0.12.0 milestones; it is not oxiflow's entry point today.
- **Steady problems.** When nothing changes in time, $\partial u / \partial t = 0$ and the law becomes an equation in space alone. oxiflow has no dedicated steady solver: it reaches a steady state by advancing in time until the solution stops changing, with large implicit steps (the graded bar of the heat example does this).

oxiflow starts from the conservation form, first order in time, because it fits the method of lines ([Numerical integrators](Numerical-integrators#English)): space is discretised first, and what remains is a set of ordinary differential equations in time that any of its integrators can advance.

### What oxiflow integrates

Moving the flux to the right-hand side gives

```math
\frac{\partial u}{\partial t} = f, \qquad f = S - \nabla \cdot F
```

$f$ collects everything but the time derivative: source *minus* divergence. Once space is discretised on $N$ nodes, the field becomes the list of its $N$ nodal values, written in bold $\mathbf{u}$, and the equation becomes $d\mathbf{u}/dt = \mathbf{f}(\mathbf{u}, t)$: one ordinary differential equation per node (the $d$ is now straight, since only time remains as a variable).

In oxiflow, $\mathbf{f}$ is what `PhysicalModel::compute_physics` returns. The ingredients it needs (a gradient, a Laplacian, a coefficient that varies along the bar, a measured feed) are computed beforehand by context calculators and handed to the model by name, as `ContextVariable`s ([DA-012](https://github.com/biface/oxiflow/issues/12)); a model whose flux is a standard advection–diffusion can instead be built from a flux scheme with `DiscretizedModel` ([Spatial integrators](Spatial-integrators#English)). The state holds one value per node (`ScalarField`), or several when the problem has several fields (`VectorField`, one column per field).

```mermaid
flowchart TD
    A["Physical phenomenon\nheat, solute, water, field"] --> B["Conservation law\n∂u/∂t + ∇·F = S"]
    B --> C["Right-hand side\nf = S − ∇·F"]
    C --> D["Terms as context variables\ngradient, Laplacian, coefficients, data"]
    C --> E["or a flux scheme\nDiscretizedModel"]
    D --> F["PhysicalModel::compute_physics\nreturns f at every node"]
    E --> F
    F --> G["Boundary conditions\nBoundary-conditions page"]
    G --> H["Time integrator\nexplicit or implicit"]
```

### Each term, its numerical difficulty

The physics changes from one domain to the next, but the same few terms come back, each with its own difficulty:

| Term | Typical form | Numerical difficulty | What it dictates |
|---|---|---|---|
| Diffusion | $`D \cdot \partial^2 u / \partial x^2`$ | stiffness: an explicit step must be shorter than $`\Delta x^2 / (2 \cdot D)`$, which shrinks fast with the grid spacing $\Delta x$ | implicit integrators for fine grids or long times |
| Advection | $`v \cdot \partial u / \partial x`$ | fronts that a centred scheme turns into oscillations; an explicit step limited by $\Delta x / \lvert v \rvert$ | upwind, limited or WENO schemes; Courant–Friedrichs–Lewy condition |
| Reaction | $k \cdot u$, $u \cdot v^2$ | its own time scale, $1/k$, sometimes much shorter than the others | step size, or an implicit integrator |
| Nonlinearity | $u \cdot \partial u / \partial x$, $K(u)$ | the right-hand side is not proportional to $u$; an implicit step needs Newton's method | [Solving machinery](Solving-machinery#English) |
| Several fields | $(u, v)$, $(h, h \cdot u)$ | coupled equations on one grid, or on several grids | `VectorField`; several domains and a coupling |

---

## Physical domains

Each domain below follows the same plan: the phenomenon, its equation with every symbol explained, the same equation in canonical form, what makes it hard numerically, and how oxiflow solves it. Seven domains have a reference example in the crate; two are covered by the canonical form without an example, and their section says how they could be modelled. The parameters and results quoted for the seven come from those examples as they are coded in oxiflow.

### Chromatographic transport

**Phenomenon.** A chromatography column is a tube packed with porous grains. A liquid, the **mobile phase**, flows through it and carries dissolved substances, the **solutes**. Each solute sticks to the grains (it **adsorbs**) and comes off again, more or less strongly. A solute that sticks more moves more slowly, so different solutes leave the column at different times: that is how they are separated.

**Equation.** The reference example uses the *ideal* model: no spreading by dispersion, and the two phases always in equilibrium. For each solute $i$, along the column axis $z$:

```math
\frac{\partial c_i}{\partial t} + F_e \cdot \frac{\partial q_i}{\partial t} + u_e \cdot \frac{\partial c_i}{\partial z} = 0
```

- $`c_i`$ is the concentration of solute $i$ in the liquid, in mol/L;
- $`q_i`$ is the amount adsorbed on the grains, per unit volume of grain;
- $\varepsilon$ is the **porosity**, the fraction of the column volume occupied by liquid (0.4 in the example);
- $`F_e = (1 - \varepsilon)/\varepsilon`$ is the ratio of grain volume to liquid volume (1.5);
- $`u_e = v/\varepsilon`$ is the speed of the liquid between the grains, $v$ being the flow rate per unit cross-section (2.5 mm/s for $v$ = 1 mm/s).

The **isotherm** says how much is adsorbed at equilibrium, given the concentrations in the liquid. The example uses a competitive Langmuir isotherm, in which solutes compete for the same sites, plus a linear term:

```math
q_i = \lambda \cdot c_i + \frac{\bar{N} \cdot K_i \cdot c_i}{1 + K_1 \cdot c_1 + K_2 \cdot c_2}
```

$\bar{N}$ is the number of sites per unit volume of grain, $`K_i`$ the affinity of solute $i$ for a site (1.1 and 1.7 L/mol), $\lambda$ the linear part (1).

**In canonical form.** The conserved quantity of solute $i$ is what is in the liquid plus what is on the grains, $`n_i = c_i + F_e \cdot q_i`$; only the liquid moves, so the flux is $`u_e \cdot c_i`$:

```math
\frac{\partial n_i}{\partial t} + \frac{\partial (u_e \cdot c_i)}{\partial z} = 0, \qquad S = 0
```

**Numerical character.** Because $`q_i`$ depends on both concentrations, the rate $`\partial q_i / \partial t`$ involves both rates $`\partial c_1 / \partial t`$ and $`\partial c_2 / \partial t`$ (by the chain rule, $`\partial q_i / \partial t = \partial q_i / \partial c_1 \cdot \partial c_1 / \partial t + \partial q_i / \partial c_2 \cdot \partial c_2 / \partial t`$). At each node the two equations therefore form a small system of two equations in the two unknown rates, which has to be solved before the rates are known. And with a Langmuir isotherm, high concentrations travel faster than low ones, so the fronts steepen into jumps (shocks): this is a transport problem with fronts.

**With oxiflow.** The state is a `VectorField` with one column per solute. The model (`rsc/models/langmuir_multi.rs`) solves the two-by-two system at every node and reads the slope $`\partial c_i / \partial z`$ from a first-order upwind gradient (`FDGradientCalculator`, `FDScheme::Backward`), monotone across the fronts. The feed follows a `TemporalInjection::SustainedStep` profile, which the model itself uses as the value upstream of the inlet node: its state is a `VectorField`, to which the boundary conditions of the crate do not apply. RK4 advances it with a step of 0.5 s, at a Courant number of about 0.5. The equilibrium theory gives the exact arrival time of both fronts and the height of the *roll-up*, the plateau where the less retained solute leaves above its feed concentration (29 % above here), displaced by the other. With dispersion added, the inlet takes a Danckwerts condition ([Boundary conditions](Boundary-conditions#the-danckwerts-conditions)).

Example: [competitive frontal analysis](Example-competitive-frontal-analysis#English), `competitive_frontal_analysis`.

### Transient heat transfer

**Phenomenon.** Heat flows through a solid from hot to cold regions; a bar heated at one end warms up progressively along its length.

**Equation.** Along a bar of axis $x$:

```math
\rho \cdot c_p \cdot \frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\left(\lambda \cdot \frac{\partial T}{\partial x}\right) + Q
```

- $T$ is the temperature, in °C or K;
- $\rho$ is the density (7850 kg/m³ for steel) and $`c_p`$ the specific heat, the energy needed to warm one kilogram by one degree (460 J/(kg·K)); their product is the heat stored per unit volume and per degree;
- $\lambda$ is the thermal conductivity (50 W/(m·K)), which may vary along the bar;
- $Q$ is a heat source per unit volume, in W/m³.

**In canonical form.** The conserved quantity is the heat content $`\rho \cdot c_p \cdot T`$, the flux is Fourier's law $`F = -\lambda \cdot \partial T / \partial x`$ and the source is $Q$. Dividing by $`\rho \cdot c_p`$ when it is constant gives a diffusion equation for $T$ with the **thermal diffusivity** $`\alpha = \lambda / (\rho \cdot c_p)`$, about $1.39 \cdot 10^{-5}$ m²/s for steel.

**Numerical character.** Pure diffusion, hence stiff: on a 0.1 m bar with 1 mm between nodes, an explicit step would have to stay below $`\Delta x^2 / (2 \cdot \alpha) \approx 0.036`$ s, while the slowest cooling mode takes about 73 s. Two thousand explicit steps for one time constant is the case for implicit integrators.

**With oxiflow.** Two cases share one model. For a conductivity that varies along the bar, the model expands the derivative, $`\lambda \cdot T'' + \lambda' \cdot T'`$ (a prime denotes $\partial / \partial x$), and reads four context values: the Laplacian and the centred gradient of $T$ (`FDLaplacianCalculator`, `FDGradientCalculator`), and $\lambda$ and its derivative as coefficient fields (`CoefficientField::of_x`). Both ends are held by `Dirichlet` conditions. A homogeneous bar cooling from 100 °C with its ends held at 20 °C is advanced by Crank–Nicolson and BDF2 with steps of 0.5 s and checked against the exact Fourier-series solution; a bar whose conductivity doubles from one end to the other is brought to its steady state by Backward Euler with steps of 50 s and checked against the exact logarithmic profile.

Example: [heat transfer in a bar](Example-heat-transfer-1d#English), `heat_transfer_1d`.

### Reaction–diffusion systems

**Phenomenon.** Chemical species that diffuse and react with each other can organise themselves into spatial patterns (spots, stripes, pulses that split), even from an almost uniform start. The Gray–Scott model is the classic example: a substance $U$ is fed in and turned into an autocatalyst $V$ (a species that speeds up its own production), which is removed.

**Equation.** In dimensionless form (no units), on a ring:

```math
\frac{\partial u}{\partial t} = D_u \cdot \frac{\partial^2 u}{\partial x^2} - u \cdot v^2 + F \cdot (1 - u), \qquad \frac{\partial v}{\partial t} = D_v \cdot \frac{\partial^2 v}{\partial x^2} + u \cdot v^2 - (F + k) \cdot v
```

- $u$ and $v$ are the concentrations of the two species;
- $`D_u`$ and $`D_v`$ are their diffusivities ($2 \cdot 10^{-5}$ and $10^{-5}$);
- $u \cdot v^2$ is the reaction rate, which turns $U$ into $V$;
- $F$ is the feed rate of $U$, $k$ the removal rate of $V$.

**In canonical form.** Two fields, each with a diffusive flux and a source made of the reaction terms. The equations are coupled through their sources only.

**Numerical character.** The reaction term is nonlinear and couples the two fields; patterns appear because the two species diffuse at different rates (a *Turing instability*), so the result is sensitive to the accuracy of both diffusion and reaction.

**With oxiflow.** The state is a `VectorField` with two columns, $u$ and $v$; the model reads the Laplacian of each column from an `FDLaplacianCalculator` built for that component. The ring is closed by the model itself: the calculator takes one-sided stencils at the two end nodes, and the model replaces them with the centred stencil across the closure, node $n - 1$ being followed by node 0. oxiflow has no periodic condition for finite differences. RK4 advances both cases. The growth rates of small modes are checked against the exact rates of the linearised equations, and the self-replicating pulses against their count at three times.

Example: [Gray–Scott reaction–diffusion](Example-gray-scott-1d#English), `gray_scott_1d`.

### Flow in porous media

**Phenomenon.** Water flows through a soil or a rock through its pores. When a saturated clay layer is suddenly loaded (by a building, an embankment), the water in the pores first carries the load as an **excess pore pressure**; that pressure then dissipates as the water slowly drains out, and the clay settles. This is **consolidation**.

**Equation.** Terzaghi's equation, along the depth $z$:

```math
\frac{\partial u}{\partial t} = c_v \cdot \frac{\partial^2 u}{\partial z^2}
```

- $u$ is the excess pore pressure, in Pa (100 kPa at the start in the example);
- $`c_v`$ is the **coefficient of consolidation**, in m²/s, which combines how easily water flows through the clay (its permeability) and how much the clay compresses under load (1 m²/year in the example).

It comes from two laws: Darcy's law, which says that water flows down the pressure gradient at a rate set by the permeability, and the conservation of water, which links the water leaving a volume to the compression of the clay.

**In canonical form.** A diffusion equation for the pressure, with flux $`F = -c_v \cdot \partial u / \partial z`$ and no source.

**Numerical character.** Diffusion again, on long time scales: on a 4 m layer drained at both faces, the characteristic time is $`H^2 / c_v`$ = 4 years for a drainage path $H$ = 2 m, while an explicit step on 4 cm cells would have to stay below about 7 hours.

**With oxiflow.** The model is one context value, the Laplacian of the pressure, scaled by $`c_v`$. The drained faces are held at zero by `Dirichlet` conditions. BDF2 advances it with steps of a little over a week, checked against Terzaghi's series solution, both the pressure profiles and the average degree of consolidation.

Example: [Terzaghi consolidation](Example-consolidation-1d#English), `consolidation_1d`.

**Without an example: unsaturated soils (Richards' equation).** Above the water table, pores hold both water and air, and the ease of flow depends strongly on how wet the soil is. Richards' equation, $`\partial \theta / \partial t = \partial / \partial z \left(K(h) \cdot (\partial h / \partial z + 1)\right)`$, with $\theta$ the water content, $h$ the suction head and $K(h)$ the conductivity, has the same conservation form, with a diffusivity that depends on the solution itself. It could be modelled by a `PhysicalModel` that computes $K$ from the state at each evaluation and reads the gradient of $h$ from a calculator; the strong nonlinearity calls for an implicit integrator with Newton's method. No reference example covers it, and no milestone carries one.

### Free-surface flow (shallow water)

**Phenomenon.** In a river, a channel or a lake, water is much shallower than it is long. Its depth and its velocity can then be averaged over the depth, and the flow described by two fields along the channel: the water depth and the depth-averaged velocity. These are the **shallow-water** or **Saint-Venant** equations. A lahar, a flow of water loaded with volcanic debris, follows the same equations with extra terms for the solids it carries.

**Equation.** For a channel of axis $x$:

```math
\frac{\partial h}{\partial t} + \frac{\partial (h \cdot u)}{\partial x} = 0, \qquad \frac{\partial (h \cdot u)}{\partial t} + \frac{\partial}{\partial x}\left(h \cdot u^2 + \frac{g \cdot h^2}{2}\right) = -g \cdot h \cdot \frac{\partial b}{\partial x} - \frac{\tau}{\rho}
```

- $h$ is the water depth and $u$ the depth-averaged velocity; $h \cdot u$ is the discharge per unit width, in m²/s;
- $g$ is the acceleration due to gravity (9.81 m/s²);
- $b$ is the height of the bed, whose slope drives the flow;
- $\tau$ is the friction of the bed on the flow, $\rho$ the density of the water.

The first equation conserves the volume of water, the second its momentum (mass times velocity): $h \cdot u^2$ is momentum carried by the flow, $g \cdot h^2/2$ the push of the hydrostatic pressure.

**In canonical form.** Here the field is a vector, $(h, h \cdot u)$, and so is its flux, $(h \cdot u, h \cdot u^2 + g \cdot h^2/2)$, one flux per conserved quantity. The bed slope and the friction are sources. The lahar model adds two conserved quantities, the volume of solids and the height of the bed, which erosion and deposition change.

**Numerical character.** Information travels at the speeds $u \pm \sqrt{g \cdot h}$, and the flux is nonlinear, so fronts steepen into **bores** (moving jumps of the water surface). This is the typical case for a conservative finite-volume scheme with a limiter, and its explicit step is limited by the Courant–Friedrichs–Lewy condition on the fastest wave.

**With oxiflow.** The lahar model (`rsc/models/lahar_*.rs`, four conserved fields in a `VectorField`) defines its own `FluxDivergenceOperator`: a Rusanov flux on a reconstruction limited by MinMod ([Spatial integrators](Spatial-integrators#monotonicity-and-godunovs-theorem)). The reference example runs a lahar down a 4 km channel into a 15 m deep lake: channel and lake are two domains on their own grids, advanced together by `MultiDomainOrchestrator` and coupled only through two `CouplingOperator`s that carry the outflow of the channel across the lip into the lake. Explicit Euler advances both with a step of 0.1 s, at a Courant number of about 0.3. The example checks that mass and solids pass from one grid to the other without loss, and that the bore in the lake obeys the Rankine–Hugoniot jump conditions, the conservation laws written across a jump.

Example: [lahar into a lake](Example-lahar-lake-wave#English), `lahar_lake_wave`.

### Resistive magnetic diffusion

**Phenomenon.** When a magnetic field is switched on next to a metal, it does not enter the metal at once: currents induced in the conductor oppose the change, and the field creeps in progressively, the faster the worse the conductor.

**Equation.** For the component $B$ of the field parallel to a flat surface, at depth $x$ below it:

```math
\frac{\partial B}{\partial t} = \eta \cdot \frac{\partial^2 B}{\partial x^2}, \qquad \eta = \frac{1}{\mu_0 \cdot \sigma}
```

- $B$ is the magnetic field, in tesla;
- $\sigma$ is the electrical conductivity of the metal, in siemens per metre ($5.96 \cdot 10^7$ S/m for copper);
- $`\mu_0 = 4 \pi \cdot 10^{-7}`$ H/m is the magnetic permeability of vacuum, a constant;
- $\eta$ is the **magnetic diffusivity**, in m²/s (about $1.3 \cdot 10^{-2}$ m²/s for copper).

It is derived from Maxwell's equations when the displacement current is neglected, the usual approximation in a good conductor.

**In canonical form.** A diffusion equation for $B$, flux $`F = -\eta \cdot \partial B / \partial x`$, no source. The field penetrates to a depth that grows like $\sqrt{\eta \cdot t}$.

**Numerical character.** Stiff diffusion with a high diffusivity: with 0.25 mm between nodes, an explicit step in copper would have to stay below about $2.3 \cdot 10^{-6}$ s.

**With oxiflow.** One context value, the Laplacian of $B$, scaled by $\eta$; `Dirichlet` conditions at the surface and the far face. BDF2 with steps of $10^{-5}$ s, four times the explicit limit, checked against the exact solution for a thick conductor and against the scaling of the penetration depth.

Example: [magnetic diffusion](Example-magnetic-diffusion-1d#English), `magnetic_diffusion_1d`.

### Viscous Burgers equation

**Phenomenon.** Burgers' equation is a model of fluid mechanics with no particular material behind it: a velocity that carries itself, so that fast regions catch up with slow ones and fronts steepen, and a viscosity that smooths them. It is used to test schemes on the competition between steepening and diffusion, and here to study a **boundary layer**, the thin region near a wall where the velocity drops to zero.

**Equation.** In dimensionless form:

```math
\frac{\partial u}{\partial t} + u \cdot \frac{\partial u}{\partial x} = \nu \cdot \frac{\partial^2 u}{\partial x^2}
```

- $u$ is the velocity, in units of the incoming velocity;
- $\nu$ is the viscosity, the inverse of the **Reynolds number** $\text{Re}$, which compares carrying by the flow with smoothing by viscosity.

**In canonical form.** Since $u \cdot \partial u / \partial x = \partial (u^2/2) / \partial x$, the flux is $`F = u^2/2 - \nu \cdot \partial u / \partial x`$, with no source.

**Numerical character.** A nonlinear advection that makes fronts as thin as about $\nu$, and a diffusion that is stiffer as the grid is refined to resolve them.

**With oxiflow.** The model (`rsc/models/viscous_burgers.rs`) uses the advective form and reads the centred gradient and the Laplacian of $u$ from two calculators. A viscous shock runs into a wall where `Dirichlet` conditions hold the velocity at zero, and relaxes into a steady boundary layer; RK4 advances it, and the layer is checked against its exact profile for three Reynolds numbers.

Example: [Burgers boundary layer](Example-burgers-boundary-layer#English), `burgers_boundary_layer`.

### Electrochemical transport (without an example)

**Phenomenon.** In an electrolyte (a battery, an electrochemical cell, a biological membrane), the dissolved ions move by diffusion and are also pushed by the electric field, positive ions one way and negative ions the other.

**Equation.** The Nernst–Planck equation gives the flux of each ion $i$:

```math
\frac{\partial c_i}{\partial t} + \nabla \cdot F_i = S_i, \qquad F_i = -D_i \cdot \nabla c_i - \frac{z_i \cdot D_i \cdot \mathcal{F}}{R \cdot T} \cdot c_i \cdot \nabla \phi
```

- $`c_i`$ is the concentration of ion $i$ and $`D_i`$ its diffusivity;
- $`z_i`$ is its charge number (+1, −2…);
- $\phi$ is the electric potential, in volts; $-\nabla \phi$ is the electric field;
- $\mathcal{F}$ is Faraday's constant, $R$ the gas constant and $T$ the temperature: $`\mathcal{F} / (R \cdot T)`$ converts a potential into a push on a charge.

The potential itself depends on the charges: either through Poisson's equation, or, away from electrodes, through the condition that the solution stays electrically neutral.

**How it could be modelled.** The concentrations would form a `VectorField`, one column per ion, each with a flux in canonical form. The difficulty is the potential: it is not advanced in time but recomputed from the concentrations at each evaluation, by solving an equation in space. A context calculator could provide it to the model, as it provides a gradient today. No reference example covers this domain, and no milestone carries one.

---

## Second-order systems in time

**The problem.** Vibrations and waves involve an **acceleration**, the second derivative in time. A vibrating string obeys the wave equation, $`\partial^2 u / \partial t^2 = c^2 \cdot \partial^2 u / \partial x^2`$, with $u$ the displacement of the string and $c$ the speed of the waves along it. A discretised structure obeys $`M \cdot \ddot{u} + C \cdot \dot{u} + K \cdot u = f`$, where a dot denotes a time derivative ($\dot{u}$ is the velocity, $\ddot{u}$ the acceleration), $M$ holds the masses, $C$ the damping, $K$ the stiffnesses and $f$ the applied forces.

**Order reduction.** oxiflow's integrators advance first-order equations. A second-order equation becomes two first-order ones by taking the velocity $w = \partial u / \partial t$ as a second field:

```math
\frac{\partial u}{\partial t} = w, \qquad \frac{\partial w}{\partial t} = c^2 \cdot \frac{\partial^2 u}{\partial x^2}
```

The state becomes a `VectorField` with two columns, the displacement and the velocity, and every integrator applies unchanged ([DD-030](https://github.com/biface/oxiflow/issues/81)). The price is a state twice as large.

**Other methods, not in oxiflow.** Structural engineering usually works directly on the second-order form: Newmark's method and its Hilber–Hughes–Taylor variant, tuned to damp spurious high frequencies. Runge–Kutta–Nyström methods exploit the second-order structure to save evaluations. Symplectic methods (Störmer–Verlet) preserve the energy of an undamped system over very long times. A dedicated Runge–Kutta–Nyström family was considered and not retained, since order reduction covers every case targeted; none of these methods is on a milestone.

**What the integrator does to the energy.** Without damping, a vibration keeps its amplitude forever. A reduced system, advanced numerically, may not. For an oscillator of angular frequency $\omega = 1$ and a step $\Delta t = 0.1$, one period takes about 63 steps, and after one period the amplitude has been multiplied by:

| Integrator | Factor per step | After one period |
|---|---|---|
| Forward Euler | 1.0050 | 1.37: grows, unstable |
| Backward Euler | 0.9950 | 0.73: strongly damped |
| Crank–Nicolson | 1 | 1: preserved |
| RK4 | $1 - 7 \cdot 10^{-9}$ | $1 - 4 \cdot 10^{-7}$: almost preserved |

For a vibration, the choice of integrator is therefore a physical choice as well as a numerical one: Backward Euler removes energy that the system does not lose.

**How a structure could be modelled.** A string or a rod in tension needs only the second derivative of the displacement: a model would read the Laplacian of the first column (`FDLaplacianCalculator` with `with_component`) and return the velocity column and the acceleration. No reference example covers it, and no milestone carries one.

---

## Numerical stability

An explicit integrator is only stable if its step is shorter than the fastest process the equations contain. Three limits come back across the domains; for Forward Euler, with a centred Laplacian:

| Process | Limit on the step | Origin |
|---|---|---|
| Advection at speed $v$ | $`\Delta t \le \Delta x / \lvert v \rvert`$ | the Courant–Friedrichs–Lewy condition: a wave must not cross more than one cell per step |
| Diffusion with diffusivity $D$ | $`\Delta t \le \Delta x^2 / (2 \cdot D)`$ | the fastest diffusive mode, which shrinks with the square of the spacing |
| Reaction at rate $k$ | $`\Delta t \le 2 / k`$ | for $du/dt = -k \cdot u$, one step multiplies $u$ by $1 - k \cdot \Delta t$, which must stay between −1 and 1 |

Other explicit methods change the constants, not the form: RK4 allows about 1.4 times the diffusive limit of Forward Euler, which is why the Burgers example keeps $`\nu \cdot \Delta t / \Delta x^2`$ at or below 0.6. Implicit integrators remove the limits as far as stability goes, and the step is then chosen for accuracy ([Temporal integration](Temporal-integration#English)).

In the reference examples:

| Example | Fastest process | Explicit limit | Step used | Integrator |
|---|---|---|---|---|
| Chromatography | advection, 0.65 mm/s at most, $\Delta z$ = 0.625 mm | about 1 s | 0.5 s | RK4 |
| Heat, steel bar | diffusion, $\Delta x$ = 1 mm | 0.036 s | 0.5 s and 50 s | Crank–Nicolson, BDF2, Backward Euler |
| Consolidation | diffusion, $\Delta z$ = 4 cm | about 7 hours | about 7 days | BDF2 |
| Magnetic diffusion, copper | diffusion, $\Delta x$ = 0.25 mm | $2.3 \cdot 10^{-6}$ s | $10^{-5}$ s | BDF2 |
| Lahar and lake | waves at $u + \sqrt{g \cdot h}$, $\Delta x$ = 5 m | about 0.3 s | 0.1 s | Forward Euler |

The diffusive examples use implicit integrators with steps four to more than a thousand times the explicit limit; the transport examples use explicit integrators within it.

---

## Where to go next

- [Numerical integrators](Numerical-integrators#English) — the method of lines
- [Spatial integrators](Spatial-integrators#English) — how $\nabla \cdot F$ is discretised
- [Temporal integration](Temporal-integration#English) — stability, stiffness and the choice of integrator
- [Boundary conditions](Boundary-conditions#English) — closing each problem at its edges

---

<a name="French"></a>
# Domaines physiques et équations

[🇬🇧 English](#English) | 🇫🇷 Français

oxiflow résout des problèmes physiques issus de domaines très différents avec une seule machinerie. Cette page explique pourquoi c'est possible : chaque problème est d'abord écrit sous la même forme mathématique, puis cette forme est transformée en quelque chose qu'un ordinateur peut faire avancer dans le temps. Elle s'adresse à un lecteur qui sait lire une équation sans connaître la physique qui est derrière ; chaque symbole est expliqué à sa première apparition.

- [Forme canonique](#forme-canonique)
- [Domaines physiques](#domaines-physiques)
- [Systèmes du second ordre en temps](#systèmes-du-second-ordre-en-temps)
- [Stabilité numérique](#stabilité-numérique)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Forme canonique

### Champs, positions et vitesses de variation

Un **champ** est une grandeur qui a une valeur en chaque point d'une région et à chaque instant : la température dans une barre de métal, la concentration d'une substance dissoute dans une colonne, la hauteur d'eau dans un chenal. On l'écrit $u(\mathbf{x}, t)$ :

- $t$ est le temps, en secondes sauf mention contraire ;
- $\mathbf{x}$ est la position. Les lettres grasses désignent des **vecteurs**, des listes de nombres porteuses d'une direction : en trois dimensions $\mathbf{x} = (x, y, z)$, les trois coordonnées d'un point. En une dimension, le long d'une barre ou d'une colonne, la position est un seul nombre $x$ (ou $z$ pour une profondeur ou une hauteur).

Le champ varie avec la position et avec le temps. Sa **dérivée partielle** par rapport au temps, $\partial u / \partial t$, est sa vitesse de variation en une position fixe : à quelle vitesse la température monte en un point de la barre, les autres variables étant tenues constantes. Le symbole $\partial$ (un d arrondi) indique que la fonction dépend de plusieurs variables et qu'une seule varie. De même, $\partial u / \partial x$ est la pente du champ selon $x$ à un instant fixé, et $`\partial^2 u / \partial x^2`$, la dérivée de cette pente, mesure sa **courbure** : positive là où le profil est en creux, négative là où il est en bosse.

### Une loi de conservation

La plupart des lois physiques utilisées ici expriment la **conservation** d'une grandeur (masse, chaleur, quantité de mouvement) : elle ne peut ni apparaître ni disparaître, seulement se déplacer ou se transformer. Leur forme commune est

```math
\frac{\partial u}{\partial t} + \nabla \cdot F = S
```

et se lit : *la vitesse à laquelle la quantité varie en un point, plus ce qui s'écoule hors de ce point, égale ce qui y est créé.*

- $u$ est la **densité** de la grandeur conservée : une quantité par unité de volume (moles par litre, joules par mètre cube).
- $F$ est son **flux** : la quantité qui traverse une surface unité par unité de temps. Il a une direction ; en plusieurs dimensions, c'est donc un vecteur. En une dimension, c'est un nombre dont le signe donne le sens : positif quand la grandeur s'écoule vers les $x$ croissants.
- $\nabla \cdot F$ (lire *divergence de F*) est la quantité nette qui quitte un point, par unité de volume et par unité de temps ; elle est expliquée plus bas. En une dimension, c'est simplement $\partial F / \partial x$ : si le flux croît le long de $x$, il sort plus à droite qu'il n'entre à gauche, et la quantité entre les deux diminue.
- $S$ est une **source** : une quantité créée (positive) ou détruite (négative) par unité de volume et par unité de temps, par une réaction chimique, un chauffage, une injection.

### L'opérateur ∇

$\nabla$ (lire *nabla*) est la liste des trois dérivées partielles en espace, $(\partial / \partial x, \partial / \partial y, \partial / \partial z)$. C'est un vecteur *de dérivées*, en attente de ce à quoi l'appliquer. Trois combinaisons apparaissent sur cette page :

- Appliqué à un champ $u$, il donne le **gradient** $\nabla u = (\partial u / \partial x, \partial u / \partial y, \partial u / \partial z)$, un vecteur qui pointe là où $u$ croît le plus vite, de longueur égale à ce taux de croissance.
- Combiné à un vecteur $`F = (F_x, F_y, F_z)`$ par un **produit scalaire** (multiplier les composantes correspondantes et additionner), il donne la **divergence** $`\nabla \cdot F = \partial F_x / \partial x + \partial F_y / \partial y + \partial F_z / \partial z`$, un seul nombre : ce qui sort d'un petit volume autour du point, moins ce qui y entre, par unité de volume.
- Appliqué deux fois, divergence du gradient, il donne le **laplacien** $`\nabla^2 u = \nabla \cdot \nabla u`$, en une dimension la courbure $`\partial^2 u / \partial x^2`$.

Quand le champ est lui-même un vecteur, une vitesse par exemple, son flux comporte un vecteur par composante : un tableau de nombres indexé par deux directions, appelé **tenseur** (ici d'ordre 2, pour ses deux indices). La divergence s'applique alors ligne par ligne et donne un vecteur. Les [équations en eaux peu profondes](#écoulement-à-surface-libre-eaux-peu-profondes) plus bas en sont l'exemple sur cette page.

### Deux flux que l'on retrouve partout

Deux sortes de flux apparaissent dans presque tous les domaines ci-dessous.

- **Advection** : la grandeur est transportée par un écoulement de vitesse $\mathbf{v}$ (en m/s), et $F = \mathbf{v} \cdot u$. En une dimension, une concentration de 2 mol/m³ transportée à 1 mm/s donne un flux de $2 \cdot 10^{-3}$ mole par mètre carré et par seconde, proportionnel aux deux.
- **Diffusion** : la grandeur s'étale de là où il y en a plus vers là où il y en a moins, à une vitesse proportionnelle à la pente, $F = -D \cdot \nabla u$. Le signe moins la fait s'écouler dans le sens de la descente. $D$ est la **diffusivité**, en m²/s ; la même loi s'appelle loi de Fick pour la matière, loi de Fourier pour la chaleur. Avec $D$ constant, la divergence de ce flux vaut $-D \cdot \nabla^2 u$ : la diffusion remplit un profil en creux et aplatit un profil en bosse.

Leur somme donne l'équation d'**advection–diffusion**, en une dimension

```math
\frac{\partial u}{\partial t} + \frac{\partial}{\partial x}\left(v \cdot u - D \cdot \frac{\partial u}{\partial x}\right) = S
```

### D'autres façons d'écrire une loi physique

La forme conservative n'est pas la seule, et le choix n'est pas neutre :

- **Forme non conservative (advective).** Avec une vitesse constante, $`\partial (v \cdot u) / \partial x = v \cdot \partial u / \partial x`$, et l'équation d'advection–diffusion peut s'écrire $`\partial u / \partial t + v \cdot \partial u / \partial x = D \cdot \partial^2 u / \partial x^2 + S`$. Les deux formes disent la même chose là où $u$ est régulier ; à un saut (un choc, un front de concentration), seule la forme conservative garde la bonne vitesse du front ([Intégrateurs spatiaux](Spatial-integrators#lois-de-conservation)). oxiflow accepte les deux : un modèle calcule son second membre comme il l'entend, et plusieurs exemples de référence utilisent la forme advective là où rien ne saute.
- **Second ordre en temps.** Les ondes et les vibrations font intervenir une accélération, $`\partial^2 u / \partial t^2`$. oxiflow les réécrit en systèmes du premier ordre ; voir [Systèmes du second ordre en temps](#systèmes-du-second-ordre-en-temps).
- **Forme énergétique (variationnelle).** Une structure au repos prend la forme qui minimise son énergie ; une loi peut s'écrire comme cette minimisation plutôt que comme un bilan. C'est le point de départ naturel des éléments finis, qui arrivent avec les jalons v0.11.0 et v0.12.0 ; ce n'est pas aujourd'hui le point d'entrée d'oxiflow.
- **Problèmes stationnaires.** Quand rien ne change dans le temps, $\partial u / \partial t = 0$ et la loi devient une équation en espace seul. oxiflow n'a pas de solveur stationnaire dédié : il atteint un état stationnaire en avançant dans le temps jusqu'à ce que la solution ne change plus, à grands pas implicites (la barre à conductivité variable de l'exemple thermique procède ainsi).

oxiflow part de la forme conservative du premier ordre en temps parce qu'elle convient à la méthode des lignes ([Intégration et solveurs numériques](Numerical-integrators#French)) : l'espace est discrétisé d'abord, et il reste un ensemble d'équations différentielles ordinaires en temps que n'importe lequel de ses intégrateurs peut faire avancer.

### Ce qu'oxiflow intègre

En passant le flux dans le second membre, on obtient

```math
\frac{\partial u}{\partial t} = f, \qquad f = S - \nabla \cdot F
```

$f$ rassemble tout sauf la dérivée en temps : la source *moins* la divergence. Une fois l'espace discrétisé sur $N$ nœuds, le champ devient la liste de ses $N$ valeurs nodales, notée en gras $\mathbf{u}$, et l'équation devient $d\mathbf{u}/dt = \mathbf{f}(\mathbf{u}, t)$ : une équation différentielle ordinaire par nœud (le $d$ est maintenant droit, puisque seul le temps reste variable).

Dans oxiflow, $\mathbf{f}$ est ce que renvoie `PhysicalModel::compute_physics`. Les ingrédients dont il a besoin (un gradient, un laplacien, un coefficient qui varie le long de la barre, une alimentation mesurée) sont calculés au préalable par des calculateurs de contexte et remis au modèle par leur nom, comme `ContextVariable` ([DA-012](https://github.com/biface/oxiflow/issues/12)) ; un modèle dont le flux est une advection–diffusion standard peut aussi être construit à partir d'un schéma de flux avec `DiscretizedModel` ([Intégrateurs spatiaux](Spatial-integrators#French)). L'état porte une valeur par nœud (`ScalarField`), ou plusieurs quand le problème a plusieurs champs (`VectorField`, une colonne par champ).

```mermaid
flowchart TD
    A["Phénomène physique\nchaleur, soluté, eau, champ"] --> B["Loi de conservation\n∂u/∂t + ∇·F = S"]
    B --> C["Second membre\nf = S − ∇·F"]
    C --> D["Termes en variables de contexte\ngradient, laplacien, coefficients, données"]
    C --> E["ou un schéma de flux\nDiscretizedModel"]
    D --> F["PhysicalModel::compute_physics\nrenvoie f en chaque nœud"]
    E --> F
    F --> G["Conditions aux limites\npage Boundary-conditions"]
    G --> H["Intégrateur temporel\nexplicite ou implicite"]
```

### Chaque terme, sa difficulté numérique

La physique change d'un domaine à l'autre, mais les mêmes quelques termes reviennent, chacun avec sa difficulté :

| Terme | Forme type | Difficulté numérique | Ce qu'il impose |
|---|---|---|---|
| Diffusion | $`D \cdot \partial^2 u / \partial x^2`$ | raideur : un pas explicite doit rester sous $`\Delta x^2 / (2 \cdot D)`$, qui diminue vite avec l'espacement $\Delta x$ | des intégrateurs implicites pour les grilles fines ou les temps longs |
| Advection | $`v \cdot \partial u / \partial x`$ | des fronts qu'un schéma centré transforme en oscillations ; un pas explicite limité par $\Delta x / \lvert v \rvert$ | des schémas amont, limités ou WENO ; la condition de Courant–Friedrichs–Lewy |
| Réaction | $k \cdot u$, $u \cdot v^2$ | sa propre échelle de temps, $1/k$, parfois bien plus courte que les autres | la taille du pas, ou un intégrateur implicite |
| Non-linéarité | $u \cdot \partial u / \partial x$, $K(u)$ | le second membre n'est pas proportionnel à $u$ ; un pas implicite demande la méthode de Newton | [Machinerie de résolution](Solving-machinery#French) |
| Plusieurs champs | $(u, v)$, $(h, h \cdot u)$ | des équations couplées sur une grille, ou sur plusieurs | `VectorField` ; plusieurs domaines et un couplage |

---

## Domaines physiques

Chaque domaine ci-dessous suit le même plan : le phénomène, son équation avec chaque symbole expliqué, la même équation sous forme canonique, ce qui la rend difficile numériquement, et comment oxiflow la résout. Sept domaines ont un exemple de référence dans le crate ; deux sont couverts par la forme canonique sans exemple, et leur section dit comment on pourrait les modéliser. Les paramètres et résultats cités pour les sept viennent de ces exemples tels qu'ils sont codés dans oxiflow.

### Transport chromatographique

**Phénomène.** Une colonne de chromatographie est un tube rempli de grains poreux. Un liquide, la **phase mobile**, la traverse et transporte des substances dissoutes, les **solutés**. Chaque soluté se fixe sur les grains (il s'**adsorbe**) puis s'en détache, plus ou moins fortement. Un soluté qui se fixe davantage avance plus lentement : des solutés différents sortent donc de la colonne à des moments différents, et c'est ainsi qu'on les sépare.

**Équation.** L'exemple de référence utilise le modèle *idéal* : pas d'étalement par dispersion, et les deux phases toujours à l'équilibre. Pour chaque soluté $i$, le long de l'axe $z$ de la colonne :

```math
\frac{\partial c_i}{\partial t} + F_e \cdot \frac{\partial q_i}{\partial t} + u_e \cdot \frac{\partial c_i}{\partial z} = 0
```

- $`c_i`$ est la concentration du soluté $i$ dans le liquide, en mol/L ;
- $`q_i`$ est la quantité adsorbée sur les grains, par unité de volume de grain ;
- $\varepsilon$ est la **porosité**, la fraction du volume de la colonne occupée par le liquide (0,4 dans l'exemple) ;
- $`F_e = (1 - \varepsilon)/\varepsilon`$ est le rapport du volume de grain au volume de liquide (1,5) ;
- $`u_e = v/\varepsilon`$ est la vitesse du liquide entre les grains, $v$ étant le débit par unité de section (2,5 mm/s pour $v$ = 1 mm/s).

L'**isotherme** dit quelle quantité est adsorbée à l'équilibre, connaissant les concentrations dans le liquide. L'exemple utilise une isotherme de Langmuir compétitive, où les solutés se disputent les mêmes sites, plus un terme linéaire :

```math
q_i = \lambda \cdot c_i + \frac{\bar{N} \cdot K_i \cdot c_i}{1 + K_1 \cdot c_1 + K_2 \cdot c_2}
```

$\bar{N}$ est le nombre de sites par unité de volume de grain, $`K_i`$ l'affinité du soluté $i$ pour un site (1,1 et 1,7 L/mol), $\lambda$ la part linéaire (1).

**Sous forme canonique.** La quantité conservée du soluté $i$ est ce qui est dans le liquide plus ce qui est sur les grains, $`n_i = c_i + F_e \cdot q_i`$ ; seul le liquide se déplace, et le flux est donc $`u_e \cdot c_i`$ :

```math
\frac{\partial n_i}{\partial t} + \frac{\partial (u_e \cdot c_i)}{\partial z} = 0, \qquad S = 0
```

**Caractère numérique.** Comme $`q_i`$ dépend des deux concentrations, la vitesse $`\partial q_i / \partial t`$ fait intervenir les deux vitesses $`\partial c_1 / \partial t`$ et $`\partial c_2 / \partial t`$ (par la règle de dérivation en chaîne, $`\partial q_i / \partial t = \partial q_i / \partial c_1 \cdot \partial c_1 / \partial t + \partial q_i / \partial c_2 \cdot \partial c_2 / \partial t`$). En chaque nœud, les deux équations forment donc un petit système de deux équations à deux inconnues, les deux vitesses, à résoudre avant de les connaître. Et avec une isotherme de Langmuir, les fortes concentrations avancent plus vite que les faibles : les fronts se raidissent en sauts (des chocs). C'est un problème de transport avec fronts.

**Avec oxiflow.** L'état est un `VectorField` à une colonne par soluté. Le modèle (`rsc/models/langmuir_multi.rs`) résout le système deux par deux en chaque nœud et lit la pente $`\partial c_i / \partial z`$ dans un gradient décentré amont d'ordre 1 (`FDGradientCalculator`, `FDScheme::Backward`), monotone à travers les fronts. L'alimentation suit un profil `TemporalInjection::SustainedStep`, que le modèle utilise lui-même comme valeur en amont du nœud d'entrée : son état est un `VectorField`, auquel les conditions aux limites du crate ne s'appliquent pas. RK4 le fait avancer avec un pas de 0,5 s, à un nombre de Courant voisin de 0,5. La théorie de l'équilibre donne le temps d'arrivée exact des deux fronts et la hauteur du *roll-up*, le plateau où le soluté le moins retenu sort au-dessus de sa concentration d'alimentation (29 % au-dessus ici), déplacé par l'autre. Avec de la dispersion, l'entrée prend une condition de Danckwerts ([Conditions aux limites](Boundary-conditions#les-conditions-de-danckwerts)).

Exemple : [analyse frontale compétitive](Example-competitive-frontal-analysis#French), `competitive_frontal_analysis`.

### Transfert thermique transitoire

**Phénomène.** La chaleur traverse un solide des zones chaudes vers les zones froides ; une barre chauffée à un bout se réchauffe progressivement sur sa longueur.

**Équation.** Le long d'une barre d'axe $x$ :

```math
\rho \cdot c_p \cdot \frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\left(\lambda \cdot \frac{\partial T}{\partial x}\right) + Q
```

- $T$ est la température, en °C ou en K ;
- $\rho$ est la masse volumique (7850 kg/m³ pour l'acier) et $`c_p`$ la chaleur massique, l'énergie nécessaire pour réchauffer un kilogramme d'un degré (460 J/(kg·K)) ; leur produit est la chaleur stockée par unité de volume et par degré ;
- $\lambda$ est la conductivité thermique (50 W/(m·K)), qui peut varier le long de la barre ;
- $Q$ est une source de chaleur par unité de volume, en W/m³.

**Sous forme canonique.** La quantité conservée est la chaleur contenue, $`\rho \cdot c_p \cdot T`$, le flux est la loi de Fourier $`F = -\lambda \cdot \partial T / \partial x`$ et la source est $Q$. En divisant par $`\rho \cdot c_p`$ quand il est constant, on obtient une équation de diffusion pour $T$, de **diffusivité thermique** $`\alpha = \lambda / (\rho \cdot c_p)`$, environ $1{,}39 \cdot 10^{-5}$ m²/s pour l'acier.

**Caractère numérique.** Diffusion pure, donc raide : sur une barre de 0,1 m avec 1 mm entre nœuds, un pas explicite devrait rester sous $`\Delta x^2 / (2 \cdot \alpha) \approx 0{,}036`$ s, alors que le mode de refroidissement le plus lent prend environ 73 s. Deux mille pas explicites pour une constante de temps : c'est le cas des intégrateurs implicites.

**Avec oxiflow.** Deux cas partagent un même modèle. Pour une conductivité qui varie le long de la barre, le modèle développe la dérivée, $`\lambda \cdot T'' + \lambda' \cdot T'`$ (un prime désigne $\partial / \partial x$), et lit quatre valeurs de contexte : le laplacien et le gradient centré de $T$ (`FDLaplacianCalculator`, `FDGradientCalculator`), et $\lambda$ et sa dérivée comme champs de coefficients (`CoefficientField::of_x`). Les deux extrémités sont tenues par des conditions `Dirichlet`. Une barre homogène qui refroidit depuis 100 °C, extrémités tenues à 20 °C, avance par Crank–Nicolson et BDF2 à pas de 0,5 s et se compare à la solution exacte en série de Fourier ; une barre dont la conductivité double d'un bout à l'autre est menée à son état stationnaire par Euler implicite à pas de 50 s et se compare au profil logarithmique exact.

Exemple : [transfert thermique dans une barre](Example-heat-transfer-1d#French), `heat_transfer_1d`.

### Systèmes de réaction–diffusion

**Phénomène.** Des espèces chimiques qui diffusent et réagissent entre elles peuvent s'organiser en motifs spatiaux (taches, bandes, impulsions qui se divisent), même à partir d'un état presque uniforme. Le modèle de Gray–Scott en est l'exemple classique : une substance $U$ est apportée et transformée en un autocatalyseur $V$ (une espèce qui accélère sa propre production), lequel est éliminé.

**Équation.** Sous forme adimensionnée (sans unités), sur un anneau :

```math
\frac{\partial u}{\partial t} = D_u \cdot \frac{\partial^2 u}{\partial x^2} - u \cdot v^2 + F \cdot (1 - u), \qquad \frac{\partial v}{\partial t} = D_v \cdot \frac{\partial^2 v}{\partial x^2} + u \cdot v^2 - (F + k) \cdot v
```

- $u$ et $v$ sont les concentrations des deux espèces ;
- $`D_u`$ et $`D_v`$ sont leurs diffusivités ($2 \cdot 10^{-5}$ et $10^{-5}$) ;
- $u \cdot v^2$ est la vitesse de réaction, qui transforme $U$ en $V$ ;
- $F$ est le débit d'apport de $U$, $k$ la vitesse d'élimination de $V$.

**Sous forme canonique.** Deux champs, chacun avec un flux diffusif et une source faite des termes de réaction. Les équations ne sont couplées que par leurs sources.

**Caractère numérique.** Le terme de réaction est non linéaire et couple les deux champs ; les motifs apparaissent parce que les deux espèces diffusent à des vitesses différentes (une *instabilité de Turing*), si bien que le résultat est sensible à la précision de la diffusion comme de la réaction.

**Avec oxiflow.** L'état est un `VectorField` à deux colonnes, $u$ et $v$ ; le modèle lit le laplacien de chaque colonne dans un `FDLaplacianCalculator` construit pour cette composante. L'anneau est refermé par le modèle lui-même : le calculateur prend des stencils décentrés aux deux nœuds d'extrémité, et le modèle les remplace par le stencil centré à travers la fermeture, le nœud $n - 1$ étant suivi du nœud 0. oxiflow n'a pas de condition périodique pour les différences finies. RK4 fait avancer les deux cas. Les taux de croissance de petits modes se comparent aux taux exacts des équations linéarisées, et les impulsions auto-réplicantes à leur nombre à trois instants.

Exemple : [réaction–diffusion de Gray–Scott](Example-gray-scott-1d#French), `gray_scott_1d`.

### Écoulement en milieu poreux

**Phénomène.** L'eau circule dans un sol ou une roche à travers ses pores. Quand une couche d'argile saturée est chargée brusquement (par un bâtiment, un remblai), l'eau des pores porte d'abord la charge sous forme de **surpression interstitielle** ; cette pression se dissipe ensuite à mesure que l'eau s'évacue lentement, et l'argile se tasse. C'est la **consolidation**.

**Équation.** L'équation de Terzaghi, selon la profondeur $z$ :

```math
\frac{\partial u}{\partial t} = c_v \cdot \frac{\partial^2 u}{\partial z^2}
```

- $u$ est la surpression interstitielle, en Pa (100 kPa au départ dans l'exemple) ;
- $`c_v`$ est le **coefficient de consolidation**, en m²/s, qui combine la facilité avec laquelle l'eau traverse l'argile (sa perméabilité) et la compressibilité de l'argile sous la charge (1 m²/an dans l'exemple).

Elle découle de deux lois : la loi de Darcy, selon laquelle l'eau s'écoule dans le sens de la descente de pression à un débit fixé par la perméabilité, et la conservation de l'eau, qui relie l'eau qui quitte un volume à la compression de l'argile.

**Sous forme canonique.** Une équation de diffusion pour la pression, de flux $`F = -c_v \cdot \partial u / \partial z`$, sans source.

**Caractère numérique.** Encore de la diffusion, sur des échelles de temps longues : sur une couche de 4 m drainée sur ses deux faces, le temps caractéristique est $`H^2 / c_v`$ = 4 ans pour un chemin de drainage $H$ = 2 m, alors qu'un pas explicite sur des cellules de 4 cm devrait rester sous 7 heures environ.

**Avec oxiflow.** Le modèle est une seule valeur de contexte, le laplacien de la pression, multiplié par $`c_v`$. Les faces drainées sont tenues à zéro par des conditions `Dirichlet`. BDF2 le fait avancer à pas d'un peu plus d'une semaine, comparé à la solution en série de Terzaghi, pour les profils de pression comme pour le degré moyen de consolidation.

Exemple : [consolidation de Terzaghi](Example-consolidation-1d#French), `consolidation_1d`.

**Sans exemple : les sols non saturés (équation de Richards).** Au-dessus de la nappe, les pores contiennent de l'eau et de l'air, et la facilité d'écoulement dépend fortement de l'humidité du sol. L'équation de Richards, $`\partial \theta / \partial t = \partial / \partial z \left(K(h) \cdot (\partial h / \partial z + 1)\right)`$, avec $\theta$ la teneur en eau, $h$ la charge de succion et $K(h)$ la conductivité, a la même forme conservative, avec une diffusivité qui dépend de la solution elle-même. On pourrait la modéliser par un `PhysicalModel` qui calcule $K$ à partir de l'état à chaque évaluation et lit le gradient de $h$ dans un calculateur ; la forte non-linéarité demande un intégrateur implicite avec la méthode de Newton. Aucun exemple de référence ne la couvre, et aucun jalon n'en porte un.

### Écoulement à surface libre (eaux peu profondes)

**Phénomène.** Dans une rivière, un chenal ou un lac, l'eau est bien moins profonde que longue. On peut alors moyenner sa hauteur et sa vitesse sur la profondeur, et décrire l'écoulement par deux champs le long du chenal : la hauteur d'eau et la vitesse moyennée sur la hauteur. Ce sont les équations en **eaux peu profondes**, ou de **Saint-Venant**. Un lahar, un écoulement d'eau chargée de débris volcaniques, suit les mêmes équations avec des termes supplémentaires pour les solides qu'il transporte.

**Équation.** Pour un chenal d'axe $x$ :

```math
\frac{\partial h}{\partial t} + \frac{\partial (h \cdot u)}{\partial x} = 0, \qquad \frac{\partial (h \cdot u)}{\partial t} + \frac{\partial}{\partial x}\left(h \cdot u^2 + \frac{g \cdot h^2}{2}\right) = -g \cdot h \cdot \frac{\partial b}{\partial x} - \frac{\tau}{\rho}
```

- $h$ est la hauteur d'eau et $u$ la vitesse moyennée sur la hauteur ; $h \cdot u$ est le débit par unité de largeur, en m²/s ;
- $g$ est l'accélération de la pesanteur (9,81 m/s²) ;
- $b$ est la cote du fond, dont la pente entraîne l'écoulement ;
- $\tau$ est le frottement du fond sur l'écoulement, $\rho$ la masse volumique de l'eau.

La première équation conserve le volume d'eau, la seconde sa quantité de mouvement (masse fois vitesse) : $h \cdot u^2$ est la quantité de mouvement transportée par l'écoulement, $g \cdot h^2/2$ la poussée de la pression hydrostatique.

**Sous forme canonique.** Ici le champ est un vecteur, $(h, h \cdot u)$, et son flux aussi, $(h \cdot u, h \cdot u^2 + g \cdot h^2/2)$, un flux par grandeur conservée. La pente du fond et le frottement sont des sources. Le modèle de lahar ajoute deux grandeurs conservées, le volume de solides et la cote du fond, que l'érosion et le dépôt font varier.

**Caractère numérique.** L'information se propage aux vitesses $u \pm \sqrt{g \cdot h}$, et le flux est non linéaire : les fronts se raidissent en **ressauts** (des sauts mobiles de la surface de l'eau). C'est le cas typique d'un schéma de volumes finis conservatif avec limiteur, dont le pas explicite est limité par la condition de Courant–Friedrichs–Lewy sur l'onde la plus rapide.

**Avec oxiflow.** Le modèle de lahar (`rsc/models/lahar_*.rs`, quatre champs conservés dans un `VectorField`) définit son propre `FluxDivergenceOperator` : un flux de Rusanov sur une reconstruction limitée par MinMod ([Intégrateurs spatiaux](Spatial-integrators#monotonie-et-théorème-de-godunov)). L'exemple de référence fait descendre un lahar dans un chenal de 4 km jusqu'à un lac de 15 m de profondeur : chenal et lac sont deux domaines sur leurs propres grilles, avancés ensemble par `MultiDomainOrchestrator` et couplés seulement par deux `CouplingOperator`, qui font passer le débit sortant du chenal par-dessus la lèvre dans le lac. Euler explicite fait avancer les deux avec un pas de 0,1 s, à un nombre de Courant voisin de 0,3. L'exemple vérifie que la masse et les solides passent d'une grille à l'autre sans perte, et que le ressaut dans le lac respecte les relations de saut de Rankine–Hugoniot, les lois de conservation écrites à travers un saut.

Exemple : [lahar dans un lac](Example-lahar-lake-wave#French), `lahar_lake_wave`.

### Diffusion magnétique résistive

**Phénomène.** Quand on établit un champ magnétique près d'un métal, il n'y entre pas d'un coup : les courants induits dans le conducteur s'opposent au changement, et le champ pénètre progressivement, d'autant plus vite que le conducteur est mauvais.

**Équation.** Pour la composante $B$ du champ parallèle à une surface plane, à la profondeur $x$ sous elle :

```math
\frac{\partial B}{\partial t} = \eta \cdot \frac{\partial^2 B}{\partial x^2}, \qquad \eta = \frac{1}{\mu_0 \cdot \sigma}
```

- $B$ est le champ magnétique, en tesla ;
- $\sigma$ est la conductivité électrique du métal, en siemens par mètre ($5{,}96 \cdot 10^7$ S/m pour le cuivre) ;
- $`\mu_0 = 4 \pi \cdot 10^{-7}`$ H/m est la perméabilité magnétique du vide, une constante ;
- $\eta$ est la **diffusivité magnétique**, en m²/s (environ $1{,}3 \cdot 10^{-2}$ m²/s pour le cuivre).

Elle se déduit des équations de Maxwell en négligeant le courant de déplacement, l'approximation habituelle dans un bon conducteur.

**Sous forme canonique.** Une équation de diffusion pour $B$, de flux $`F = -\eta \cdot \partial B / \partial x`$, sans source. Le champ pénètre jusqu'à une profondeur qui croît comme $\sqrt{\eta \cdot t}$.

**Caractère numérique.** Une diffusion raide, à forte diffusivité : avec 0,25 mm entre nœuds, un pas explicite dans le cuivre devrait rester sous $2{,}3 \cdot 10^{-6}$ s environ.

**Avec oxiflow.** Une seule valeur de contexte, le laplacien de $B$, multiplié par $\eta$ ; des conditions `Dirichlet` à la surface et à la face opposée. BDF2 à pas de $10^{-5}$ s, quatre fois la limite explicite, comparé à la solution exacte pour un conducteur épais et à la loi d'échelle de la profondeur de pénétration.

Exemple : [diffusion magnétique](Example-magnetic-diffusion-1d#French), `magnetic_diffusion_1d`.

### Équation de Burgers visqueuse

**Phénomène.** L'équation de Burgers est un modèle de mécanique des fluides sans matériau particulier derrière : une vitesse qui se transporte elle-même, de sorte que les zones rapides rattrapent les lentes et que les fronts se raidissent, et une viscosité qui les adoucit. Elle sert à éprouver les schémas sur la concurrence entre raidissement et diffusion, et ici à étudier une **couche limite**, la mince région près d'une paroi où la vitesse tombe à zéro.

**Équation.** Sous forme adimensionnée :

```math
\frac{\partial u}{\partial t} + u \cdot \frac{\partial u}{\partial x} = \nu \cdot \frac{\partial^2 u}{\partial x^2}
```

- $u$ est la vitesse, en unités de la vitesse d'arrivée ;
- $\nu$ est la viscosité, l'inverse du **nombre de Reynolds** $\text{Re}$, qui compare le transport par l'écoulement à l'adoucissement par la viscosité.

**Sous forme canonique.** Puisque $u \cdot \partial u / \partial x = \partial (u^2/2) / \partial x$, le flux est $`F = u^2/2 - \nu \cdot \partial u / \partial x`$, sans source.

**Caractère numérique.** Une advection non linéaire qui forme des fronts d'épaisseur voisine de $\nu$, et une diffusion d'autant plus raide que la grille est affinée pour les résoudre.

**Avec oxiflow.** Le modèle (`rsc/models/viscous_burgers.rs`) utilise la forme advective et lit le gradient centré et le laplacien de $u$ dans deux calculateurs. Un choc visqueux arrive sur une paroi où des conditions `Dirichlet` tiennent la vitesse à zéro, et se relaxe en une couche limite stationnaire ; RK4 le fait avancer, et la couche se compare à son profil exact pour trois nombres de Reynolds.

Exemple : [couche limite de Burgers](Example-burgers-boundary-layer#French), `burgers_boundary_layer`.

### Transport électrochimique (sans exemple)

**Phénomène.** Dans un électrolyte (une batterie, une cellule électrochimique, une membrane biologique), les ions dissous se déplacent par diffusion et sont en outre poussés par le champ électrique, les ions positifs dans un sens, les négatifs dans l'autre.

**Équation.** L'équation de Nernst–Planck donne le flux de chaque ion $i$ :

```math
\frac{\partial c_i}{\partial t} + \nabla \cdot F_i = S_i, \qquad F_i = -D_i \cdot \nabla c_i - \frac{z_i \cdot D_i \cdot \mathcal{F}}{R \cdot T} \cdot c_i \cdot \nabla \phi
```

- $`c_i`$ est la concentration de l'ion $i$ et $`D_i`$ sa diffusivité ;
- $`z_i`$ est son nombre de charge (+1, −2…) ;
- $\phi$ est le potentiel électrique, en volts ; $-\nabla \phi$ est le champ électrique ;
- $\mathcal{F}$ est la constante de Faraday, $R$ la constante des gaz parfaits et $T$ la température : $`\mathcal{F} / (R \cdot T)`$ convertit un potentiel en poussée sur une charge.

Le potentiel dépend lui-même des charges : soit par l'équation de Poisson, soit, loin des électrodes, par la condition que la solution reste électriquement neutre.

**Comment on pourrait le modéliser.** Les concentrations formeraient un `VectorField`, une colonne par ion, chacune avec un flux sous forme canonique. La difficulté est le potentiel : il n'avance pas dans le temps, il se recalcule à partir des concentrations à chaque évaluation, en résolvant une équation en espace. Un calculateur de contexte pourrait le fournir au modèle, comme il fournit aujourd'hui un gradient. Aucun exemple de référence ne couvre ce domaine, et aucun jalon n'en porte un.

---

## Systèmes du second ordre en temps

**Le problème.** Les vibrations et les ondes font intervenir une **accélération**, la dérivée seconde en temps. Une corde vibrante obéit à l'équation des ondes, $`\partial^2 u / \partial t^2 = c^2 \cdot \partial^2 u / \partial x^2`$, avec $u$ le déplacement de la corde et $c$ la vitesse des ondes le long de celle-ci. Une structure discrétisée obéit à $`M \cdot \ddot{u} + C \cdot \dot{u} + K \cdot u = f`$, où un point désigne une dérivée en temps ($\dot{u}$ est la vitesse, $\ddot{u}$ l'accélération), $M$ porte les masses, $C$ l'amortissement, $K$ les raideurs et $f$ les forces appliquées.

**La réduction d'ordre.** Les intégrateurs d'oxiflow font avancer des équations du premier ordre. Une équation du second ordre devient deux équations du premier ordre en prenant la vitesse $w = \partial u / \partial t$ comme second champ :

```math
\frac{\partial u}{\partial t} = w, \qquad \frac{\partial w}{\partial t} = c^2 \cdot \frac{\partial^2 u}{\partial x^2}
```

L'état devient un `VectorField` à deux colonnes, le déplacement et la vitesse, et chaque intégrateur s'applique sans changement ([DD-030](https://github.com/biface/oxiflow/issues/81)). Le prix est un état deux fois plus grand.

**D'autres méthodes, absentes d'oxiflow.** Le calcul des structures travaille d'ordinaire directement sur la forme du second ordre : la méthode de Newmark et sa variante de Hilber–Hughes–Taylor, réglées pour amortir les hautes fréquences parasites. Les méthodes de Runge–Kutta–Nyström exploitent la structure du second ordre pour économiser des évaluations. Les méthodes symplectiques (Störmer–Verlet) conservent l'énergie d'un système non amorti sur des temps très longs. Une famille de Runge–Kutta–Nyström dédiée a été étudiée et non retenue, la réduction d'ordre couvrant tous les cas visés ; aucune de ces méthodes n'est portée par un jalon.

**Ce que l'intégrateur fait à l'énergie.** Sans amortissement, une vibration garde son amplitude indéfiniment. Un système réduit, avancé numériquement, ne la garde pas forcément. Pour un oscillateur de pulsation $\omega = 1$ et un pas $\Delta t = 0{,}1$, une période prend environ 63 pas, et après une période l'amplitude a été multipliée par :

| Intégrateur | Facteur par pas | Après une période |
|---|---|---|
| Euler explicite | 1,0050 | 1,37 : croît, instable |
| Euler implicite | 0,9950 | 0,73 : fortement amortie |
| Crank–Nicolson | 1 | 1 : conservée |
| RK4 | $1 - 7 \cdot 10^{-9}$ | $1 - 4 \cdot 10^{-7}$ : presque conservée |

Pour une vibration, le choix de l'intégrateur est donc un choix physique autant que numérique : Euler implicite retire une énergie que le système ne perd pas.

**Comment on pourrait modéliser une structure.** Une corde ou une barre tendue n'a besoin que de la dérivée seconde du déplacement : un modèle lirait le laplacien de la première colonne (`FDLaplacianCalculator` avec `with_component`) et renverrait la colonne des vitesses et l'accélération. Aucun exemple de référence ne la couvre, et aucun jalon n'en porte un.

---

## Stabilité numérique

Un intégrateur explicite n'est stable que si son pas est plus court que le processus le plus rapide que contiennent les équations. Trois limites reviennent d'un domaine à l'autre ; pour Euler explicite, avec un laplacien centré :

| Processus | Limite sur le pas | Origine |
|---|---|---|
| Advection à la vitesse $v$ | $`\Delta t \le \Delta x / \lvert v \rvert`$ | la condition de Courant–Friedrichs–Lewy : une onde ne doit pas traverser plus d'une cellule par pas |
| Diffusion de diffusivité $D$ | $`\Delta t \le \Delta x^2 / (2 \cdot D)`$ | le mode diffusif le plus rapide, qui diminue avec le carré de l'espacement |
| Réaction de vitesse $k$ | $`\Delta t \le 2 / k`$ | pour $du/dt = -k \cdot u$, un pas multiplie $u$ par $1 - k \cdot \Delta t$, qui doit rester entre −1 et 1 |

Les autres méthodes explicites changent les constantes, pas la forme : RK4 admet environ 1,4 fois la limite diffusive d'Euler explicite, ce qui explique que l'exemple de Burgers garde $`\nu \cdot \Delta t / \Delta x^2`$ à 0,6 au plus. Les intégrateurs implicites lèvent ces limites pour la stabilité, et le pas se choisit alors pour la précision ([Intégration temporelle](Temporal-integration#French)).

Dans les exemples de référence :

| Exemple | Processus le plus rapide | Limite explicite | Pas utilisé | Intégrateur |
|---|---|---|---|---|
| Chromatographie | advection, 0,65 mm/s au plus, $\Delta z$ = 0,625 mm | environ 1 s | 0,5 s | RK4 |
| Thermique, barre d'acier | diffusion, $\Delta x$ = 1 mm | 0,036 s | 0,5 s et 50 s | Crank–Nicolson, BDF2, Euler implicite |
| Consolidation | diffusion, $\Delta z$ = 4 cm | environ 7 heures | environ 7 jours | BDF2 |
| Diffusion magnétique, cuivre | diffusion, $\Delta x$ = 0,25 mm | $2{,}3 \cdot 10^{-6}$ s | $10^{-5}$ s | BDF2 |
| Lahar et lac | ondes à $u + \sqrt{g \cdot h}$, $\Delta x$ = 5 m | environ 0,3 s | 0,1 s | Euler explicite |

Les exemples diffusifs utilisent des intégrateurs implicites, avec des pas de quatre à plus de mille fois la limite explicite ; les exemples de transport utilisent des intégrateurs explicites en deçà.

---

## Pour aller plus loin

- [Intégration et solveurs numériques](Numerical-integrators#French) — la méthode des lignes
- [Intégrateurs spatiaux](Spatial-integrators#French) — comment $\nabla \cdot F$ est discrétisé
- [Intégration temporelle](Temporal-integration#French) — stabilité, raideur et choix de l'intégrateur
- [Conditions aux limites](Boundary-conditions#French) — fermer chaque problème à ses bords
