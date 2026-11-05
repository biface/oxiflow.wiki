<a name="English"></a>
# Context calculators

🇬🇧 English | [🇫🇷 Français](#French)

A physical model computes the time derivative of its state, but the state alone is rarely enough: the model also reads the time, a feed that varies during the run, a coefficient that varies along the domain, or a quantity derived from the state such as a gradient or an integral. This page explains how oxiflow supplies those values. It starts with the problem and the mathematics behind the built-in calculators (sampling, interpolation, quadrature), says why oxiflow makes these choices and what the other options are, then describes how the calculators are organised and used. The last section covers the prescribed initial state, the other way of giving a model something it does not compute itself.

- [The subject: what a model needs besides its state](#the-subject-what-a-model-needs-besides-its-state)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Prescribed initial state](#prescribed-initial-state)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: what a model needs besides its state

Take the heat equation in a bar whose conductivity varies along its length and which is heated by a source that fades with time. To compute the rate of change of the temperature, the model needs, at every node of the mesh:

1. the **temperature**, its own state;
2. the **conductivity** $\lambda(x)$, a coefficient that depends on the position;
3. the **source** $s(x, t)$, which depends on the position and on the time;
4. the **second derivative** of the temperature, a quantity computed from the state by a spatial scheme.

Only the first one is the model's state. The others are **context**: values the model reads but does not own. oxiflow separates the two. A model *declares* the context variables it needs; the solver configuration *provides* them through **context calculators**, one calculator per variable. This follows the separation between WHAT and HOW described in [Architecture](Architecture#English): the model states the physics, the configuration decides how each quantity is obtained.

Two other designs were possible, and both were set aside.

- **The model computes its own context.** The model would hold the conductivity function, the source data and a finite-difference stencil. It works for one model, but the same code is then written again in every model that needs a coefficient or a derivative, and the model becomes tied to the mesh and to the spatial scheme. Changing the scheme, or reading the source from a file instead of a formula, would mean changing the physics.
- **A global store of parameters.** Every value would be written into one shared table that every model reads. Nothing would say who needs what: the solver could not check, before the run, that every needed value has a provider, nor order the calculations when one value is computed from another.

With calculators, each need is declared, each provider is named, and the solver can check the whole chain before the first step.

---

## Mathematical formulation

### Coefficients sampled on the nodes

A mesh replaces the domain by a finite set of nodes $`x_0, x_1, \dots, x_{n-1}`$, where $n$ is the number of nodes. A coefficient given as a function of the position, $c(x)$, is represented by its values at the nodes:

```math
c_i = c(x_i), \qquad i = 0, 1, \dots, n - 1
```

Here $`c_i`$ is the value stored for node $i$. A coefficient that also depends on the time, $c(x, t)$, is sampled the same way at the time $t$ of each evaluation:

```math
c_i(t) = c(x_i, t)
```

These $n$ values form a **field**: one number per node, laid out like the state itself, so that the model reads the coefficient at node $i$ next to the state at node $i$.

**Why nodal values.** The finite-difference schemes of oxiflow work on nodal values, so a coefficient sampled at the same points needs no conversion. Two other representations exist. A **cell average**, the mean of $c$ over the small volume around a node, is what finite volumes manipulate; for a smooth coefficient it differs from the nodal value by a term proportional to the square of the cell size, so the nodal value is a second-order approximation of it. A **projection onto basis functions**, the form a finite-element method uses, writes $c$ as a sum of known functions; the finite-element path brings basis functions at [v0.12.0](https://github.com/biface/oxiflow/milestone/27) [J12]. A coefficient that jumps, such as a conductivity that changes from one layer to the next, is sampled as it is: the node on each side takes the value of its own layer, and how two neighbouring values are averaged at a face (arithmetic mean, or harmonic mean for a conductivity) is left to the model that reads the field.

### Interpolating a tabulated series

Measured data often come as a table: a feed concentration recorded at a few instants, an inlet temperature read every minute. The table is a list of $m + 1$ pairs $`(t_k, f_k)`$, where $`t_k`$ is the time of point $k$ and $`f_k`$ the recorded value, with strictly increasing times:

```math
t_0 < t_1 < \dots < t_m
```

The solver asks for the value at any time $t$, usually not one of the $`t_k`$. Between two consecutive points, **piecewise linear interpolation** joins them by a straight line:

```math
f(t) = f_k + (f_{k+1} - f_k) \cdot \frac{t - t_k}{t_{k+1} - t_k}, \qquad t_k \leq t \leq t_{k+1}
```

The fraction $`(t - t_k)/(t_{k+1} - t_k)`$ runs from 0 at $`t_k`$ to 1 at $`t_{k+1}`$: it says how far $t$ lies between the two points. When the data sample a smooth function $g$, the error of the interpolation on the interval $k$, of length $`h_k = t_{k+1} - t_k`$, is bounded by

```math
\left| g(t) - f(t) \right| \leq \frac{h_k^2}{8} \cdot \max \left| g'' \right|
```

where $g''$ is the second derivative of $g$ on that interval, its curvature. Halving the spacing of the data divides the error by four: the interpolation is second order. Linear interpolation also never leaves the range of its two neighbouring values, so a concentration recorded as positive stays positive.

Outside the recorded range, the value is **held** at the nearest end:

```math
f(t) =
\left\{
\begin{aligned}
& f_0 && \text{if } t \leq t_0 \\
& f_k + (f_{k+1} - f_k) \cdot \frac{t - t_k}{t_{k+1} - t_k} && \text{if } t_k \leq t \leq t_{k+1} \\
& f_m && \text{if } t \geq t_m
\end{aligned}
\right.
```

**Why these choices, and the other options.** Linear interpolation is the simplest rule that is continuous, exact at the data points and bounded by its neighbours. Other rules exist:

- **piecewise constant** (each value held until the next point): simpler still, but it jumps, and a jump in a feed is a shock the solver then has to resolve;
- **cubic splines**: a smooth curve, fourth order on smooth data, but it can overshoot between points, which produces negative concentrations near a sharp front;
- **monotone cubic interpolation**: smooth without overshoot, at the cost of a more involved construction.

Outside the range, the alternatives are **linear extrapolation**, which prolongs the last slope and can drive a value without limit, or an **error**, which would stop a run whose end time lies just past the last record. Holding the end value keeps the data bounded and matches the usual meaning of a record: the feed stays at its last known value. None of the other rules is implemented; they will be added to oxiflow if a development needs them.

### Integrating over the domain

A model may need a global quantity: the total mass in a column, the mean temperature of a bar. For a field $u$ known at the nodes, the integral over the domain is approximated by the **trapezoidal rule**: between two consecutive nodes, $u$ is replaced by the straight line through its two values, and the areas of the trapezoids are added:

```math
I = \int_{x_0}^{x_{n-1}} u(x) \, dx \approx \sum_{i=0}^{n-2} \frac{u_i + u_{i+1}}{2} \cdot \Delta x_i
```

Here $`u_i`$ is the value at node $i$ and $`\Delta x_i = x_{i+1} - x_i`$ the length of the interval between nodes $i$ and $i + 1$. The spacing may vary from one interval to the next. On each interval the error is

```math
-\frac{\Delta x_i^3}{12} \cdot u''(\xi_i)
```

for some point $`\xi_i`$ of the interval, $u''$ being the curvature of $u$: the rule is exact for a field that varies linearly, and second order in the spacing.

**Why the trapezoidal rule, and the other options.** It uses only the values the solver has, the nodal values, and its weights $`\Delta x_i / 2`$ are positive: the integral of a field that is positive everywhere is positive. It integrates exactly the piecewise linear field that the interpolation above would draw through the nodes. Other rules exist:

- **Simpson's rule** fits a parabola through three nodes and is fourth order, but it needs the intervals in pairs (of equal length in its simple form), and on a field with a sharp front the parabola can dip below zero;
- **Gauss quadrature** places its evaluation points inside each interval, where the field is not known on a finite-difference mesh; it needs the field written on basis functions, which is what a finite-element method provides. Quadrature comes with the finite-element assembly at [v0.12.0](https://github.com/biface/oxiflow/milestone/27) [J12].

Simpson's rule is not implemented; it will be added to oxiflow if a development needs it.

### Derivatives

The gradient $\partial u / \partial x$ and the second derivative $\partial^2 u / \partial x^2$ of the state are context too: a model that needs them declares them, and a finite-difference calculator provides them. Their stencils, their order and the uniform-mesh guard are described in [Spatial integrators](Spatial-integrators#English); this page only places them among the other calculators.

---

## How oxiflow organises it

A model, a boundary condition and a coupling operator all implement `RequiresContext`, which declares what they read:

| Method | Meaning | Default |
|---|---|---|
| `required_variables()` | the variables the component cannot do without | none, to write explicitly |
| `optional_variables()` | variables used when present | empty |
| `depends_on()` | for a calculator: the variables it reads, so it must run after their providers | empty |
| `priority()` | order among calculators with no dependency between them, lower first | 100 |

A calculator implements `ContextCalculator` (on top of `RequiresContext`): `provides()` names the one variable it computes, `compute()` computes it from the current state and the context already filled in ([DD-020](https://github.com/biface/oxiflow/issues/57)). A variable is a `ContextVariable`:

| Variant | Holds | Typical provider |
|---|---|---|
| `Time`, `TimeStep` | the current time and step, as scalars | the solver itself |
| `SpatialGradient { dimension, component }` | a gradient field along one direction, of one component for a multi-field state | `FDGradientCalculator` |
| `External { name }` | any named value: a scalar (a feed, an integral) or a field (a Laplacian) | `ExternalTabulated`, `TrapezoidalIntegral`, `FDLaplacianCalculator`, user calculators |
| `Coefficient { name }` | a coefficient field c(x) or c(x, t) | `CoefficientField` |

`Coefficient` and `External` are distinct even with the same name, so a coefficient never hides an external value. The model reads the values through `ComputeContext`: typed accessors (`time()`, `time_step()`, `scalar()`, `gradient()`, `external()`) return an error if the variable is absent, and `try_get()` returns `None` instead, for an optional variable.

Calculators belong to `SolverConfiguration`, on the HOW side, and are registered with `with_calculator`. Before the first step, the solver gathers the requirements of every model, boundary condition and coupling of the scenario and checks that each one has a calculator; a missing one stops the run with `MissingCalculator` before anything is computed. It then orders the calculators, by priority or, as soon as one of them declares `depends_on()`, by a topological sort; that ordering is described in [Architecture](Architecture#calculator-chain-ordering).

The chain runs at **every evaluation of the time derivative**: at every stage of a Runge–Kutta step, and at every evaluation of a Newton iteration or of a finite-difference Jacobian. `Time` and `TimeStep` are placed in the context by the solver itself before the chain runs. Each value is handed to the context as a shared allocation (`compute_shared`, [DT-068](https://github.com/biface/oxiflow/issues/195)): a calculator that keeps its value between evaluations hands over the same field instead of a copy.

```mermaid
sequenceDiagram
    participant S as Solver
    participant CTX as ComputeContext
    participant C as Calculators (ordered)
    participant M as PhysicalModel
    Note over S: before the first step: requirements checked, chain ordered
    loop each evaluation of du/dt
        S->>CTX: new(t, dt)
        loop each calculator
            S->>C: compute_shared(u, ctx)
            C-->>CTX: value for provides()
        end
        S->>M: compute_physics(u, ctx)
        M-->>S: du/dt
    end
```

![Coefficient sampled on the nodes, tabulated series and trapezoidal rule](context-calculators.svg)

---

## How oxiflow solves it

### The built-in calculators

| Calculator | Provides | Value | Priority | Mesh | Parallel dispatch |
|---|---|---|---:|---|---|
| `TimeCalculator` | `Time` | scalar | 0 | — | — |
| `TimeStepCalculator` | `TimeStep` | scalar | 0 | — | — |
| `FDGradientCalculator` | `SpatialGradient` | field | 10 | 1D uniform | above 49,999 nodes |
| `FDLaplacianCalculator` | `External { name }` | field | 10 | 1D uniform | above 49,999 nodes |
| `ExternalTabulated` | `External { name }` | scalar | 50 | — | — |
| `CoefficientField` | `Coefficient { name }` | field | 50 | any | above 100,000 nodes |
| `TrapezoidalIntegral` | `External { name }` | scalar | 100 | 1D | — |

The parallel thresholds apply with the `parallel` feature; they are starting points, to be measured on the target machine with the charts of [Dispatch abaques](Dispatch-abaques#English).

### Time and time step

The solver puts the time and the step into the context before the chain runs, so a model that reads `Time` needs no calculator. `TimeCalculator` and `TimeStepCalculator` exist so that a chain, or a model, can be tested on its own, outside a solver.

### `CoefficientField`

`CoefficientField` evaluates a user function on the coordinates of every node and publishes the field under `Coefficient { name }` ([DD-066](https://github.com/biface/oxiflow/issues/181), [#182](https://github.com/biface/oxiflow/issues/182)):

```rust
// c(x): porosity varying along a column, evaluated once
let porosity = CoefficientField::of_x(Arc::clone(&mesh), "porosity", |x| 0.4 + 0.1 * x[0])?;
// c(x, t): a source fading in time, evaluated at the time of each evaluation
let source = CoefficientField::of_x_t(mesh, "source", |x, t| x[0] * (-t).exp());
```

- **Coordinates.** The function receives the coordinates of a node as a slice whose length is the dimension of the mesh, so a coefficient written for a 1D grid keeps its meaning when the mesh gains dimensions. Any mesh is accepted.
- **When it is evaluated.** c(x) is evaluated once, at construction, and every evaluation hands over the same field. c(x, t) keeps its last time and field: the stages of a step at one time, or the evaluations of a dense Jacobian, share one computation ([DT-068](https://github.com/biface/oxiflow/issues/195)).
- **Pure function.** The result must depend only on the arguments: nodes may be evaluated in parallel and in any order, and values are reused between evaluations at the same time.
- **Non-finite values.** A NaN or an infinity is an error naming the first node concerned, its coordinates and, for c(x, t), the time: at construction for c(x), at evaluation for c(x, t).
- **State.** The calculator checks that the state is a field with one row per node, scalar or vector.
- **Parallel dispatch.** With the `parallel` feature, the nodes of c(x, t) are evaluated in parallel above 100,000 nodes by default, set per calculator with `with_parallel_threshold`; one node costs one call of the user function, so the crossover moves with that function ([Dispatch abaques](Dispatch-abaques#coefficient-field)). The sequential and parallel fields are identical bit for bit.
- **GPU.** `GPU-READY: no` for the source, since a user closure does not translate into a shader; the output is a contiguous field, computed on the CPU and handed over like any other value (see [Optimisation invariants](Architecture#optimisation-invariants)).

The model reads the field with `ctx.external(ContextVariable::Coefficient { name: "porosity".into() })` and indexes the node it needs.

### `ExternalTabulated`

`ExternalTabulated` provides a scalar function of time from a table of `(t, value)` pairs, interpolated at the time of each evaluation:

```rust
let feed = ExternalTabulated::new(
    ContextVariable::External { name: "feed".into() },
    vec![(0.0, 0.0), (60.0, 0.1), (600.0, 0.1), (660.0, 0.0)],
    Interpolation::Linear,
)?;
```

- **Validation.** At least two points, times strictly increasing; otherwise construction fails with `ExternalData`.
- **Interpolation.** `Interpolation::Linear`, held at the end values outside the range, as in the formulation above.
- **From a file.** With the `hdf5` feature, `ExternalTabulated::from_hdf5(path, variable, interpolation)` reads the group named after the variable (which must be an `External`), with two one-dimensional `f64` datasets `t` and `value` of equal length ([DT-027](https://github.com/biface/oxiflow/issues/75), [#105](https://github.com/biface/oxiflow/issues/105)). The loaded data go through the same validation.
- **Same series elsewhere.** A Dirichlet boundary value described in a configuration file as a tabulated series (`TimeFunctionSpec::Tabulated`, [#108](https://github.com/biface/oxiflow/issues/108)) uses the same validation and interpolation.

### `TrapezoidalIntegral`

`TrapezoidalIntegral::new(mesh, variable)` computes the integral of a scalar field over the domain with the trapezoidal rule and publishes it as a scalar under the chosen `External` name, typically `"total_mass"`. The interval lengths are read from the mesh coordinates, so a non-uniform 1D mesh is integrated correctly; meshes of higher dimension are refused until the nD meshes of [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].

### Writing a calculator

A calculator is a type that implements both traits. This one divides the total mass by its initial value, and therefore runs after the `TrapezoidalIntegral` that provides `"total_mass"`:

```rust
#[derive(Debug)]
struct MassRatio {
    initial_mass: f64,
}

impl RequiresContext for MassRatio {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![]
    }
    fn depends_on(&self) -> Vec<ContextVariable> {
        vec![ContextVariable::External { name: "total_mass".into() }]
    }
}

impl ContextCalculator for MassRatio {
    fn provides(&self) -> ContextVariable {
        ContextVariable::External { name: "mass_ratio".into() }
    }
    fn compute(&self, _state: &ContextValue, ctx: &ComputeContext)
        -> Result<ContextValue, OxiflowError>
    {
        let mass = ctx.scalar(ContextVariable::External { name: "total_mass".into() })?;
        Ok(ContextValue::Scalar(mass / self.initial_mass))
    }
    fn name(&self) -> &str {
        "mass_ratio"
    }
}
```

The contract: `provides()` returns the same variable at every call; `compute()` does not modify the context, the solver inserts the result; the variables listed in `depends_on()` are in the context when `compute()` runs. A calculator that keeps its value between evaluations can override `compute_shared()` to hand over that value without a copy, as `CoefficientField` does.

### Errors

| Situation | Error |
|---|---|
| a required variable has no calculator | `MissingCalculator`, before the first step |
| calculators that depend on each other in a cycle | `CircularDependency`, naming the variable |
| a typed accessor reads an absent variable | `MissingCalculator` (`try_get()` returns `None`) |
| `CoefficientField`: non-finite value | `ExternalData`, with the node, its coordinates and, for c(x, t), the time |
| `CoefficientField`: state that is not a field / with another node count | `TypeMismatch` / `PreconditionFailed` |
| `ExternalTabulated`: fewer than two points, times not strictly increasing | `ExternalData` |
| `ExternalTabulated::from_hdf5`: variable that is not `External` | `ExternalData` |
| `ExternalTabulated::from_hdf5`: file, group or dataset unreadable, `t` and `value` of different lengths | `Persistence` |
| `TrapezoidalIntegral`: mesh that is not 1D, fewer than two nodes / state that is not a scalar field | `PreconditionFailed` / `TypeMismatch` |
| finite-difference calculators | see [Spatial integrators](Spatial-integrators#errors) |

---

## Prescribed initial state

A model's initial condition is fixed by the model itself, through `PhysicalModel::initial_state`. Two situations need another starting point without changing the model:

1. **resuming a run** from a saved state: the caller rebuilds the scenario and gives the saved state back as the initial condition ([DT-025](https://github.com/biface/oxiflow/issues/66));
2. **starting from a state computed elsewhere**: a developed flow, a perturbed equilibrium, the end state of another run.

`PrescribedInitialState` wraps any model with a given state:

```rust
let model = PrescribedInitialState::new(Box::new(my_model), state);
let scenario = Scenario::single(Box::new(model), Box::new(mesh)).with_t_start(t0);
```

The wrapper changes the initial condition and nothing else. Every other method is delegated to the wrapped model: its context requirements, its priority, its physics, its name (so the result keeps the model's name) and its wave speed (so the advective stability check of the explicit integrators still applies). The prescribed state is checked against the mesh by `Scenario::validate`, which the solver and the multi-domain orchestrator call before the first step: a state whose number of rows differs from the number of nodes is refused with `InvalidDomain`. A caller that drives `SteppableSolver::step` in its own loop calls `validate` itself.

What a resumed run reproduces, compared with an uninterrupted one (one-step integrators only, times equal to rounding), is described in [Temporal integration](Temporal-integration#resuming-a-run).

---

## Limits

- **One chain for all domains.** In a multi-domain run, the orchestrator builds one calculator chain from the needs of every domain; a calculator holds one mesh, so domains on different meshes cannot each have their own coefficient or derivative of the same name. Per-domain calculators come with [#210](https://github.com/biface/oxiflow/issues/210), at [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].
- **1D for the derivatives and the integral.** `FDGradientCalculator`, `FDLaplacianCalculator` and `TrapezoidalIntegral` work on 1D meshes; their nD versions come with the nD meshes ([DD-051](https://github.com/biface/oxiflow/issues/152), [v0.11.5](https://github.com/biface/oxiflow/milestone/36) [J11]). `CoefficientField` already accepts any mesh.
- **Fixed meshes.** The cached field of c(x) and the last field of c(x, t) assume that the mesh does not change after construction; invalidation on a moving or adapted mesh is to be designed between v0.11.0 and v0.20.0 ([DD-066](https://github.com/biface/oxiflow/issues/181)).
- **Tabulated data are functions of time only.** A field tabulated in space and time is written as a `CoefficientField` whose function reads the table.

## Where to go next

- [Spatial integrators](Spatial-integrators#English) — the finite-difference calculators and the flux schemes
- [Architecture](Architecture#calculator-chain-ordering) — how the chain is ordered
- [Temporal integration](Temporal-integration#resuming-a-run) — snapshots and resumed runs
- [Dispatch abaques](Dispatch-abaques#English) — when the parallel loops of the calculators pay off
- [Physical equations](Physical-equations#English) — the canonical form the models implement

---

<a name="French"></a>
# Calculateurs de contexte

[🇬🇧 English](#English) | 🇫🇷 Français

Un modèle physique calcule la dérivée en temps de son état, mais l'état seul suffit rarement : le modèle lit aussi l'instant, une alimentation qui varie au cours du calcul, un coefficient qui varie le long du domaine, ou une grandeur tirée de l'état comme un gradient ou une intégrale. Cette page explique comment oxiflow fournit ces valeurs. Elle part du problème et des mathématiques des calculateurs fournis (échantillonnage, interpolation, quadrature), dit pourquoi oxiflow fait ces choix et quelles sont les autres options, puis décrit comment les calculateurs sont organisés et utilisés. La dernière section traite de l'état initial imposé, l'autre façon de donner à un modèle ce qu'il ne calcule pas lui-même.

- [Le sujet : ce dont un modèle a besoin en plus de son état](#le-sujet--ce-dont-un-modèle-a-besoin-en-plus-de-son-état)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [État initial imposé](#état-initial-imposé)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : ce dont un modèle a besoin en plus de son état

Prenons l'équation de la chaleur dans une barre dont la conductivité varie sur sa longueur et qui est chauffée par une source qui s'éteint avec le temps. Pour calculer la vitesse de variation de la température, le modèle a besoin, en chaque nœud du maillage :

1. de la **température**, son propre état ;
2. de la **conductivité** $\lambda(x)$, un coefficient qui dépend de la position ;
3. de la **source** $s(x, t)$, qui dépend de la position et du temps ;
4. de la **dérivée seconde** de la température, une grandeur calculée à partir de l'état par un schéma spatial.

Seule la première est l'état du modèle. Les autres sont du **contexte** : des valeurs que le modèle lit sans les posséder. oxiflow sépare les deux. Un modèle *déclare* les variables de contexte dont il a besoin ; la configuration du solveur les *fournit* par des **calculateurs de contexte**, un calculateur par variable. C'est la séparation entre WHAT et HOW décrite dans [Architecture](Architecture#French) : le modèle énonce la physique, la configuration décide comment chaque grandeur est obtenue.

Deux autres conceptions étaient possibles, et toutes deux ont été écartées.

- **Le modèle calcule son propre contexte.** Le modèle porterait la fonction de conductivité, les données de la source et un stencil de différences finies. Cela marche pour un modèle, mais le même code est alors réécrit dans chaque modèle qui a besoin d'un coefficient ou d'une dérivée, et le modèle se retrouve lié au maillage et au schéma spatial. Changer de schéma, ou lire la source dans un fichier plutôt que dans une formule, obligerait à modifier la physique.
- **Un magasin global de paramètres.** Chaque valeur serait écrite dans une table commune que tous les modèles lisent. Rien ne dirait qui a besoin de quoi : le solveur ne pourrait ni vérifier, avant le calcul, que chaque valeur nécessaire a un fournisseur, ni ordonner les calculs quand une valeur se calcule à partir d'une autre.

Avec les calculateurs, chaque besoin est déclaré, chaque fournisseur est nommé, et le solveur peut contrôler toute la chaîne avant le premier pas.

---

## Formulation mathématique

### Coefficients échantillonnés aux nœuds

Un maillage remplace le domaine par un ensemble fini de nœuds $`x_0, x_1, \dots, x_{n-1}`$, où $n$ est le nombre de nœuds. Un coefficient donné comme fonction de la position, $c(x)$, est représenté par ses valeurs aux nœuds :

```math
c_i = c(x_i), \qquad i = 0, 1, \dots, n - 1
```

Ici $`c_i`$ est la valeur conservée pour le nœud $i$. Un coefficient qui dépend aussi du temps, $c(x, t)$, est échantillonné de la même façon à l'instant $t$ de chaque évaluation :

```math
c_i(t) = c(x_i, t)
```

Ces $n$ valeurs forment un **champ** : un nombre par nœud, rangé comme l'état lui-même, si bien que le modèle lit le coefficient au nœud $i$ à côté de l'état au nœud $i$.

**Pourquoi des valeurs nodales.** Les schémas aux différences finies d'oxiflow travaillent sur des valeurs nodales : un coefficient échantillonné aux mêmes points n'a besoin d'aucune conversion. Deux autres représentations existent. Une **moyenne par cellule**, la moyenne de $c$ sur le petit volume autour d'un nœud, est ce que manipulent les volumes finis ; pour un coefficient régulier, elle diffère de la valeur nodale d'un terme proportionnel au carré de la taille de cellule, si bien que la valeur nodale en est une approximation d'ordre deux. Une **projection sur des fonctions de base**, la forme qu'utilise une méthode d'éléments finis, écrit $c$ comme une somme de fonctions connues ; la voie des éléments finis apporte les fonctions de base à [v0.12.0](https://github.com/biface/oxiflow/milestone/27) [J12]. Un coefficient qui saute, comme une conductivité qui change d'une couche à l'autre, est échantillonné tel quel : le nœud de chaque côté prend la valeur de sa propre couche, et la façon de moyenner deux valeurs voisines sur une face (moyenne arithmétique, ou moyenne harmonique pour une conductivité) est laissée au modèle qui lit le champ.

### Interpoler une série tabulée

Les données mesurées arrivent souvent sous forme de table : une concentration d'alimentation relevée à quelques instants, une température d'entrée lue chaque minute. La table est une liste de $m + 1$ couples $`(t_k, f_k)`$, où $`t_k`$ est l'instant du point $k$ et $`f_k`$ la valeur relevée, avec des instants strictement croissants :

```math
t_0 < t_1 < \dots < t_m
```

Le solveur demande la valeur à un instant $t$ quelconque, en général aucun des $`t_k`$. Entre deux points consécutifs, l'**interpolation linéaire par morceaux** les relie par une droite :

```math
f(t) = f_k + (f_{k+1} - f_k) \cdot \frac{t - t_k}{t_{k+1} - t_k}, \qquad t_k \leq t \leq t_{k+1}
```

La fraction $`(t - t_k)/(t_{k+1} - t_k)`$ va de 0 en $`t_k`$ à 1 en $`t_{k+1}`$ : elle dit où se trouve $t$ entre les deux points. Quand les données échantillonnent une fonction régulière $g$, l'erreur de l'interpolation sur l'intervalle $k$, de longueur $`h_k = t_{k+1} - t_k`$, est bornée par

```math
\left| g(t) - f(t) \right| \leq \frac{h_k^2}{8} \cdot \max \left| g'' \right|
```

où $g''$ est la dérivée seconde de $g$ sur cet intervalle, sa courbure. Diviser par deux l'espacement des données divise l'erreur par quatre : l'interpolation est d'ordre deux. L'interpolation linéaire ne sort jamais de l'intervalle de ses deux valeurs voisines, si bien qu'une concentration relevée positive reste positive.

Hors de la plage relevée, la valeur est **maintenue** à celle de l'extrémité la plus proche :

```math
f(t) =
\left\{
\begin{aligned}
& f_0 && \text{si } t \leq t_0 \\
& f_k + (f_{k+1} - f_k) \cdot \frac{t - t_k}{t_{k+1} - t_k} && \text{si } t_k \leq t \leq t_{k+1} \\
& f_m && \text{si } t \geq t_m
\end{aligned}
\right.
```

**Pourquoi ces choix, et les autres options.** L'interpolation linéaire est la règle la plus simple qui soit continue, exacte aux points de données et bornée par ses voisines. D'autres règles existent :

- **constante par morceaux** (chaque valeur maintenue jusqu'au point suivant) : plus simple encore, mais elle saute, et un saut dans une alimentation est un choc que le solveur doit ensuite résoudre ;
- **splines cubiques** : une courbe lisse, d'ordre quatre sur des données régulières, mais elle peut dépasser entre les points, ce qui produit des concentrations négatives près d'un front raide ;
- **interpolation cubique monotone** : lisse sans dépassement, au prix d'une construction plus élaborée.

Hors de la plage, les alternatives sont l'**extrapolation linéaire**, qui prolonge la dernière pente et peut emporter une valeur sans limite, ou une **erreur**, qui arrêterait un calcul dont l'instant final dépasse à peine le dernier relevé. Maintenir la valeur d'extrémité garde les données bornées et correspond au sens habituel d'un relevé : l'alimentation reste à sa dernière valeur connue. Aucune des autres règles n'est implémentée ; elles seront ajoutées à oxiflow si un développement en a besoin.

### Intégrer sur le domaine

Un modèle peut avoir besoin d'une grandeur globale : la masse totale dans une colonne, la température moyenne d'une barre. Pour un champ $u$ connu aux nœuds, l'intégrale sur le domaine est approchée par la **méthode des trapèzes** : entre deux nœuds consécutifs, $u$ est remplacé par la droite qui passe par ses deux valeurs, et on additionne les aires des trapèzes :

```math
I = \int_{x_0}^{x_{n-1}} u(x) \, dx \approx \sum_{i=0}^{n-2} \frac{u_i + u_{i+1}}{2} \cdot \Delta x_i
```

Ici $`u_i`$ est la valeur au nœud $i$ et $`\Delta x_i = x_{i+1} - x_i`$ la longueur de l'intervalle entre les nœuds $i$ et $i + 1$. L'espacement peut varier d'un intervalle à l'autre. Sur chaque intervalle, l'erreur vaut

```math
-\frac{\Delta x_i^3}{12} \cdot u''(\xi_i)
```

pour un certain point $`\xi_i`$ de l'intervalle, $u''$ étant la courbure de $u$ : la méthode est exacte pour un champ qui varie linéairement, et d'ordre deux en l'espacement.

**Pourquoi les trapèzes, et les autres options.** La méthode n'utilise que les valeurs dont dispose le solveur, les valeurs nodales, et ses poids $`\Delta x_i / 2`$ sont positifs : l'intégrale d'un champ partout positif est positive. Elle intègre exactement le champ linéaire par morceaux que l'interpolation ci-dessus tracerait par les nœuds. D'autres méthodes existent :

- la **méthode de Simpson** ajuste une parabole sur trois nœuds et est d'ordre quatre, mais elle exige les intervalles par paires (de même longueur dans sa forme simple), et sur un champ à front raide la parabole peut passer sous zéro ;
- la **quadrature de Gauss** place ses points d'évaluation à l'intérieur de chaque intervalle, là où le champ n'est pas connu sur un maillage de différences finies ; elle a besoin du champ écrit sur des fonctions de base, ce que fournit une méthode d'éléments finis. La quadrature arrive avec l'assemblage des éléments finis à [v0.12.0](https://github.com/biface/oxiflow/milestone/27) [J12].

La méthode de Simpson n'est pas implémentée ; elle sera ajoutée à oxiflow si un développement en a besoin.

### Dérivées

Le gradient $\partial u / \partial x$ et la dérivée seconde $\partial^2 u / \partial x^2$ de l'état sont eux aussi du contexte : un modèle qui en a besoin les déclare, et un calculateur aux différences finies les fournit. Leurs stencils, leur ordre et la garde de maillage uniforme sont décrits dans [Intégrateurs spatiaux](Spatial-integrators#French) ; cette page les situe seulement parmi les autres calculateurs.

---

## Comment oxiflow l'organise

Un modèle, une condition aux limites et un opérateur de couplage implémentent tous `RequiresContext`, qui déclare ce qu'ils lisent :

| Méthode | Sens | Défaut |
|---|---|---|
| `required_variables()` | les variables dont le composant ne peut pas se passer | aucun, à écrire explicitement |
| `optional_variables()` | des variables utilisées si elles sont présentes | vide |
| `depends_on()` | pour un calculateur : les variables qu'il lit, d'où l'obligation de passer après leurs fournisseurs | vide |
| `priority()` | ordre entre calculateurs sans dépendance entre eux, le plus petit d'abord | 100 |

Un calculateur implémente `ContextCalculator` (en plus de `RequiresContext`) : `provides()` nomme l'unique variable qu'il calcule, `compute()` la calcule à partir de l'état courant et du contexte déjà rempli ([DD-020](https://github.com/biface/oxiflow/issues/57)). Une variable est une `ContextVariable` :

| Variante | Contient | Fournisseur habituel |
|---|---|---|
| `Time`, `TimeStep` | l'instant et le pas courants, en scalaires | le solveur lui-même |
| `SpatialGradient { dimension, component }` | un champ de gradient selon une direction, d'une composante pour un état à plusieurs champs | `FDGradientCalculator` |
| `External { name }` | toute valeur nommée : un scalaire (une alimentation, une intégrale) ou un champ (un laplacien) | `ExternalTabulated`, `TrapezoidalIntegral`, `FDLaplacianCalculator`, calculateurs de l'utilisateur |
| `Coefficient { name }` | un champ de coefficient c(x) ou c(x, t) | `CoefficientField` |

`Coefficient` et `External` sont distincts même à nom égal, si bien qu'un coefficient ne masque jamais une valeur externe. Le modèle lit les valeurs par `ComputeContext` : les accesseurs typés (`time()`, `time_step()`, `scalar()`, `gradient()`, `external()`) renvoient une erreur si la variable est absente, et `try_get()` renvoie `None` à la place, pour une variable facultative.

Les calculateurs appartiennent à `SolverConfiguration`, côté HOW, et s'y enregistrent par `with_calculator`. Avant le premier pas, le solveur rassemble les besoins de chaque modèle, condition aux limites et couplage du scénario et vérifie que chacun a un calculateur ; s'il en manque un, le calcul s'arrête sur `MissingCalculator` avant que rien ne soit calculé. Il ordonne ensuite les calculateurs, par priorité ou, dès que l'un d'eux déclare `depends_on()`, par un tri topologique ; cet ordonnancement est décrit dans [Architecture](Architecture#ordonnancement-de-la-chaîne-de-calculateurs).

La chaîne s'exécute à **chaque évaluation de la dérivée en temps** : à chaque étage d'un pas de Runge–Kutta, et à chaque évaluation d'une itération de Newton ou d'un jacobien par différences finies. `Time` et `TimeStep` sont placés dans le contexte par le solveur lui-même avant l'exécution de la chaîne. Chaque valeur est remise au contexte sous forme d'allocation partagée (`compute_shared`, [DT-068](https://github.com/biface/oxiflow/issues/195)) : un calculateur qui garde sa valeur d'une évaluation à l'autre remet le même champ au lieu d'une copie.

```mermaid
sequenceDiagram
    participant S as Solveur
    participant CTX as ComputeContext
    participant C as Calculateurs (ordonnés)
    participant M as PhysicalModel
    Note over S: avant le premier pas : besoins contrôlés, chaîne ordonnée
    loop chaque évaluation de du/dt
        S->>CTX: new(t, dt)
        loop chaque calculateur
            S->>C: compute_shared(u, ctx)
            C-->>CTX: valeur de provides()
        end
        S->>M: compute_physics(u, ctx)
        M-->>S: du/dt
    end
```

![Coefficient échantillonné aux nœuds, série tabulée et méthode des trapèzes](context-calculators.svg)

---

## Comment oxiflow le résout

### Les calculateurs fournis

| Calculateur | Fournit | Valeur | Priorité | Maillage | Dispatch parallèle |
|---|---|---|---:|---|---|
| `TimeCalculator` | `Time` | scalaire | 0 | — | — |
| `TimeStepCalculator` | `TimeStep` | scalaire | 0 | — | — |
| `FDGradientCalculator` | `SpatialGradient` | champ | 10 | 1D uniforme | au-delà de 49 999 nœuds |
| `FDLaplacianCalculator` | `External { name }` | champ | 10 | 1D uniforme | au-delà de 49 999 nœuds |
| `ExternalTabulated` | `External { name }` | scalaire | 50 | — | — |
| `CoefficientField` | `Coefficient { name }` | champ | 50 | quelconque | au-delà de 100 000 nœuds |
| `TrapezoidalIntegral` | `External { name }` | scalaire | 100 | 1D | — |

Les seuils parallèles s'appliquent avec la feature `parallel` ; ce sont des points de départ, à mesurer sur la machine cible avec les graphiques des [Abaques de dispatch](Dispatch-abaques#French).

### Instant et pas de temps

Le solveur place l'instant et le pas dans le contexte avant l'exécution de la chaîne : un modèle qui lit `Time` n'a besoin d'aucun calculateur. `TimeCalculator` et `TimeStepCalculator` existent pour qu'une chaîne, ou un modèle, puisse être testé seul, hors d'un solveur.

### `CoefficientField`

`CoefficientField` évalue une fonction de l'utilisateur sur les coordonnées de chaque nœud et publie le champ sous `Coefficient { name }` ([DD-066](https://github.com/biface/oxiflow/issues/181), [#182](https://github.com/biface/oxiflow/issues/182)) :

```rust
// c(x) : porosité variable le long d'une colonne, évaluée une fois
let porosity = CoefficientField::of_x(Arc::clone(&mesh), "porosity", |x| 0.4 + 0.1 * x[0])?;
// c(x, t) : une source qui s'éteint, évaluée à l'instant de chaque évaluation
let source = CoefficientField::of_x_t(mesh, "source", |x, t| x[0] * (-t).exp());
```

- **Coordonnées.** La fonction reçoit les coordonnées d'un nœud sous forme d'une tranche dont la longueur est la dimension du maillage : un coefficient écrit pour une grille 1D garde son sens quand le maillage gagne des dimensions. Tout maillage est accepté.
- **Moment de l'évaluation.** c(x) est évalué une fois, à la construction, et chaque évaluation remet le même champ. c(x, t) garde son dernier instant et son dernier champ : les étages d'un pas au même instant, ou les évaluations d'un jacobien dense, partagent un seul calcul ([DT-068](https://github.com/biface/oxiflow/issues/195)).
- **Fonction pure.** Le résultat ne doit dépendre que des arguments : les nœuds peuvent être évalués en parallèle et dans n'importe quel ordre, et les valeurs sont réutilisées entre évaluations au même instant.
- **Valeurs non finies.** Un NaN ou un infini est une erreur qui nomme le premier nœud concerné, ses coordonnées et, pour c(x, t), l'instant : à la construction pour c(x), à l'évaluation pour c(x, t).
- **État.** Le calculateur vérifie que l'état est un champ à une ligne par nœud, scalaire ou vectoriel.
- **Dispatch parallèle.** Avec la feature `parallel`, les nœuds de c(x, t) sont évalués en parallèle au-delà de 100 000 nœuds par défaut, réglable par calculateur avec `with_parallel_threshold` ; un nœud coûte un appel de la fonction de l'utilisateur, si bien que le point de bascule se déplace avec cette fonction ([Abaques de dispatch](Dispatch-abaques#coefficient-field-1)). Les champs séquentiel et parallèle sont identiques au bit près.
- **GPU.** `GPU-READY: no` pour la source, puisqu'une closure de l'utilisateur ne se traduit pas en shader ; la sortie est un champ contigu, calculé sur le CPU et remis comme toute autre valeur (voir [Invariants d'optimisation](Architecture#invariants-optimisation)).

Le modèle lit le champ par `ctx.external(ContextVariable::Coefficient { name: "porosity".into() })` et indexe le nœud dont il a besoin.

### `ExternalTabulated`

`ExternalTabulated` fournit une fonction scalaire du temps à partir d'une table de couples `(t, value)`, interpolée à l'instant de chaque évaluation :

```rust
let feed = ExternalTabulated::new(
    ContextVariable::External { name: "feed".into() },
    vec![(0.0, 0.0), (60.0, 0.1), (600.0, 0.1), (660.0, 0.0)],
    Interpolation::Linear,
)?;
```

- **Validation.** Au moins deux points, des instants strictement croissants ; sinon la construction échoue sur `ExternalData`.
- **Interpolation.** `Interpolation::Linear`, maintenue aux valeurs d'extrémité hors de la plage, comme dans la formulation ci-dessus.
- **Depuis un fichier.** Avec la feature `hdf5`, `ExternalTabulated::from_hdf5(path, variable, interpolation)` lit le groupe qui porte le nom de la variable (qui doit être une `External`), avec deux datasets `f64` à une dimension, `t` et `value`, de même longueur ([DT-027](https://github.com/biface/oxiflow/issues/75), [#105](https://github.com/biface/oxiflow/issues/105)). Les données chargées passent par la même validation.
- **La même série ailleurs.** Une valeur de bord de Dirichlet décrite dans un fichier de configuration comme série tabulée (`TimeFunctionSpec::Tabulated`, [#108](https://github.com/biface/oxiflow/issues/108)) utilise la même validation et la même interpolation.

### `TrapezoidalIntegral`

`TrapezoidalIntegral::new(mesh, variable)` calcule l'intégrale d'un champ scalaire sur le domaine par la méthode des trapèzes et la publie en scalaire sous le nom `External` choisi, typiquement `"total_mass"`. Les longueurs d'intervalle sont lues dans les coordonnées du maillage, si bien qu'un maillage 1D non uniforme est intégré correctement ; les maillages de dimension supérieure sont refusés jusqu'aux maillages nD de [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].

### Écrire un calculateur

Un calculateur est un type qui implémente les deux traits. Celui-ci divise la masse totale par sa valeur initiale, et passe donc après le `TrapezoidalIntegral` qui fournit `"total_mass"` :

```rust
#[derive(Debug)]
struct MassRatio {
    initial_mass: f64,
}

impl RequiresContext for MassRatio {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![]
    }
    fn depends_on(&self) -> Vec<ContextVariable> {
        vec![ContextVariable::External { name: "total_mass".into() }]
    }
}

impl ContextCalculator for MassRatio {
    fn provides(&self) -> ContextVariable {
        ContextVariable::External { name: "mass_ratio".into() }
    }
    fn compute(&self, _state: &ContextValue, ctx: &ComputeContext)
        -> Result<ContextValue, OxiflowError>
    {
        let mass = ctx.scalar(ContextVariable::External { name: "total_mass".into() })?;
        Ok(ContextValue::Scalar(mass / self.initial_mass))
    }
    fn name(&self) -> &str {
        "mass_ratio"
    }
}
```

Le contrat : `provides()` renvoie la même variable à chaque appel ; `compute()` ne modifie pas le contexte, c'est le solveur qui insère le résultat ; les variables listées par `depends_on()` sont dans le contexte quand `compute()` s'exécute. Un calculateur qui garde sa valeur d'une évaluation à l'autre peut surcharger `compute_shared()` pour remettre cette valeur sans copie, comme le fait `CoefficientField`.

### Erreurs

| Situation | Erreur |
|---|---|
| une variable requise n'a pas de calculateur | `MissingCalculator`, avant le premier pas |
| des calculateurs qui dépendent les uns des autres en cycle | `CircularDependency`, qui nomme la variable |
| un accesseur typé lit une variable absente | `MissingCalculator` (`try_get()` renvoie `None`) |
| `CoefficientField` : valeur non finie | `ExternalData`, avec le nœud, ses coordonnées et, pour c(x, t), l'instant |
| `CoefficientField` : état qui n'est pas un champ / d'un autre nombre de nœuds | `TypeMismatch` / `PreconditionFailed` |
| `ExternalTabulated` : moins de deux points, instants non strictement croissants | `ExternalData` |
| `ExternalTabulated::from_hdf5` : variable qui n'est pas une `External` | `ExternalData` |
| `ExternalTabulated::from_hdf5` : fichier, groupe ou dataset illisible, `t` et `value` de longueurs différentes | `Persistence` |
| `TrapezoidalIntegral` : maillage qui n'est pas 1D, moins de deux nœuds / état qui n'est pas un champ scalaire | `PreconditionFailed` / `TypeMismatch` |
| calculateurs aux différences finies | voir [Intégrateurs spatiaux](Spatial-integrators#erreurs) |

---

## État initial imposé

La condition initiale d'un modèle est fixée par le modèle lui-même, par `PhysicalModel::initial_state`. Deux situations demandent un autre point de départ sans changer le modèle :

1. **reprendre un calcul** à partir d'un état sauvegardé : l'appelant reconstruit le scénario et redonne l'état sauvegardé comme condition initiale ([DT-025](https://github.com/biface/oxiflow/issues/66)) ;
2. **partir d'un état calculé ailleurs** : un écoulement établi, un équilibre perturbé, l'état final d'un autre calcul.

`PrescribedInitialState` enveloppe n'importe quel modèle avec un état donné :

```rust
let model = PrescribedInitialState::new(Box::new(my_model), state);
let scenario = Scenario::single(Box::new(model), Box::new(mesh)).with_t_start(t0);
```

L'enveloppe change la condition initiale et rien d'autre. Toutes les autres méthodes sont déléguées au modèle enveloppé : ses besoins de contexte, sa priorité, sa physique, son nom (le résultat garde donc le nom du modèle) et sa vitesse d'onde (le contrôle de stabilité advective des intégrateurs explicites s'applique donc toujours). L'état imposé est contrôlé contre le maillage par `Scenario::validate`, que le solveur et l'orchestrateur multi-domaines appellent avant le premier pas : un état dont le nombre de lignes diffère du nombre de nœuds est refusé par `InvalidDomain`. Un appelant qui pilote `SteppableSolver::step` dans sa propre boucle appelle `validate` lui-même.

Ce que reproduit un calcul repris, comparé à un calcul sans interruption (intégrateurs à un pas seulement, instants égaux à l'arrondi près), est décrit dans [Intégration temporelle](Temporal-integration#reprendre-un-calcul).

---

## Limites

- **Une seule chaîne pour tous les domaines.** Dans un calcul multi-domaines, l'orchestrateur construit une seule chaîne de calculateurs à partir des besoins de tous les domaines ; un calculateur porte un seul maillage, si bien que des domaines sur des maillages différents ne peuvent pas avoir chacun leur propre coefficient ou leur propre dérivée sous le même nom. Les calculateurs par domaine viennent avec [#210](https://github.com/biface/oxiflow/issues/210), à [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].
- **1D pour les dérivées et l'intégrale.** `FDGradientCalculator`, `FDLaplacianCalculator` et `TrapezoidalIntegral` travaillent sur des maillages 1D ; leurs versions nD viennent avec les maillages nD ([DD-051](https://github.com/biface/oxiflow/issues/152), [v0.11.5](https://github.com/biface/oxiflow/milestone/36) [J11]). `CoefficientField` accepte déjà tout maillage.
- **Maillages fixes.** Le champ conservé de c(x) et le dernier champ de c(x, t) supposent que le maillage ne change pas après la construction ; l'invalidation sur un maillage mobile ou adapté est à concevoir entre v0.11.0 et v0.20.0 ([DD-066](https://github.com/biface/oxiflow/issues/181)).
- **Les données tabulées sont des fonctions du temps seul.** Un champ tabulé en espace et en temps s'écrit comme un `CoefficientField` dont la fonction lit la table.

## Pour aller plus loin

- [Intégrateurs spatiaux](Spatial-integrators#French) — les calculateurs aux différences finies et les schémas de flux
- [Architecture](Architecture#ordonnancement-de-la-chaîne-de-calculateurs) — comment la chaîne est ordonnée
- [Intégration temporelle](Temporal-integration#reprendre-un-calcul) — instantanés et calculs repris
- [Abaques de dispatch](Dispatch-abaques#French) — quand les boucles parallèles des calculateurs deviennent rentables
- [Domaines physiques et équations](Physical-equations#French) — la forme canonique que les modèles implémentent
