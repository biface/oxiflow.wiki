<a name="English"></a>
# Architecture principles
 
🇬🇧 English | [🇫🇷 Français](#French)
 
> **Versioning note:** public API stability (1.0.0, [DQ-016](https://github.com/biface/oxiflow/issues/16)) is not tied, for now, to the milestones currently in progress. The freeze will be evaluated regularly but will not be reached before version v0.30.0, once the numerical core is judged "exhaustive". However, `cargo-semver-checks` runs in the release pipeline from version [v0.10.0](https://github.com/biface/oxiflow/milestone/18) onward, applying Cargo's `0.x` compatibility rules (a `0.x` minor bump is an allowed breaking change) until version 1.0.0 is actually declared. Development is not chaotic, however: API stability is systematically assessed at every development step and every enrichment of this library's interface. — @biface, September 2026
 
---
 
## Where each part is documented

This page describes the structure of oxiflow and the contracts between its parts. Each part has its own page, which sets out the problem it addresses, the theory, the choices made and the other options, then what oxiflow implements.

| Part | Modules | Page |
|---|---|---|
| Physical models and the canonical form | `model` | [Physical domains and equations](Physical-equations#English) |
| Context calculators, prescribed initial state | `context`, `context::calculators` | [Context calculators](Context-calculators#English) |
| Boundary conditions | `boundary` | [Boundary conditions](Boundary-conditions#English) |
| Spatial schemes | `operators` | [Spatial integrators](Spatial-integrators#English) |
| Time integration | `solver::methods` | [Temporal integration](Temporal-integration#English), then [Explicit solvers](Explicit-solvers#English), [Implicit solvers](Implicit-solvers#English) and [Solving machinery](Solving-machinery#English) |
| Multi-domain runs and coupling | `coupling`, `solver::orchestrator`, `context::state` | [Multi-domain runs and coupling](Multi-domain-coupling#English) |
| Snapshots, VTK export, specifications | `solver::snapshot`, `solver::spec`, the `spec` module of `mesh`, `model`, `boundary` and `operators` | [Persistence and configuration](Persistence-and-configuration#English) |
| Vector fields, GPU readiness | `context::value` (`VectorField`), `solver::gpu` | [Vector fields and GPU readiness](Vector-fields-and-GPU#English) |
| Parallel dispatch thresholds | `solver::parallel` | [Dispatch abaques](Dispatch-abaques#English) |
| Worked cases | `examples/` | [Reference examples](Reference-examples#English) |
 
---
 
## Separation: What and how…
 
The oxiflow development model enforces a strict three-pole separation. Its motivation is a single requirement, not an abstract preference: **a physical model must be strictly independent of the numerical method that resolves it.** The same `PhysicalModel` — chromatography, heat transfer, whatever the domain — must run unchanged under `ForwardEulerSolver`, `BackwardEulerSolver`, `RK4Solver`, or any future integrator, without either side knowing about the other. This single requirement is what forces the architecture apart into three core components (one that computes the physics, one that resolves it numerically, one that supplies context) and two linking elements (one declaring *what* problem is being solved, one declaring *how* it is being resolved), rather than a single monolithic type: fusing model and solver would silently forbid ever swapping the resolution method for a given physics.
 
```mermaid
graph TD
    PM["PhysicalModel\n(computes)"]
    SV["Solver\n(orchestrates)"]
    CC["ContextCalculator\n(executes)"]
    SC["Scenario\n— What —"]
    CF["SolverConfiguration\n— How —"]
    SR["SimulationResult"]
 
    PM -->|contains| SC
    SV -->|receives| SC
    SV -->|produces| SR
    SV -->|receives| CF
    CC -->|contains| CF
```
 
| Pole | Type | Responsibility |
|---|---|---|
| What | `Scenario` | Problem declaration: model, mesh, initial and boundary conditions, domains |
| How | `SolverConfiguration` | Configuration: integrator, time step, calculators |
| Execution | `Solver` | Orchestrates the time integration loop |
 
---
 
## Structure: 3 core components, 2 linking elements
 
The architecture rests on **three core components** that carry the computation, connected by **two linking elements** that describe the problem and its resolution.
 
```mermaid
graph TD
    subgraph "Core components"
        PM["PhysicalModel\ndeclares requirements\ncomputes ∂u/∂t"]
        SOL["Solver\norchestrates the time loop"]
        CALC["ContextCalculator\nprovides a ContextValue\nto the solver"]
    end
 
    subgraph "Linking element — WHAT"
        SCEN["Scenario\nVec<Domain>\naggregates · validates"]
    end
 
    subgraph "Linking element — HOW"
        CFG["SolverConfiguration\nTimeConfiguration · integrator\ncalculators"]
    end
 
    PM -->|"RequiresContext\nrequired_variables()"| SCEN
    CALC -->|"Vec<Box<dyn ContextCalculator>>"| CFG
    SOL -->|"solve()"| SCEN
    SOL -->|"solve()"| CFG
```
 
### The three core components
 
**`PhysicalModel`** — The computational core.
It declares the variables it needs (trait `RequiresContext`) and computes the time derivative $∂u/∂t$ at each time step via `compute_physics()`. Two concrete forms exist: a direct implementation of a physical domain (chromatography, heat transfer, etc.), or `DiscretizedModel<Op>` — an adapter that wires a spatial scheme (FV, WENO) into `compute_physics()` unchanged (see [Spatial discretization operators](#spatial-discretization-operators--inv-2) below).
 
**`ContextCalculator`** — The context provider.
It produces a `ContextValue` (scalar, vector, nodal field…) from the current simulation state. Calculators are chained by the solver in a determined execution order: each calculator may depend on the result of another. See [Calculator chain ordering](#calculator-chain-ordering) below, and [Context calculators](Context-calculators#English) for the calculators of the crate.
 
**`Solver`** — The orchestrator.
It receives a `Scenario` and a `SolverConfiguration`, runs the time loop, and produces a `SimulationResult`. It has no knowledge of the physics: it only knows in what order to call the components.
 
### The two linking elements
 
**`Scenario`** — *What to solve.*
Aggregates one or more `Domain` (model, mesh, boundary conditions). It validates the consistency of the problem before solving and exposes the context requirements across all domains.
 
**`SolverConfiguration`** — *How to solve it.*
Groups the time configuration (`TimeConfiguration`), the choice of integrator (`IntegratorKind`), and the list of `ContextCalculator` instances provided by the user. It is the control panel that the solver consults to orchestrate each time step.
 
---
 
<a name="scenario-md-sd"></a>
## Scenario — multi-domain (MD) or single-domain (SD)
 
`Scenario` is designed for multi-domain (MD) runs from the very first milestone. A single-domain (SD) run ([Core Architecture](https://github.com/biface/oxiflow/milestone/12)) is the degenerate case: a single `Domain` in the vector, with no coupling. One type covers both, so the solvers, the validation and the result types do not split into SD and MD variants. Domain coupling <sup>[[INV-3]](#architecture-invariants)</sup> is introduced from v0.3.0 onwards.
 
```
Scenario
├── domains: Vec<Domain>           ← 1 domain at v0.1.0, N domains from v0.3.0
│   └── Domain
│       ├── id: DomainId           ← unique within the scenario (checked)
│       ├── model: Box<dyn PhysicalModel>
│       ├── mesh:  Box<dyn Mesh>
│       └── boundary_conditions    Vec<Box<dyn BoundaryCondition>> (v0.2.0)
├── couplings: Vec<Box<dyn CouplingOperator>>  (delivered v0.3.0, INV-3)
├── interfaces: Vec<Interface>     (delivered v0.3.0)
└── t_start: f64
```
 
### Chaining in multi-domain mode
 
In multi-domain mode, domains are not independent: they exchange information at interfaces. `Solver` itself stays single-domain by design (see below) — chaining across domains is the responsibility of a dedicated orchestration layer:
 
```mermaid
sequenceDiagram
    participant O as MultiDomainOrchestrator
    participant D1 as Domain 1 (own SteppableSolver)
    participant D2 as Domain 2 (own SteppableSolver)
    participant COP as CouplingOperator
 
    loop each synchronised step dt
        O->>D1: step() — calculators → BCs → compute_physics → integrate
        O->>D2: step() — calculators → BCs → compute_physics → integrate
        O->>O: CouplingContext — required variables on each side
        O->>COP: apply(MultiDomainState, CouplingContext, interface)
        note over COP: reads source, writes target only — never modifies source
    end
```
 
Each domain fully advances through its own [contractual execution order](#contractual-execution-order) *before* any coupling happens — coupling never interleaves with a single domain's own calculators/BCs/physics/integration sequence, it acts strictly between completed steps.

Before each coupling, the orchestrator computes the variables the coupling requires on the current state of each side of its interface, after the couplings declared before it, and hands them over in a `CouplingContext`, read through `source()` and `target()` ([DA-011](https://github.com/biface/oxiflow/issues/11) amendment 1, [#231](https://github.com/biface/oxiflow/issues/231)). The calculators are those shared by all domains. The coupled time loop, how to write a coupling and the limits of this first version are in [Multi-domain runs and coupling](Multi-domain-coupling#English).
 
### Multi-domain orchestration — `SteppableSolver` and `MultiDomainOrchestrator` (step() primitive and orchestrator)
 
`Solver::solve()` is deliberately kept single-domain. Generalising it to drive several domains internally would force every coupled domain through the *same* integrator — incompatible with letting each domain pick the method that suits its own physics (a lahar domain might run `ForwardEulerSolver` while a lake domain runs `RK4Solver`, in the same coupled run). This is *partitioned* coupling, as opposed to *monolithic* coupling — the standard split in multiphysics codes (FSI, conjugate heat transfer).
 
Instead, two pieces sit on top of the existing single-domain solvers, both additive — neither changes `Solver` or `SimulationResult`:
 
- **`SteppableSolver: Solver`** exposes a single-step primitive (`step()`) extracted from each solver's existing per-step body — no new numerics, just a clean per-domain, per-step entry point.
- **`MultiDomainOrchestrator`** associates one `Box<dyn SteppableSolver>` per domain, advances every domain by one step with its own solver, assembles the result into a `MultiDomainState`, then invokes every registered `CouplingOperator` (declaration order) before the next step.
**v1 scope: `dt` is synchronised across all domains.** Per-domain `dt` (multirate / sub-cycling) — interface time interpolation, coupling stability — is a substantially harder problem, deliberately deferred until a concrete case requires it.
 
**Requirement aggregation.** `Scenario::context_requirements()` walks all domains and couplings, collects `required_variables()` from each physical model, each boundary condition (from v0.2.0) and each coupling, and deduplicates. The solver verifies that the calculators supplied in `SolverConfiguration` cover all requirements when it builds the calculator chain, before starting the loop: a requirement no calculator provides stops the run with `MissingCalculator`.
 
**Validation.** `Scenario::validate()` detects inconsistencies before execution; every solver and the orchestrator call it before the first step. It refuses with `OxiflowError::InvalidDomain` a scenario without a domain, two domains with the same identifier, a coupling interface that names a domain the scenario does not hold ([#230](https://github.com/biface/oxiflow/issues/230)), an empty mesh, and an initial state whose number of rows differs from the number of nodes; `Scenario::multi` already refuses a duplicated identifier. Meshes are not compared between domains: a coupling decides which nodes face each other. An explicit `OxiflowError` is returned to the caller rather than silently incorrect results.
 
**Ergonomic helpers.**
Unifying single- and multi-domain scenarios into one type avoids the need for a separate `MultiDomainScenario` struct and eliminates a breaking API change at v0.3.0. The initial implementation cost is marginally higher, but pays off across subsequent milestones. Helper functions cover common single-domain usage without verbosity:
 
```rust
// v0.1.0 — single domain, t_start = 0
Scenario::single(model, mesh)
 
// v0.1.0 — with a custom start time
Scenario::single_from(model, mesh, t_start)
 
// v0.2.0 — add boundary conditions (via Domain builder)
Domain::new(id, model, mesh).with_boundary_conditions(bcs)
 
// v0.3.0 — add a coupling operator
scenario.with_coupling(op)
```
 
---
 
## SolverConfiguration — the solver control panel
 
`SolverConfiguration` is the interface between the user and the resolution algorithm. It answers three questions: *how far* to simulate, *how* to integrate, *with what context*.
 
```rust
pub struct SolverConfiguration {
    pub time:        TimeConfiguration,               // how far and at what step
    pub integrator:  IntegratorKind,                  // Euler, RK4, DoPri45, BackwardEuler…
    pub calculators: Vec<Box<dyn ContextCalculator>>, // user-supplied context
}
 
pub struct TimeConfiguration {
    pub t_end:        f64,
    pub step_control: StepControl,    // Fixed { dt } at v0.1.0, Adaptive at v0.4.0
    pub save_every:   Option<usize>,  // output sub-sampling
}
```
 
**No exposed `dx`/`nx`.** Spatial discretisation details (grid spacing, node count) remain internal to `ContextCalculator` implementations, `Mesh`, and the spatial operators (see [below](#spatial-discretization-operators--inv-2)). No public API of `SolverConfiguration` exposes these quantities <sup>[[INV-1]](#architecture-invariants)</sup>.
 
### Two ways to say which integrator: label vs. build
 
`IntegratorKind` (above) is a pure descriptive label attached to an already-built `Solver` — it identifies which method is running, nothing more. Building the solver itself, with every HOW-side knob a given method exposes, goes through a second, sibling type: `IntegratorSpec`. `TryFrom<IntegratorSpec> for Box<dyn Solver>` is the single bridge between the two — a spec is consumed exactly once, at construction time, into a concrete solver carrying its own `IntegratorKind` label from then on.
 
```rust
pub enum IntegratorSpec {
    BackwardEuler { sparse_threshold, jacobian_bandwidth, newton_convergence, jacobian_strategy, max_iterations },
    CrankNicolson { /* same five fields */ },
    BDF2          { /* same five fields, for the Backward Euler bootstrap step and the BDF2 update alike */ },
}
```
 
`IntegratorSpec` exists specifically because it is serialisable (`serde`) — a scenario's numerical configuration can be described in a config file and deserialised straight into a running solver, rather than assembled by hand through builder calls. Only the implicit integrators have one, behind the `sparse` feature: without it their dense path takes no parameter. `Euler`, `RK4` and `DoPri45` are built without parameters (the tolerances of `DoPri45` belong to `StepControl::Adaptive`, in `TimeConfiguration`). The operator-splitting solver is assembled from sub-solvers, which are trait objects and cannot be deserialised, so it has no spec either. The sparse backend named by a spec is always `FaerSparseSolver`, for the same reason. The WHAT side has its own specifications, which build a `Domain` from a file: see [Persistence and configuration](Persistence-and-configuration#a-domain-described-in-a-file).
 
### Dense or sparse: a HOW-only choice
 
Every implicit integrator (`BackwardEuler`, `CrankNicolson`, `BDF2`) solves a linear system at each Newton step. Two solver families exist behind the same interface — `SparseLinearSolver`, a trait sibling to the dense path, not a sub-trait of it, following the same non-inheritance discipline as `FluxDivergenceOperator`/`DiscreteOperator` below <sup>[[INV-5]](#architecture-invariants)</sup>. Selection is explicit, never inferred from problem size:
 
```rust
solver.with_sparse_solver(Box::new(FaerSparseSolver))
      .with_jacobian_bandwidth(scheme.stencil_radius()) // HOW reads a HOW-side property
```
 
`jacobian_bandwidth` is asserted by the caller, never read back from a `PhysicalModel` — bandwidth is a property of the numerical scheme in use (`stencil_radius()`, see [below](#spatial-discretization-operators--inv-2)), not of the physics itself <sup>[[INV-8]](#architecture-invariants)</sup>. The three implicit integrators expose the same sparse builders (`with_sparse_solver`, `with_sparse_threshold`, `with_jacobian_bandwidth`); for `BDF2Solver`, the Backward Euler bootstrap step goes through the same dispatch ([#133](https://github.com/biface/oxiflow/issues/133)).
 
### Newton iteration for implicit integrators
 
`BackwardEuler`, `CrankNicolson`, and `BDF2` all resolve their implicit step through one shared, generic convergence loop (`NewtonConvergence`, `JacobianStrategy`), configured identically across the three:
 
```rust
solver.with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs: 1e-8, tol_rel: 1e-6 })
      .with_jacobian_strategy(JacobianStrategy::ModifiedWithStagnationCheck { stagnation_ratio: 0.5 })
      .with_max_newton_iterations(20)
```
 
The dense/sparse dispatch above stays entirely agnostic to this loop — a Newton step calls whichever linear solve is configured, without knowing which one it got.
 
### GPU dispatch — the same HOW discipline, down to the hardware
 
`src/solver/gpu/`, gated behind the `gpu` feature, extends the same posture one level further: which *hardware* executes the linear algebra is resolved entirely on the HOW side, never touching `PhysicalModel`/`Domain`/`Scenario`. Backend selection (`wgpu`, restricted to Vulkan/Metal/DX12 — no browser/mobile targets), dispatch (always active once the feature is compiled in — the flag itself is the opt-in, unlike the runtime-configurable `parallel_threshold`), and adapter acquisition (automatic, blocking, an explicit `OxiflowError::GpuUnavailable` on failure rather than a silent CPU fallback) are all fixed at the solver-configuration boundary — symmetrically to `jacobian_bandwidth`/`sparse_threshold` above. What a buffer must look like to be uploaded, and why this backend was chosen, are in [Vector fields and GPU readiness](Vector-fields-and-GPU#gpu-readiness).
 
---
 
<a name="spatial-discretization-operators--inv-2"></a>
## Spatial discretization operators — INV-2
 
A discretized field only ever carries point values — nodal samples or cell averages. Computing what the physics actually needs from it — a gradient `∂u/∂x`, a Laplacian `∂²u/∂x²`, or the complete flux divergence `∇·F(u, ∇u)` of the canonical form — requires a numerical approximation scheme; none of these quantities exist directly in the discrete data. This is a numerical-methods problem in its own right, prior to any architectural choice: it would exist even in a single-file script with no traits at all.
 
What the architecture *does* decide is how to organise the resulting code once that numerical problem is solved — and here two genuinely different needs emerge, not one. Some quantities (`∂u/∂x`, `∂²u/∂x²`) are a pure function of the field and the mesh: no physical parameter ever enters the computation, only `dx`. Others — the complete `∇·F(u, ∇u)` term — need physical parameters (an advection velocity, a diffusion coefficient) that may vary in space or time, i.e. context. Recognising that these are two distinct problems, not one generic-over-everything trait forced to cover both, is what INV-2 formalises: spatial discretisation is decoupled from the rest of the engine through two **sibling** traits, and a scheme is never called directly by a consumer:
 
```mermaid
graph TD
    DO["DiscreteOperator\nraw ∂u/∂x, ∂²u/∂x²\nno context needed"]
    FDO["FluxDivergenceOperator\ncomplete ∇·F(u, ∇u)\nneeds physical parameters"]
    CC["ContextCalculator\n(e.g. FDGradientCalculator)"]
    DM["DiscretizedModel&lt;Op&gt;"]
 
    DO -->|"consumed transparently\n(DA-012)"| CC
    FDO -->|"wired in directly\n(DA-038/039)"| DM
```
 
**`DiscreteOperator`** — raw differential quantities (`∂u/∂x`, `∂²u/∂x²`) that never need physical parameters or context access; `dx` comes from the mesh alone. Consumed transparently through `ContextCalculator` (e.g. `FDGradientCalculator`) — a model declares a required context variable and never knows which scheme produced it ([DA-012](https://github.com/biface/oxiflow/issues/12)).
 
**`FluxDivergenceOperator`** — the complete `∇·F(u, ∇u)` term, which does need physical parameters (advection velocity, diffusion coefficient) that may be space/time-varying. Carries `ctx: &ComputeContext` and `RequiresContext` directly on `apply()`. Consumed by `DiscretizedModel<Op>` ([DA-038](https://github.com/biface/oxiflow/issues/92), [DA-039](https://github.com/biface/oxiflow/issues/95)).
 
**Selection criterion for a new scheme:** does it need per-call access to physical context, or does it reduce to a local differentiation from mesh data alone? The former implements `FluxDivergenceOperator`; the latter implements `DiscreteOperator`. The two are siblings, not a sub-trait relationship — their `apply()` signatures diverge (with/without `ctx`), so inheritance could not cleanly reuse the parent method, and forcing `ctx` onto every FD scheme (which never needs it) was rejected ([DA-012](https://github.com/biface/oxiflow/issues/12), amendment 2).
 
| Type | Scheme | Trait | Milestone |
|---|---|---|---|
| `fd::UpwindGradient`, `fd::CenteredGradient`, `fd::CenteredLaplacian` | FD | `DiscreteOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `fv::FVCenteredFlux`, `fv::FVUpwindFlux` | FV | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `weno::WENO3`, `weno::WENO5` | WENO | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `limiters::LimitedFlux` (`MinMod`/`VanLeer`/`Superbee`) | MUSCL | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `adaptive::AdaptiveFlux` (WENO3/limiter blend, Péclet-gated) | — | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `FiniteElement` | FEM P1/P2 | TBD | [v0.12.0](https://github.com/biface/oxiflow/milestone/27)/[v0.12.5](https://github.com/biface/oxiflow/milestone/37) (J12, [DT-052](https://github.com/biface/oxiflow/issues/153)/[DD-053](https://github.com/biface/oxiflow/issues/155)) |
 
### `DiscretizedModel<Op>` — wiring a scheme into `PhysicalModel`
 
`DiscretizedModel<Op>` wraps a `FluxDivergenceOperator` scheme (FV, WENO) as an ordinary `PhysicalModel`, returning only the `-∇·F(u, ∇u)` contribution — the spatial counterpart to `CompositeModel`'s temporal composition ([DA-037](https://github.com/biface/oxiflow/issues/90)) <sup>[[INV-7]](#architecture-invariants)</sup>. `Op` is bound to `FluxDivergenceOperator`, not `DiscreteOperator` ([DA-038](https://github.com/biface/oxiflow/issues/92), amendment 2): an FD scheme cannot be plugged in here — that is a compile error, not a silent runtime bug. When a real source term exists, it composes through the already-delivered `CompositeModel`, no new trait needed:
 
```rust
let full_model = CompositeModel::new(vec![
    Box::new(DiscretizedModel::new(scheme, mesh, "advection")),
    Box::new(my_source_model), // ordinary PhysicalModel, S(u, x, t)
], "advection_reaction")?;
```
 
### `FluxBoundary` — stencil closure at domain edges
 
Independently of any trait design, a numerical scheme on a finite `n`-node mesh runs into a second, equally concrete problem at its edges: a wide stencil (`WENO`) or a cell-centred reconstruction (`FV`) needs neighbouring points that simply do not exist past the first or last node, unless the domain wraps around. Every scheme with a stencil wider than one point faces this — it has nothing to do with `DiscreteOperator` vs. `FluxDivergenceOperator`. `FluxBoundary` (`#[non_exhaustive]` — an extension point, not a closed set) makes the choice of how to close the stencil an explicit constructor parameter rather than picking one silently:
 
| Variant | Behaviour | Trade-off |
|---|---|---|
| `Periodic` | Domain wraps around | Exact conservation (telescoping sum) — the only variant needed for early validation cases |
| `Truncation` | One-sided fallback at boundary cells | Breaks FV's exact conservation property ([DD-042](https://github.com/biface/oxiflow/issues/100)) |
| `GhostCell` | Delegates to `BoundaryCondition::ghost_value` (method of images, [DD-042](https://github.com/biface/oxiflow/issues/100) amendment 1) | Exact, but requires the referenced BC to implement `ghost_value` |
 
The advective stability condition `|s|·dt/dx ≤ 1` is not checked by the schemes: it belongs to the explicit integrators ([DA-073](https://github.com/biface/oxiflow/issues/229)). A scheme only declares the largest wave speed `s` of its flux (`FluxDivergenceOperator::max_wave_speed`), which `DiscretizedModel` passes on through `PhysicalModel::max_wave_speed`; Forward Euler and RK4 refuse a fixed step above the limit, DoPri45 shortens its step to it, and the implicit integrators do not check — see [Explicit solvers](Explicit-solvers).
 
---
 
## Calculator chain ordering
 
At each call to `build_calculator_chain`, the execution order of calculators is determined by a **hybrid two-path algorithm** ([DD-009](https://github.com/biface/oxiflow/issues/9)):
 
```mermaid
graph TD
    A["build_calculator_chain()"] --> B{"any depends_on()\nnon-empty?"}
    B -->|No| C["Priority path\nstable sort by priority()\nO(n log n)"]
    B -->|Yes| D["Kahn path\ntopological sort\n+ priority tiebreaker"]
    D --> E{"cycle\ndetected?"}
    E -->|Yes| F["OxiflowError::\nCircularDependency"]
    E -->|No| G["ordered chain"]
    C --> G
```
 
### Priority path (fast path)
 
When no calculator declares a non-empty `depends_on()`, calculators are sorted by ascending `priority()` (stable sort). This is the default path — no graph is built, no allocation beyond the sort. A total order by priority cannot contain a cycle.
 
Recommended priority ranges:
 
| Range | Purpose |
|---|---|
| 0–49 | Values that read nothing but the state or the time: the system variables (`Time`, `TimeStep`, injected directly by the solver, or provided by `TimeCalculator`/`TimeStepCalculator` at 0) and the finite-difference derivatives of the state (`FDGradientCalculator`, `FDLaplacianCalculator`, at 10) |
| 50–99 | External data providers (experimental conditions, physical constants): `ExternalTabulated`, `CoefficientField` |
| 100+ | Derived quantities (default): `TrapezoidalIntegral` |

What each of these calculators computes is in [Context calculators](Context-calculators#English).
 
### Kahn path (topological sort)
 
When at least one calculator declares a non-empty `depends_on()`, Kahn's algorithm runs on the full dependency graph:
 
- For each calculator C declaring `depends_on: [X]`, an edge is drawn from **every** calculator providing X to C. Multiple providers of X produce multiple edges — all must precede C.
- Built-in variables (`Time`, `TimeStep`) declared in `depends_on()` are **ignored** when building the graph: they are always available in `ComputeContext` before the chain runs.
- Within each topological tier (nodes whose predecessors are all resolved), calculators are ordered by ascending `priority()`.
- A cycle returns `OxiflowError::CircularDependency(ContextVariable)` naming the variable involved.
```mermaid
graph LR
    TC["TimeCalculator\npriority: 0"]
    GC["GradientCalculator\npriority: 10\ndepends_on: []"]
    FC["FluxCalculator\npriority: 150\ndepends_on: [Gradient]"]
    PM["PhysicalModel\nreads context"]
 
    TC -->|"Time → Scalar(t)"| CTX["ComputeContext"]
    GC -->|"Gradient → VectorField(∇u)"| CTX
    FC -->|"Flux → VectorField(F)"| CTX
    GC --> FC
    CTX -->|"compute_physics(u, ctx)"| PM
```
 
### Practical bound on calculator count
 
The graph construction is O(n² · d), where n is the number of calculators and d the average number of declared dependencies. The sort-based tiebreaker within each tier adds O(n² log n) in the worst case (fully sequential graph).
 
These complexities are acceptable in practice because **the number of calculators in a simulation engine is structurally bounded**. A physically rich scenario typically registers 20 to 30 calculators: spatial gradients, fluxes, temperatures, viscosities, source terms, adsorption isotherms. Reaching 100 calculators would be an architectural warning sign — it signals that concerns are not properly separated or that quantities that should be computed inside `PhysicalModel` are leaking into the calculator chain.
 
The working limit is therefore **n ≤ 100 calculators**. Beyond this threshold, the algorithm remains correct but its quadratic cost becomes measurable. If this limit is ever approached, two targeted improvements suffice without any interface change: replacing the sort-based queue with a `BinaryHeap` (O(log n) per operation) and pre-indexing `provides → Vec<usize>` to make graph construction O(n · d).
 
---
 
## Contractual execution order
 
The following order is mandatory. Deviating from it produces silently incorrect results: a boundary condition applied after the calculators leaves them reading an unconstrained state, a derivative left free at a constrained node lets the integrator move it. The order works at two levels, because an integrator evaluates $`\partial u / \partial t`$ more than once per step: once for Forward Euler, at every stage of a Runge–Kutta method, at every Newton iteration of an implicit method ([DD-070](https://github.com/biface/oxiflow/issues/200)).

**At each evaluation of $`\partial u / \partial t`$:**

1. the calculators that provide what the boundary conditions require, with the calculators these depend on;
2. the boundary conditions, applied to the state being evaluated;
3. the other calculators, in the order of the chain, which therefore read the constrained state;
4. `compute_physics(u, ctx)`;
5. the derivative set to zero at the nodes the boundary conditions declare, so that neither the integrator nor a Newton iteration moves them.

**At each step:**

1. an explicit integrator checks its step against the advective limit, derived from the wave speed the model declares on the state at the start of the step and computed with the first evaluation ([DA-073](https://github.com/biface/oxiflow/issues/229)): Forward Euler and RK4 refuse a larger fixed step, DoPri45 shortens its step; implicit integrators do not check;
2. the integrator combines its evaluations into the state at $t + \Delta t$;
3. the boundary conditions are applied to that state, at $t + \Delta t$;
4. in a multi-domain run, once every domain has taken its step, the couplings, in declaration order;
5. `check_finite`: a NaN or an infinite value stops the run with `SolverDivergence`;
6. the state is saved every `save_every` steps.

The initial state goes through step 3 before it is saved, so every saved state satisfies the boundary conditions.

```mermaid
flowchart TD
    S["state u at t"] --> A["explicit integrators:\nadvective check (DA-073)"]
    A --> E
    subgraph E["each evaluation of du/dt"]
        direction TB
        E1["calculators for the BCs"] --> E2["boundary conditions"]
        E2 --> E3["other calculators"]
        E3 --> E4["compute_physics(u, ctx)"]
        E4 --> E5["du/dt = 0 at constrained nodes"]
    end
    E --> I["integrator combines → u at t + dt"]
    I --> B["boundary conditions at t + dt"]
    B --> C["MD only: couplings, in declaration order"]
    C --> F["check_finite"]
    F --> V["save every save_every steps"]
```
 
`compute_physics()` is called uniformly regardless of which spatial family produced it: an FD-based model reads pre-computed gradients from `ctx` (populated by a `DiscreteOperator`-backed calculator, invisible at this call site), while an FV/WENO-based model *is* a `DiscretizedModel<Op>` computing `∇·F` directly inside `compute_physics()` itself. The solver never distinguishes the two.
 
---
 
## Mesh — INV-1 and module hierarchy
 
```
src/mesh/
├── mod.rs              ← Mesh trait + public re-exports
├── spec.rs             ← MeshSpec, serialisable mesh description ([#108](https://github.com/biface/oxiflow/issues/108))
├── structured/
│   └── mod.rs          ← UniformGrid1D (v0.1.0)
└── unstructured/       ← RESERVED [v0.11.0](https://github.com/biface/oxiflow/milestone/26) (J11, [DA-049](https://github.com/biface/oxiflow/issues/150)/[DD-050](https://github.com/biface/oxiflow/issues/151))
```
 
No public API exposes `dx`, `nx`, or raw indices <sup>[[INV-1]](#architecture-invariants)</sup>. All spatial references go through the `Mesh` trait
([Mesh abstraction interface](https://github.com/biface/oxiflow/issues/7),
[mesh module organisation](https://github.com/biface/oxiflow/issues/56)).
 
---
 
## ContextValue — two orthogonal axes
 
| Axis | Variant | Active |
|---|---|---|
| Pointwise rank 0 | `Scalar(f64)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Boolean flag | `Boolean(bool)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Pointwise rank 1 | `Vector(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Pointwise rank 2 tensor | `Matrix(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Nodal scalar field | `ScalarField(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Nodal vector field | `VectorField(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Rank-4 tensor | `Tensor4` | [Differential-algebraic system of equations & Navier Stokes](https://github.com/biface/oxiflow/milestone/29), [DD-057](https://github.com/biface/oxiflow/issues/159) |
| Tensor field | `TensorField` | [Differential-algebraic system of equations & Navier Stokes](https://github.com/biface/oxiflow/milestone/29), [DD-057](https://github.com/biface/oxiflow/issues/159) |
 
Tensors of rank higher than 4 are outside the project scope. They may be contributed by third-party execution frameworks.
 
How a tensor changes when the coordinates change belongs to `DiscreteOperator` <sup>[[INV-2]](#architecture-invariants)</sup>, not to the data container. A rank-2 tensor $D$ (an anisotropic diffusivity, for instance, a table $`D_{kl}`$ whose two indices $k$ and $l$ run over the space directions) expressed in new coordinates becomes

```math
D'_{ij} = \sum_{k} \sum_{l} J_{ik} \cdot D_{kl} \cdot J_{jl}
```

where $`J_{ik}`$, the Jacobian matrix of the change of coordinates, says how much the new coordinate $i$ varies when the old coordinate $k$ does. In matrix notation, $`D' = J \cdot D \cdot J^\top`$, the exponent $\top$ (transpose) swapping the rows and columns of $J$. A finite-element operator applies this formula to map a reference cell onto each cell of the mesh; the container only stores the numbers.
 
---
 
<a name="architecture-invariants"></a>
## Architecture invariants

These eight invariants constrain the structure of the code: the traits, the public API and the separation between WHAT and HOW. A breach shows at compile time or in an API review. INV-1 to INV-4 are the forward-compatibility guarantees towards the finite element method, the ones the crate documentation lists as such; INV-5 to INV-8 are cross-cutting principles that the design decisions have applied again and again.
 
| INV | Guarantee | Active from | To be implemented |
|---|---|---|---|
| INV-1 | No `dx`/`nx` in the public API | [v0.1.0](https://github.com/biface/oxiflow/milestone/12) | |
| INV-2 | Integrators decoupled from the spatial scheme — see [Spatial discretization operators](#spatial-discretization-operators--inv-2) | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) | |
| INV-3 | Cross-domain coupling only via `CouplingOperator` | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) | |
| INV-4 | All public traits are object-safe | | [v0.30.0](https://github.com/biface/oxiflow/milestone/20) (J30, [DA-017](https://github.com/biface/oxiflow/issues/17)); object-safety checkpoint at [v0.20.0](https://github.com/biface/oxiflow/milestone/19) (J20, [DQ-063](https://github.com/biface/oxiflow/issues/165)) |
| INV-5 | Explicit linear-system format — any trait representing a linear system declares its concrete format in its own signature (dense, sparse, saddle-point block); no implicit conversion between formats inside one trait — see [Dense or sparse: a HOW-only choice](#dense-or-sparse-a-how-only-choice) | [v0.6.0](https://github.com/biface/oxiflow/milestone/22) | |
| INV-6 | `Mesh` locality — `Mesh` assumes a local neighbourhood structure; a type without one (e.g. a spectral basis) must not implement `Mesh` wholesale, only the genuinely locality-independent parts via a minimal common ancestor | - | [v0.19.0](https://github.com/biface/oxiflow/milestone/34) (J19) |
| INV-7 | Spatial coupling (INV-3) ≠ temporal/operator coupling — `CouplingOperator` is reserved for inter-domain coupling; sequential composition on a shared state (operator splitting) or velocity-pressure coupling are cousin families, never routed through it | [v0.4.0](https://github.com/biface/oxiflow/milestone/15) | |
| INV-8 | No HOW concern on a WHAT type — `PhysicalModel`/`Domain`/`Scenario`/`BoundaryCondition` never carry a HOW-level field (Jacobian bandwidth, GPU dispatch threshold, solver tolerance); all HOW configuration goes through the solver's own builder | [v0.6.0](https://github.com/biface/oxiflow/milestone/22) | |
 
<a name="optimisation-invariants"></a>
## Optimisation invariants

These invariants constrain the concrete form of the numerical data, not the structure of the code. A breach compiles and runs; it would cost a breaking change the day the data goes to a GPU. They were decided by [DA-026](https://github.com/biface/oxiflow/issues/73), ahead of the `gpu` feature ([DT-045](https://github.com/biface/oxiflow/issues/128)), so that no structure published before the GPU would have to change to become uploadable.

| INV | Guarantee | Active from |
|---|---|---|
| INV-GPU-1 | Contiguous memory — numerical buffers (state vectors, flux matrices, stiffness matrices) are dense contiguous storage: `DVector`/`DMatrix`, or the fixed-size `SVector`/`SMatrix` for small per-node buffers ([DD-051](https://github.com/biface/oxiflow/issues/152), [DD-057](https://github.com/biface/oxiflow/issues/159)); orchestration containers (`Vec<Box<dyn PhysicalModel>>`, the indexed maps of `MultiDomainState`) are exempt | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-2 | Explicit dimensions — any structure holding a numerical buffer exposes its dimensions (nodes, components, shape) separately; a shader cannot infer them from a buffer's raw size | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-3 | No trait objects in the numerical core — `Box<dyn …>`, `Arc<dyn …>` and references are allowed in orchestration layers, never in a computation buffer | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-4 | Documented memory layout — the column-major layout of `nalgebra` (WGSL is row-major) is stated in the rustdoc of every candidate structure; any transposition happens at the GPU boundary, never in the data type | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-5 | `GPU-READY` annotation — `// GPU-READY: bytemuck::Pod candidate` on every type meant for upload, a design contract rather than a compile-time dependency | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |

**Optimisation review.** Every decision that brings a new numerical container or a new dispatch site, at every milestone from [v0.11.0](https://github.com/biface/oxiflow/milestone/26) to [v0.20.0](https://github.com/biface/oxiflow/milestone/19), records a three-point review ([DQ-047](https://github.com/biface/oxiflow/issues/132), amendment 1):

1. the five invariants above;
2. compatibility with the sparse path: the new linear system declares its format, dense, banded or block, as [INV-5](#architecture-invariants) requires;
3. dispatch: GPU dispatch ([DT-045](https://github.com/biface/oxiflow/issues/128)), and CPU-parallel dispatch under the principles of [DA-048](https://github.com/biface/oxiflow/issues/140): the threshold is a HOW-side setting of the consuming site ([INV-8](#architecture-invariants)), each format keeps its own dispatch site (INV-5).

Choosing between a dense and a banded solve is therefore split in two: declaring the format is architectural (INV-5), choosing it by size is an optimisation setting (`sparse_threshold`, `jacobian_bandwidth`, see [Dense or sparse](#dense-or-sparse-a-how-only-choice)).
 
---
 
## Design decision index
 
See [GitHub issues — type: decision](https://github.com/biface/oxiflow/issues?q=label%3A%22type%3A+decision%22)
 
---
 
<a name="French"></a>
# Principes d'architecture
 
[🇬🇧 English](#English) | 🇫🇷 Français
 
> **Note de versionnement :** la stabilité de l'API publique (1.0.0, [DQ-016](https://github.com/biface/oxiflow/issues/16)) n'est pas liée pour le moment aux développements en cours. Le gel sera évalué régulièrement mais ne sera pas atteint avant la version v0.30.0 où le noyau numérique est jugé « exhaustif ». Cependant, `cargo-semver-checks` s'exécute dans le pipeline de publication à partir de la version [v0.10.0](https://github.com/biface/oxiflow/milestone/18), en appliquant les règles de compatibilité `0.x` de Cargo (une mise à jour mineure `0.x` est un changement de compatibilité autorisé) jusqu'à ce que la version 1.0.0 soit effectivement déclarée. Les développements ne sont cependant pas chaotiques : la stabilité de l'API est systématiquement évaluée à chaque pas de développement et d'enrichissement de l'interface de cette bibliothèque. — @biface, septembre 2026
 
---
 
## Où chaque partie est documentée

Cette page décrit la structure d'oxiflow et les contrats entre ses parties. Chaque partie a sa propre page, qui expose le problème traité, la théorie, les choix faits et les autres options, puis ce qu'oxiflow implémente.

| Partie | Modules | Page |
|---|---|---|
| Modèles physiques et forme canonique | `model` | [Domaines physiques et équations](Physical-equations#French) |
| Calculateurs de contexte, état initial imposé | `context`, `context::calculators` | [Calculateurs de contexte](Context-calculators#French) |
| Conditions aux limites | `boundary` | [Conditions aux limites](Boundary-conditions#French) |
| Schémas spatiaux | `operators` | [Intégrateurs spatiaux](Spatial-integrators#French) |
| Intégration temporelle | `solver::methods` | [Intégration temporelle](Temporal-integration#French), puis [Solveurs explicites](Explicit-solvers#French), [Solveurs implicites](Implicit-solvers#French) et [Machinerie de résolution](Solving-machinery#French) |
| Calculs multi-domaines et couplage | `coupling`, `solver::orchestrator`, `context::state` | [Calculs multi-domaines et couplage](Multi-domain-coupling#French) |
| Instantanés, export VTK, spécifications | `solver::snapshot`, `solver::spec`, le module `spec` de `mesh`, `model`, `boundary` et `operators` | [Persistance et configuration](Persistence-and-configuration#French) |
| Champs vectoriels, préparation au GPU | `context::value` (`VectorField`), `solver::gpu` | [Champs vectoriels et préparation au GPU](Vector-fields-and-GPU#French) |
| Seuils de répartition parallèle | `solver::parallel` | [Abaques de dispatch](Dispatch-abaques#French) |
| Cas traités | `examples/` | [Exemples de référence](Reference-examples#French) |
 
---
 
## Séparation : Quoi et comment…
 
Le modèle de développement d'oxiflow et son architecture imposent une séparation stricte en trois pôles. Cette séparation répond à une exigence unique, pas à une préférence abstraite : **un modèle physique doit être strictement indépendant de la méthode numérique qui le résout.** Le même `PhysicalModel` — chromatographie, transfert thermique, quel que soit le domaine — doit pouvoir tourner sans modification sous `ForwardEulerSolver`, `BackwardEulerSolver`, `RK4Solver`, ou tout futur intégrateur, sans que ni l'un ni l'autre ne connaisse son partenaire. C'est cette exigence unique qui impose l'éclatement de l'architecture en trois composants fondamentaux (l'un calcule la physique, l'un la résout numériquement, l'un fournit le contexte) et deux éléments de liaison (l'un déclare *quel* problème est résolu, l'autre déclare *comment* il est résolu), plutôt qu'un unique type monolithique : fusionner modèle et solveur interdirait silencieusement de jamais changer de méthode de résolution pour une même physique.
 
```mermaid
graph TD
    PM["PhysicalModel\n(calcule)"]
    SV["Solver\n(orchestre)"]
    CC["ContextCalculator\n(exécute)"]
    SC["Scenario\n— Quoi —"]
    CF["SolverConfiguration\n— Comment —"]
    SR["SimulationResult"]
 
    PM -->|contient| SC
    SV -->|reçoit| SC
    SV -->|produit| SR
    SV -->|reçoit| CF
    CC -->|contient| CF
```
 
| Pôle | Type | Responsabilité |
|---|---|---|
| Quoi | `Scenario` | Déclaration du problème : modèle, maillage, conditions initiales et aux limites, domaines |
| Comment | `SolverConfiguration` | Configuration : intégrateur, pas de temps, calculateurs |
| Exécution | `Solver` | Orchestre la boucle temporelle |
 
---
 
## Structure : 3 composants fondamentaux, 2 éléments de liaison
 
L'architecture repose sur **trois composants fondamentaux** qui portent le calcul, reliés par **deux éléments de liaison** qui décrivent le problème et sa résolution.
 
```mermaid
graph TD
    subgraph "Composants fondamentaux"
        PM["PhysicalModel\ndéclare les besoins\ncalcule ∂u/∂t"]
        SOL["Solver\norchestre la boucle temporelle"]
        CALC["ContextCalculator\nfournit une ContextValue\nau solveur"]
    end
 
    subgraph "Élément de liaison — WHAT"
        SCEN["Scenario\nVec<Domain>\nagrège · valide"]
    end
 
    subgraph "Élément de liaison — HOW"
        CFG["SolverConfiguration\nTimeConfiguration · intégrateur\ncalculateurs"]
    end
 
    PM -->|"RequiresContext\nrequired_variables()"| SCEN
    CALC -->|"Vec<Box<dyn ContextCalculator>>"| CFG
    SOL -->|"solve()"| SCEN
    SOL -->|"solve()"| CFG
```
 
### Les trois composants fondamentaux
 
**`PhysicalModel`** — Le cœur du calcul.
Il déclare les variables dont il a besoin (trait `RequiresContext`) et calcule la dérivée temporelle $∂u/∂t$ à chaque pas de temps via `compute_physics()`. Deux formes concrètes existent : une implémentation directe d'un domaine physique (chromatographie, transfert thermique, etc.), ou `DiscretizedModel<Op>` — un adaptateur qui rebranche un schéma spatial (FV, WENO) dans `compute_physics()` sans le modifier (voir [Opérateurs de discrétisation spatiale](#opérateurs-de-discrétisation-spatiale--inv-2) ci-dessous).
 
**`ContextCalculator`** — Le fournisseur de contexte.
Il produit une `ContextValue` (scalaire, vecteur, champ nodal…) à partir de l'état courant de la simulation. Les calculateurs sont chaînés par le solveur dans un ordre d'exécution déterminé : chaque calculateur peut dépendre du résultat d'un autre. Voir [Ordonnancement de la chaîne de calculateurs](#ordonnancement-de-la-chaîne-de-calculateurs) ci-dessous, et [Calculateurs de contexte](Context-calculators#French) pour les calculateurs du crate.
 
**`Solver`** — L'orchestrateur.
Il reçoit un `Scenario` et une `SolverConfiguration`, exécute la boucle temporelle, et produit un `SimulationResult`. Il ne connaît pas la physique : il sait seulement dans quel ordre appeler les composants.
 
### Les deux éléments de liaison
 
**`Scenario`** — *Quoi résoudre.*
Agrège un ou plusieurs `Domain` (modèle, maillage, conditions aux limites). Il valide la cohérence du problème avant la résolution et expose les besoins en contexte de l'ensemble des domaines.
 
**`SolverConfiguration`** — *Comment le résoudre.*
Regroupe la configuration temporelle (`TimeConfiguration`), le choix de l'intégrateur (`IntegratorKind`), et la liste des `ContextCalculator` fournis par l'utilisateur. C'est la table de contrôle que le solveur consulte pour orchestrer chaque pas de temps.
 
---
 
<a name="scenario-md-sd-fr"></a>
## Scenario — multi-domaine (MD) ou domaine simple (SD)
 
`Scenario` est conçu pour les calculs multi-domaines (MD) dès le premier jalon. Un calcul sur un domaine simple (SD) ([Core Architecture](https://github.com/biface/oxiflow/milestone/12)) est le cas dégénéré : un seul `Domain` dans le vecteur, sans couplage. Un seul type couvre les deux, si bien que les solveurs, la validation et les types de résultat ne se dédoublent pas en variantes SD et MD. Le couplage inter-domaines <sup>[[INV-3]](#invariants-architecture)</sup> apparaît à partir de la version v0.3.0.
 
```
Scenario
├── domains: Vec<Domain>           ← 1 domaine à v0.1.0, N domaines à partir de v0.3.0
│   └── Domain
│       ├── id: DomainId           ← unique dans le scénario (contrôlé)
│       ├── model: Box<dyn PhysicalModel>
│       ├── mesh:  Box<dyn Mesh>
│       └── boundary_conditions    Vec<Box<dyn BoundaryCondition>> (v0.2.0)
├── couplings: Vec<Box<dyn CouplingOperator>>  (livré v0.3.0, INV-3)
├── interfaces: Vec<Interface>     (livré v0.3.0)
└── t_start: f64
```
 
### Enchaînement en mode multi-domaine
 
En mode multi-domaine, les domaines ne sont pas indépendants : ils échangent de l'information aux interfaces. `Solver` lui-même reste mono-domaine par construction (voir ci-dessous) — l'enchaînement entre domaines est la responsabilité d'une couche d'orchestration dédiée :
 
```mermaid
sequenceDiagram
    participant O as MultiDomainOrchestrator
    participant D1 as Domaine 1 (son propre SteppableSolver)
    participant D2 as Domaine 2 (son propre SteppableSolver)
    participant COP as CouplingOperator
 
    loop chaque pas synchronisé dt
        O->>D1: step() — calculateurs → BC → compute_physics → intégration
        O->>D2: step() — calculateurs → BC → compute_physics → intégration
        O->>O: CouplingContext — variables requises de chaque côté
        O->>COP: apply(MultiDomainState, CouplingContext, interface)
        note over COP: lit la source, écrit uniquement la cible — ne modifie jamais la source
    end
```
 
Chaque domaine avance entièrement selon son propre [ordre d'exécution contractuel](#ordre-dexécution-contractuel) *avant* tout couplage — le couplage ne s'entrelace jamais avec la séquence calculateurs/BC/physique/intégration d'un domaine, il agit strictement entre deux pas complets.

Avant chaque couplage, l'orchestrateur calcule les variables que le couplage requiert sur l'état courant de chaque côté de son interface, après les couplages déclarés avant lui, et les lui transmet dans un `CouplingContext`, lu par `source()` et `target()` ([DA-011](https://github.com/biface/oxiflow/issues/11) amendement 1, [#231](https://github.com/biface/oxiflow/issues/231)). Les calculateurs sont ceux que partagent tous les domaines. La boucle en temps couplée, l'écriture d'un couplage et les limites de cette première version sont dans [Calculs multi-domaines et couplage](Multi-domain-coupling#French).
 
### Orchestration multi-domaine — `SteppableSolver` et `MultiDomainOrchestrator` (primitive step() et orchestrateur)
 
`Solver::solve()` reste volontairement mono-domaine. Le généraliser pour piloter plusieurs domaines en interne forcerait tout domaine couplé à passer par le *même* intégrateur — incompatible avec le fait de laisser chaque domaine choisir la méthode adaptée à sa propre physique (un domaine lahar pourrait tourner sous `ForwardEulerSolver` pendant qu'un domaine lac tourne sous `RK4Solver`, dans la même exécution couplée). C'est un couplage *partitionné*, par opposition à un couplage *monolithique* — la séparation standard dans les codes multiphysiques (FSI, thermique conjugué).
 
À la place, deux briques se posent au-dessus des solveurs mono-domaine existants, toutes deux additives — ni l'une ni l'autre ne change `Solver` ni `SimulationResult` :
 
- **`SteppableSolver: Solver`** expose une primitive de pas unique (`step()`), extraite du corps existant de chaque solveur — aucune nouvelle logique numérique, juste un point d'entrée propre par domaine, par pas.
- **`MultiDomainOrchestrator`** associe un `Box<dyn SteppableSolver>` par domaine, avance chaque domaine d'un pas avec son propre solveur, assemble le résultat dans un `MultiDomainState`, puis invoque chaque `CouplingOperator` enregistré (dans l'ordre de déclaration) avant le pas suivant.
**Périmètre v1 : le `dt` est synchronisé entre tous les domaines.** Le `dt` par domaine (multi-rate / sous-cyclage) — interpolation temporelle à l'interface, stabilité du couplage — est un problème nettement plus dur, délibérément reporté tant qu'aucun cas concret ne l'exige.
 
**Agrégation des besoins.** `Scenario::context_requirements()` parcourt tous les domaines et tous les couplages, collecte les `required_variables()` de chaque modèle physique, de chaque condition aux limites (à partir de v0.2.0) et de chaque couplage, et déduplique. Le solveur vérifie que les calculateurs fournis dans `SolverConfiguration` couvrent l'intégralité de ces besoins quand il construit la chaîne de calculateurs, avant de lancer la boucle : un besoin qu'aucun calculateur ne fournit arrête le calcul sur `MissingCalculator`.
 
**Validation.** `Scenario::validate()` détecte les incohérences avant l'exécution ; tous les solveurs et l'orchestrateur l'appellent avant le premier pas. Elle refuse par `OxiflowError::InvalidDomain` un scénario sans domaine, deux domaines de même identifiant, une interface de couplage qui cite un domaine absent du scénario ([#230](https://github.com/biface/oxiflow/issues/230)), un maillage vide, et un état initial dont le nombre de lignes diffère du nombre de nœuds ; `Scenario::multi` refuse déjà un identifiant en double. Les maillages ne sont pas comparés entre domaines : c'est le couplage qui décide quels nœuds se font face. Un `OxiflowError` explicite est retourné à l'utilisateur plutôt qu'un résultat silencieusement incorrect.
 
**Helpers ergonomiques.**
Ce choix initial évite d'avoir à concevoir plusieurs structures (`Scenario`, `MultiDomainScenario`) ; le coût est légèrement plus important à la première implémentation, mais il est rentable pour la suite des développements. Des fonctions de type *helper* réduisent le coût des usages simples :
 
```rust
// v0.1.0 — domaine unique, t_start = 0
Scenario::single(model, mesh)
 
// v0.1.0 — avec temps de départ personnalisé
Scenario::single_from(model, mesh, t_start)
 
// v0.2.0 — ajout de conditions aux limites (via le builder Domain)
Domain::new(id, model, mesh).with_boundary_conditions(bcs)
 
// v0.3.0 — ajout d'un opérateur de couplage
scenario.with_coupling(op)
```
 
---
 
## SolverConfiguration — la table de contrôle du solveur
 
`SolverConfiguration` est l'interface entre l'utilisateur et l'algorithme de résolution. Elle répond à trois questions : *jusqu'où* simuler, *comment* intégrer, *avec quels contextes*.
 
```rust
pub struct SolverConfiguration {
    pub time:        TimeConfiguration,               // jusqu'où et à quel pas
    pub integrator:  IntegratorKind,                  // Euler, RK4, DoPri45, BackwardEuler…
    pub calculators: Vec<Box<dyn ContextCalculator>>, // contextes fournis
}
 
pub struct TimeConfiguration {
    pub t_end:        f64,
    pub step_control: StepControl,    // Fixed { dt } à v0.1.0, Adaptive à v0.4.0
    pub save_every:   Option<usize>,  // sous-échantillonnage des sorties
}
```
 
**Intégration sans `dx`/`nx` exposés.** Les détails de discrétisation spatiale (pas de grille, nombre de nœuds) restent à l'intérieur des `ContextCalculator`, du `Mesh`, et des opérateurs spatiaux (voir [ci-dessous](#opérateurs-de-discrétisation-spatiale--inv-2)). Aucune API publique de `SolverConfiguration` n'expose ces grandeurs <sup>[[INV-1]](#invariants-architecture)</sup>.
 
### Deux façons de désigner l'intégrateur : étiquette vs. construction
 
`IntegratorKind` (ci-dessus) est une étiquette purement descriptive attachée à un `Solver` déjà construit — elle identifie la méthode en cours d'exécution, rien de plus. Construire le solveur lui-même, avec tous les réglages côté HOW qu'une méthode donnée expose, passe par un second type frère : `IntegratorSpec`. `TryFrom<IntegratorSpec> for Box<dyn Solver>` est l'unique pont entre les deux — une spec est consommée une seule fois, à la construction, en un solveur concret qui porte ensuite sa propre étiquette `IntegratorKind`.
 
```rust
pub enum IntegratorSpec {
    BackwardEuler { sparse_threshold, jacobian_bandwidth, newton_convergence, jacobian_strategy, max_iterations },
    CrankNicolson { /* les cinq mêmes champs */ },
    BDF2          { /* les cinq mêmes champs, pour le pas d'amorçage en Euler implicite comme pour la mise à jour BDF2 */ },
}
```
 
`IntegratorSpec` existe précisément parce qu'elle est sérialisable (`serde`) — la configuration numérique d'un scénario peut être décrite dans un fichier de config et désérialisée directement en un solveur en cours d'exécution, plutôt qu'assemblée à la main via des appels de builder. Seuls les intégrateurs implicites en ont une, derrière la feature `sparse` : sans elle, leur chemin dense ne prend aucun paramètre. `Euler`, `RK4` et `DoPri45` se construisent sans paramètre (les tolérances de `DoPri45` relèvent de `StepControl::Adaptive`, dans `TimeConfiguration`). Le solveur par séparation d'opérateurs s'assemble à partir de sous-solveurs, qui sont des trait objects et ne se désérialisent pas : il n'a pas de spec non plus. Pour la même raison, le solveur creux désigné par une spec est toujours `FaerSparseSolver`. Le côté WHAT a ses propres spécifications, qui construisent un `Domain` à partir d'un fichier : voir [Persistance et configuration](Persistence-and-configuration#un-domaine-décrit-dans-un-fichier).
 
### Dense ou creux : un choix purement HOW
 
Chaque intégrateur implicite (`BackwardEuler`, `CrankNicolson`, `BDF2`) résout un système linéaire à chaque pas de Newton. Deux familles de solveurs coexistent derrière la même interface — `SparseLinearSolver`, trait frère du chemin dense, pas un sous-trait, suivant la même discipline de non-héritage que `FluxDivergenceOperator`/`DiscreteOperator` plus bas <sup>[[INV-5]](#invariants-architecture)</sup>. La sélection est explicite, jamais déduite de la taille du problème :
 
```rust
solver.with_sparse_solver(Box::new(FaerSparseSolver))
      .with_jacobian_bandwidth(scheme.stencil_radius()) // le HOW lit une propriété HOW
```
 
`jacobian_bandwidth` est affirmé par l'appelant, jamais relu depuis un `PhysicalModel` — la largeur de bande est une propriété du schéma numérique utilisé (`stencil_radius()`, voir [ci-dessous](#opérateurs-de-discrétisation-spatiale--inv-2)), pas de la physique elle-même <sup>[[INV-8]](#invariants-architecture)</sup>. Les trois intégrateurs implicites exposent les mêmes builders creux (`with_sparse_solver`, `with_sparse_threshold`, `with_jacobian_bandwidth`) ; pour `BDF2Solver`, le pas d'amorçage en Euler implicite passe par le même dispatch ([#133](https://github.com/biface/oxiflow/issues/133)).
 
### Newton itéré pour les intégrateurs implicites
 
`BackwardEuler`, `CrankNicolson` et `BDF2` résolvent tous les trois leur pas implicite via une unique boucle de convergence générique et partagée (`NewtonConvergence`, `JacobianStrategy`), configurée de façon identique pour les trois :
 
```rust
solver.with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs: 1e-8, tol_rel: 1e-6 })
      .with_jacobian_strategy(JacobianStrategy::ModifiedWithStagnationCheck { stagnation_ratio: 0.5 })
      .with_max_newton_iterations(20)
```
 
Le dispatch dense/creux ci-dessus reste entièrement agnostique à cette boucle — un pas de Newton appelle la résolution linéaire configurée, sans savoir laquelle il a obtenue.
 
### Dispatch GPU — la même discipline HOW, jusqu'au matériel
 
`src/solver/gpu/`, derrière la feature `gpu`, prolonge cette même posture d'un cran : quel *matériel* exécute l'algèbre linéaire se résout entièrement côté HOW, sans jamais toucher `PhysicalModel`/`Domain`/`Scenario`. Sélection de backend (`wgpu`, restreint à Vulkan/Metal/DX12 — aucune cible navigateur/mobile), dispatch (toujours actif dès la feature compilée — le flag lui-même est l'opt-in, contrairement au `parallel_threshold` configurable au runtime), et acquisition d'adaptateur (automatique, bloquante, `OxiflowError::GpuUnavailable` explicite en cas d'échec plutôt qu'un repli CPU silencieux) sont tous figés à la frontière de configuration du solveur — symétriquement à `jacobian_bandwidth`/`sparse_threshold` ci-dessus. La forme que doit avoir un tampon pour être transféré, et les raisons du choix de ce backend, sont dans [Champs vectoriels et préparation au GPU](Vector-fields-and-GPU#préparation-au-gpu).
 
---
 
<a name="opérateurs-de-discrétisation-spatiale--inv-2"></a>
## Opérateurs de discrétisation spatiale — INV-2
 
Un champ discrétisé ne porte jamais que des valeurs ponctuelles — échantillons nodaux ou moyennes de cellule. Calculer ce dont la physique a réellement besoin à partir de là — un gradient `∂u/∂x`, un laplacien `∂²u/∂x²`, ou le terme complet de divergence de flux `∇·F(u, ∇u)` de la forme canonique — exige un schéma d'approximation numérique ; aucune de ces grandeurs n'existe directement dans les données discrètes. C'est un problème de méthodes numériques en soi, antérieur à tout choix architectural : il existerait même dans un script monofichier sans le moindre trait.
 
Ce que l'architecture décide, en revanche, c'est comment organiser le code qui résout ce problème numérique — et c'est là que deux besoins réellement distincts apparaissent, pas un seul. Certaines grandeurs (`∂u/∂x`, `∂²u/∂x²`) sont une fonction pure du champ et du maillage : aucun paramètre physique n'entre jamais dans leur calcul, seul `dx` compte. D'autres — le terme complet `∇·F(u, ∇u)` — ont besoin de paramètres physiques (une vitesse d'advection, un coefficient de diffusion) potentiellement variables en espace ou en temps, c'est-à-dire de contexte. Reconnaître qu'il s'agit de deux problèmes distincts, plutôt que d'un trait unique générique forcé de couvrir les deux, c'est exactement ce que formalise INV-2 : la discrétisation spatiale est découplée du reste du moteur via deux traits **frères**, et un schéma n'est jamais appelé directement par un consommateur :
 
```mermaid
graph TD
    DO["DiscreteOperator\n∂u/∂x, ∂²u/∂x² bruts\naucun contexte requis"]
    FDO["FluxDivergenceOperator\n∇·F(u, ∇u) complet\nbesoin de paramètres physiques"]
    CC["ContextCalculator\n(ex. FDGradientCalculator)"]
    DM["DiscretizedModel&lt;Op&gt;"]
 
    DO -->|"consommé de façon transparente\n(DA-012)"| CC
    FDO -->|"branché directement\n(DA-038/039)"| DM
```
 
**`DiscreteOperator`** — grandeurs différentielles brutes (`∂u/∂x`, `∂²u/∂x²`) qui n'ont besoin ni de paramètres physiques ni d'accès au contexte ; `dx` provient uniquement du maillage. Consommé de façon transparente par `ContextCalculator` (ex. `FDGradientCalculator`) — un modèle déclare une variable de contexte requise sans jamais savoir quel schéma l'a produite ([DA-012](https://github.com/biface/oxiflow/issues/12)).
 
**`FluxDivergenceOperator`** — le terme complet `∇·F(u, ∇u)`, qui nécessite lui des paramètres physiques (vitesse d'advection, coefficient de diffusion) potentiellement variables en espace/temps. Porte `ctx: &ComputeContext` et `RequiresContext` directement sur `apply()`. Consommé par `DiscretizedModel<Op>` ([DA-038](https://github.com/biface/oxiflow/issues/92), [DA-039](https://github.com/biface/oxiflow/issues/95)).
 
**Critère de sélection pour un nouveau schéma :** a-t-il besoin d'un accès au contexte physique à chaque appel, ou se réduit-il à une différentiation locale à partir des seules données du maillage ? Le premier cas implémente `FluxDivergenceOperator` ; le second `DiscreteOperator`. Les deux sont frères, pas dans une relation de sous-trait — leurs signatures `apply()` divergent (avec/sans `ctx`), l'héritage n'aurait pas pu réutiliser proprement la méthode parente, et imposer `ctx` à chaque schéma FD (qui n'en a jamais besoin) a été rejeté ([DA-012](https://github.com/biface/oxiflow/issues/12), amendement 2).
 
| Type | Schéma | Trait | Jalon |
|---|---|---|---|
| `fd::UpwindGradient`, `fd::CenteredGradient`, `fd::CenteredLaplacian` | FD | `DiscreteOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `fv::FVCenteredFlux`, `fv::FVUpwindFlux` | FV | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `weno::WENO3`, `weno::WENO5` | WENO | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `limiters::LimitedFlux` (`MinMod`/`VanLeer`/`Superbee`) | MUSCL | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `adaptive::AdaptiveFlux` (mélange WENO3/limiteur, piloté par Péclet) | — | `FluxDivergenceOperator` | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) |
| `FiniteElement` | FEM P1/P2 | à définir | [v0.12.0](https://github.com/biface/oxiflow/milestone/27)/[v0.12.5](https://github.com/biface/oxiflow/milestone/37) (J12, [DT-052](https://github.com/biface/oxiflow/issues/153)/[DD-053](https://github.com/biface/oxiflow/issues/155)) |
 
### `DiscretizedModel<Op>` — brancher un schéma dans `PhysicalModel`
 
`DiscretizedModel<Op>` enveloppe un schéma `FluxDivergenceOperator` (FV, WENO) en un `PhysicalModel` ordinaire, ne retournant que la contribution `-∇·F(u, ∇u)` — le pendant spatial de la composition temporelle de `CompositeModel` ([DA-037](https://github.com/biface/oxiflow/issues/90)) <sup>[[INV-7]](#invariants-architecture)</sup>. `Op` est borné à `FluxDivergenceOperator`, pas à `DiscreteOperator` ([DA-038](https://github.com/biface/oxiflow/issues/92), amendement 2) : un schéma FD ne peut pas s'y brancher — c'est une erreur de compilation, pas un bug silencieux au runtime. Quand un vrai terme source existe, il se compose via `CompositeModel`, déjà livré, sans nouveau trait :
 
```rust
let full_model = CompositeModel::new(vec![
    Box::new(DiscretizedModel::new(scheme, mesh, "advection")),
    Box::new(my_source_model), // PhysicalModel ordinaire, S(u, x, t)
], "advection_reaction")?;
```
 
### `FluxBoundary` — fermeture du gabarit de calcul aux bords du domaine
 
Indépendamment de tout choix de trait, un schéma numérique sur un maillage fini à `n` nœuds se heurte à un second problème, tout aussi concret, à ses bords : un gabarit large (`WENO`) ou une reconstruction centrée-cellule (`FV`) a besoin de points voisins qui n'existent tout simplement plus au-delà du premier ou du dernier nœud, à moins que le domaine ne boucle sur lui-même. Tout schéma dont le gabarit dépasse un seul point rencontre ce problème — il n'a rien à voir avec le choix entre `DiscreteOperator` et `FluxDivergenceOperator`. `FluxBoundary` (`#[non_exhaustive]` — un point d'extension, pas un ensemble fermé) fait de la façon de refermer le gabarit un paramètre explicite du constructeur plutôt que d'en imposer une silencieusement :
 
| Variante | Comportement | Compromis |
|---|---|---|
| `Periodic` | Le domaine boucle sur lui-même | Conservation exacte (somme télescopique) — la seule variante nécessaire pour les premiers cas de validation |
| `Truncation` | Repli asymétrique (one-sided) aux cellules de bord | Rompt la propriété de conservation exacte de FV ([DD-042](https://github.com/biface/oxiflow/issues/100)) |
| `GhostCell` | Délègue à `BoundaryCondition::ghost_value` (méthode des images, [DD-042](https://github.com/biface/oxiflow/issues/100) amendement 1) | Exacte, mais exige que la BC référencée implémente `ghost_value` |
 
La condition de stabilité advective `|s|·dt/dx ≤ 1` n'est pas contrôlée par les schémas : elle relève des intégrateurs explicites ([DA-073](https://github.com/biface/oxiflow/issues/229)). Un schéma déclare seulement la plus grande vitesse d'onde `s` de son flux (`FluxDivergenceOperator::max_wave_speed`), que `DiscretizedModel` transmet par `PhysicalModel::max_wave_speed` ; Euler explicite et RK4 refusent un pas fixe au-delà de la limite, DoPri45 réduit son pas jusqu'à elle, et les intégrateurs implicites ne contrôlent rien — voir [Solveurs explicites](Explicit-solvers).
 
---
 
## Ordonnancement de la chaîne de calculateurs
 
À chaque appel à `build_calculator_chain`, l'ordre d'exécution des calculateurs est déterminé par un **algorithme hybride à deux chemins** ([DD-009](https://github.com/biface/oxiflow/issues/9)) :
 
```mermaid
graph TD
    A["build_calculator_chain()"] --> B{"un depends_on()\nnon vide ?"}
    B -->|Non| C["Chemin priorité\ntri stable par priority()\nO(n log n)"]
    B -->|Oui| D["Chemin Kahn\ntri topologique\n+ tiebreaker priorité"]
    D --> E{"cycle\ndétecté ?"}
    E -->|Oui| F["OxiflowError::\nCircularDependency"]
    E -->|Non| G["chaîne ordonnée"]
    C --> G
```
 
### Chemin priorité (fast path)
 
Lorsqu'aucun calculateur ne déclare un `depends_on()` non vide, les calculateurs sont triés par `priority()` croissant (tri stable). C'est le chemin par défaut — aucun graphe n'est construit. Un ordre total par priorité ne peut pas contenir de cycle.
 
Plages de priorité recommandées :
 
| Plage | Usage |
|---|---|
| 0–49 | Valeurs qui ne lisent que l'état ou le temps : les variables système (`Time`, `TimeStep`, injectées directement par le solveur, ou fournies par `TimeCalculator`/`TimeStepCalculator` à 0) et les dérivées de l'état aux différences finies (`FDGradientCalculator`, `FDLaplacianCalculator`, à 10) |
| 50–99 | Fournisseurs de données externes (conditions expérimentales, constantes physiques) : `ExternalTabulated`, `CoefficientField` |
| 100+ | Quantités dérivées (valeur par défaut) : `TrapezoidalIntegral` |

Ce que calcule chacun de ces calculateurs est décrit dans [Calculateurs de contexte](Context-calculators#French).
 
### Chemin Kahn (tri topologique)
 
Dès qu'un calculateur déclare un `depends_on()` non vide, l'algorithme de Kahn s'applique sur le graphe de dépendances complet :
 
- Pour chaque calculateur C déclarant `depends_on: [X]`, une arête est tracée de **chaque** calculateur fournissant X vers C. Plusieurs fournisseurs de X produisent plusieurs arêtes — tous doivent précéder C.
- Les variables built-in (`Time`, `TimeStep`) déclarées dans `depends_on()` sont **ignorées** lors de la construction du graphe : elles sont toujours disponibles dans `ComputeContext` avant l'exécution de la chaîne.
- Au sein de chaque tier topologique (nœuds dont tous les prédécesseurs sont résolus), les calculateurs sont triés par `priority()` croissant.
- Un cycle retourne `OxiflowError::CircularDependency(ContextVariable)` en nommant la variable impliquée.
```mermaid
graph LR
    TC["TimeCalculator\npriorité : 0"]
    GC["GradientCalculator\npriorité : 10\ndepends_on : []"]
    FC["FluxCalculator\npriorité : 150\ndepends_on : [Gradient]"]
    PM["PhysicalModel\nlit le contexte"]
 
    TC -->|"Time → Scalar(t)"| CTX["ComputeContext"]
    GC -->|"Gradient → VectorField(∇u)"| CTX
    FC -->|"Flux → VectorField(F)"| CTX
    GC --> FC
    CTX -->|"compute_physics(u, ctx)"| PM
```
 
### Limite pratique sur le nombre de calculateurs
 
La construction du graphe est en O(n² · d), où n est le nombre de calculateurs et d le nombre moyen de dépendances déclarées. Le tri à l'intérieur de chaque tier ajoute O(n² log n) dans le pire cas (graphe entièrement séquentiel).
 
Ces complexités sont acceptables en pratique car **le nombre de calculateurs dans un moteur de simulation est structurellement borné**. Un scénario physiquement riche en enregistre typiquement 20 à 30 : gradients spatiaux, flux, températures, viscosités, termes sources, isothermes d'adsorption. Atteindre 100 calculateurs constituerait un signal d'alerte architectural — cela indiquerait que les responsabilités ne sont pas correctement séparées, ou que des quantités qui devraient être calculées dans `PhysicalModel` fuient dans la chaîne de calculateurs.
 
La limite de bon fonctionnement est donc **n ≤ 100 calculateurs**. Au-delà, l'algorithme reste correct mais son coût quadratique devient mesurable. Si cette limite devait être approchée, deux améliorations ciblées suffiraient sans modifier l'interface : remplacer la file triée par un `BinaryHeap` (O(log n) par opération) et pré-indexer `provides → Vec<usize>` pour rendre la construction du graphe en O(n · d).
 
---
 
## Ordre d'exécution contractuel
 
L'ordre suivant est imposé. Y déroger produit des résultats silencieusement incorrects : une condition aux limites appliquée après les calculateurs les laisse lire un état non contraint, une dérivée laissée libre en un nœud contraint laisse l'intégrateur le déplacer. L'ordre joue à deux niveaux, parce qu'un intégrateur évalue $`\partial u / \partial t`$ plus d'une fois par pas : une fois pour Euler explicite, à chaque étage d'une méthode de Runge–Kutta, à chaque itération de Newton d'une méthode implicite ([DD-070](https://github.com/biface/oxiflow/issues/200)).

**À chaque évaluation de $`\partial u / \partial t`$ :**

1. les calculateurs qui fournissent ce que requièrent les conditions aux limites, avec les calculateurs dont ils dépendent ;
2. les conditions aux limites, appliquées à l'état évalué ;
3. les autres calculateurs, dans l'ordre de la chaîne, qui lisent donc l'état contraint ;
4. `compute_physics(u, ctx)` ;
5. la dérivée mise à zéro aux nœuds que déclarent les conditions aux limites, pour que ni l'intégrateur ni une itération de Newton ne les déplacent.

**À chaque pas :**

1. un intégrateur explicite contrôle son pas contre la limite advective, tirée de la vitesse d'onde que déclare le modèle sur l'état de début de pas et calculée avec la première évaluation ([DA-073](https://github.com/biface/oxiflow/issues/229)) : Euler explicite et RK4 refusent un pas fixe plus grand, DoPri45 raccourcit son pas ; les intégrateurs implicites ne contrôlent pas ;
2. l'intégrateur combine ses évaluations en l'état en $t + \Delta t$ ;
3. les conditions aux limites sont appliquées à cet état, en $t + \Delta t$ ;
4. dans un calcul multi-domaine, une fois que tous les domaines ont fait leur pas, les couplages, dans l'ordre de déclaration ;
5. `check_finite` : une valeur NaN ou infinie arrête le calcul sur `SolverDivergence` ;
6. l'état est sauvegardé tous les `save_every` pas.

L'état initial passe par l'étape 3 avant d'être sauvegardé : chaque état sauvegardé satisfait donc les conditions aux limites.

```mermaid
flowchart TD
    S["état u en t"] --> A["intégrateurs explicites :\ncontrôle advectif (DA-073)"]
    A --> E
    subgraph E["chaque évaluation de du/dt"]
        direction TB
        E1["calculateurs des BC"] --> E2["conditions aux limites"]
        E2 --> E3["autres calculateurs"]
        E3 --> E4["compute_physics(u, ctx)"]
        E4 --> E5["du/dt = 0 aux nœuds contraints"]
    end
    E --> I["l'intégrateur combine → u en t + dt"]
    I --> B["conditions aux limites en t + dt"]
    B --> C["MD seulement : couplages, dans l'ordre de déclaration"]
    C --> F["check_finite"]
    F --> V["sauvegarde tous les save_every pas"]
```
 
`compute_physics()` est appelée de façon uniforme, quelle que soit la famille spatiale qui l'a produite : un modèle basé FD lit des gradients pré-calculés depuis `ctx` (alimentés par un calculateur adossé à un `DiscreteOperator`, invisible à ce point d'appel), tandis qu'un modèle basé FV/WENO *est* un `DiscretizedModel<Op>` qui calcule `∇·F` directement à l'intérieur de `compute_physics()`. Le solveur ne distingue jamais les deux.
 
---
 
## Maillage — INV-1 et hiérarchie de modules
 
```
src/mesh/
├── mod.rs              ← trait Mesh + re-exports publics
├── spec.rs             ← MeshSpec, description sérialisable du maillage ([#108](https://github.com/biface/oxiflow/issues/108))
├── structured/
│   └── mod.rs          ← UniformGrid1D (v0.1.0)
└── unstructured/       ← RÉSERVÉ [v0.11.0](https://github.com/biface/oxiflow/milestone/26) (J11, [DA-049](https://github.com/biface/oxiflow/issues/150)/[DD-050](https://github.com/biface/oxiflow/issues/151))
```
 
Aucune API publique n'expose `dx`, `nx` ou des indices bruts <sup>[[INV-1]](#invariants-architecture)</sup>. Toute référence spatiale passe par le trait `Mesh` ([Interface d'abstraction du maillage](https://github.com/biface/oxiflow/issues/7), [organisation du module de maillage](https://github.com/biface/oxiflow/issues/56)).
 
---
 
## ContextValue — deux axes orthogonaux
 
| Axe | Variant | Actif | 
|---|---|---|
| Objet ponctuel rang 0 | `Scalar(f64)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Flag logique | `Boolean(bool)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Objet ponctuel rang 1 | `Vector(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Tenseur ponctuel rang 2 | `Matrix(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Champ nodal scalaire | `ScalarField(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Champ nodal vectoriel | `VectorField(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Tenseur rang 4 | `Tensor4` | [Differential-algebraic system of equations & Navier Stokes](https://github.com/biface/oxiflow/milestone/29), [DD-057](https://github.com/biface/oxiflow/issues/159) |
| Champ de tenseurs | `TensorField` | [Differential-algebraic system of equations & Navier Stokes](https://github.com/biface/oxiflow/milestone/29), [DD-057](https://github.com/biface/oxiflow/issues/159) |
 
Les tenseurs de rang supérieur à 4 ne sont pas dans le périmètre des travaux. Ils peuvent faire l'objet d'un apport en tierce partie dans des cadres d'exécution dédiés.
 
La façon dont un tenseur change quand les coordonnées changent appartient à `DiscreteOperator` <sup>[[INV-2]](#invariants-architecture)</sup>, pas au conteneur de données. Un tenseur d'ordre 2 $D$ (une diffusivité anisotrope, par exemple, un tableau $`D_{kl}`$ dont les deux indices $k$ et $l$ parcourent les directions de l'espace) exprimé dans de nouvelles coordonnées devient

```math
D'_{ij} = \sum_{k} \sum_{l} J_{ik} \cdot D_{kl} \cdot J_{jl}
```

où $`J_{ik}`$, la matrice jacobienne du changement de coordonnées, dit de combien varie la nouvelle coordonnée $i$ quand l'ancienne coordonnée $k$ varie. En notation matricielle, $`D' = J \cdot D \cdot J^\top`$, l'exposant $\top$ (transposée) échangeant les lignes et les colonnes de $J$. Un opérateur d'éléments finis applique cette formule pour envoyer une cellule de référence sur chaque cellule du maillage ; le conteneur ne fait que stocker les nombres.
 
---
 
<a name="invariants-architecture"></a>
## Invariants d'architecture

Ces huit invariants contraignent la structure du code : les traits, l'API publique et la séparation entre WHAT et HOW. Un écart se voit à la compilation ou à la revue d'API. INV-1 à INV-4 sont les garanties de compatibilité future avec la méthode des éléments finis, celles que la documentation du crate présente comme telles ; INV-5 à INV-8 sont des principes transverses que les décisions de conception ont appliqués à plusieurs reprises.
 
| INV | Garantie | Actif depuis | À implémenter |
|---|---|---|---|
| INV-1 | Pas de `dx`/`nx` dans l'API publique | [v0.1.0](https://github.com/biface/oxiflow/milestone/12) | |
| INV-2 | Intégrateurs découplés du schéma spatial — voir [Opérateurs de discrétisation spatiale](#opérateurs-de-discrétisation-spatiale--inv-2) | [v0.5.0](https://github.com/biface/oxiflow/milestone/16) | |
| INV-3 | Couplage inter-domaines uniquement via `CouplingOperator` | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) | |
| INV-4 | Tous les traits publics sont object-safe | | [v0.30.0](https://github.com/biface/oxiflow/milestone/20) (J30, [DA-017](https://github.com/biface/oxiflow/issues/17)) ; point de contrôle de l'object-safety à [v0.20.0](https://github.com/biface/oxiflow/milestone/19) (J20, [DQ-063](https://github.com/biface/oxiflow/issues/165)) |
| INV-5 | Format de système linéaire explicite — tout trait représentant un système linéaire déclare son format concret dans sa propre signature (dense, creux, bloc point-selle) ; aucune conversion implicite entre formats à l'intérieur d'un même trait — voir [Dense ou creux : un choix purement HOW](#dense-ou-creux--un-choix-purement-how) | [v0.6.0](https://github.com/biface/oxiflow/milestone/22) | |
| INV-6 | Localité de `Mesh` — `Mesh` suppose une structure de voisinage locale ; un type sans relation de voisinage locale (base spectrale) ne doit pas implémenter `Mesh` en totalité, seules les parties réellement indépendantes de la localité via un ancêtre commun minimal | - | [v0.19.0](https://github.com/biface/oxiflow/milestone/34) (J19) |
| INV-7 | Couplage spatial (INV-3) ≠ couplage temporel/d'opérateur — `CouplingOperator` est réservé au couplage inter-domaines ; la composition séquentielle sur un même état (splitting d'opérateurs) ou le couplage vitesse-pression sont des familles cousines, jamais portées par `CouplingOperator` | [v0.4.0](https://github.com/biface/oxiflow/milestone/15) | |
| INV-8 | Aucune préoccupation HOW sur un type WHAT — `PhysicalModel`/`Domain`/`Scenario`/`BoundaryCondition` ne portent jamais un champ de niveau HOW (largeur de bande de Jacobien, seuil de dispatch GPU, tolérance de solveur) ; toute configuration HOW passe par la configuration du solveur | [v0.6.0](https://github.com/biface/oxiflow/milestone/22) | |

<a name="invariants-optimisation"></a>
## Invariants d'optimisation

Ces invariants contraignent la forme concrète des données numériques, pas la structure du code. Un écart compile et s'exécute ; il coûterait une rupture d'API le jour où les données passeraient sur un GPU. Ils ont été décidés par [DA-026](https://github.com/biface/oxiflow/issues/73), avant la feature `gpu` ([DT-045](https://github.com/biface/oxiflow/issues/128)), pour qu'aucune structure publiée avant le GPU n'ait à changer pour devenir transférable.

| INV | Garantie | Actif depuis |
|---|---|---|
| INV-GPU-1 | Mémoire contiguë — les buffers numériques (vecteurs d'état, matrices de flux, matrices de rigidité) sont des stockages denses contigus : `DVector`/`DMatrix`, ou les `SVector`/`SMatrix` de taille fixe pour les petits buffers par nœud ([DD-051](https://github.com/biface/oxiflow/issues/152), [DD-057](https://github.com/biface/oxiflow/issues/159)) ; les conteneurs d'orchestration (`Vec<Box<dyn PhysicalModel>>`, les tables indexées de `MultiDomainState`) en sont exemptés | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-2 | Dimensions explicites — toute structure qui porte un buffer numérique expose ses dimensions (nœuds, composantes, forme) à part ; un shader ne peut pas les déduire de la taille brute d'un buffer | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-3 | Pas de trait objects dans le cœur numérique — `Box<dyn …>`, `Arc<dyn …>` et références sont admis dans les couches d'orchestration, jamais dans un buffer de calcul | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-4 | Layout mémoire documenté — le layout column-major de `nalgebra` (WGSL est row-major) est indiqué dans la rustdoc de chaque structure candidate ; une transposition éventuelle se fait à la frontière GPU, jamais dans le type de données | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |
| INV-GPU-5 | Annotation `GPU-READY` — `// GPU-READY: bytemuck::Pod candidate` sur chaque type destiné à être transféré, contrat de conception et non dépendance de compilation | [v0.3.0](https://github.com/biface/oxiflow/milestone/14) |

**Revue d'optimisation.** Toute décision qui introduit un nouveau conteneur numérique ou un nouveau site de dispatch, à chaque jalon de [v0.11.0](https://github.com/biface/oxiflow/milestone/26) à [v0.20.0](https://github.com/biface/oxiflow/milestone/19), consigne une revue en trois points ([DQ-047](https://github.com/biface/oxiflow/issues/132), amendement 1) :

1. les cinq invariants ci-dessus ;
2. la compatibilité avec le chemin creux : le nouveau système linéaire déclare son format, dense, en bande ou par blocs, comme l'exige [INV-5](#invariants-architecture) ;
3. le dispatch : dispatch GPU ([DT-045](https://github.com/biface/oxiflow/issues/128)), et dispatch parallèle CPU selon les principes de [DA-048](https://github.com/biface/oxiflow/issues/140) : le seuil est un réglage côté HOW du site qui l'utilise ([INV-8](#invariants-architecture)), chaque format garde son propre site de dispatch (INV-5).

Le choix entre une résolution dense et une résolution en bande se partage donc en deux : déclarer le format relève de l'architecture (INV-5), le choisir selon la taille relève d'un réglage d'optimisation (`sparse_threshold`, `jacobian_bandwidth`, voir [Dense ou creux](#dense-ou-creux--un-choix-purement-how)).
 
---
 
## Index des décisions de design
 
Voir [issues GitHub — type: decision](https://github.com/biface/oxiflow/issues?q=label%3A%22type%3A+decision%22)
