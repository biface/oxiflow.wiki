# Architecture principles
 
🇬🇧 English | [🇫🇷 Français](Architecture-FR)
 
---
 
## Separation: What and how…
 
The oxiflow development model enforces a strict three-pole separation:
 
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
It declares the variables it needs (trait `RequiresContext`) and computes the time derivative $∂u/∂t$ at each time step via `compute_physics()`. It is the concrete implementation of a physical domain (chromatography, heat transfer, etc.).
 
**`ContextCalculator`** — The context provider.
It produces a `ContextValue` (scalar, vector, nodal field…) from the current simulation state. Calculators are chained by the solver in topological order: each calculator may depend on the result of another.
 
**`Solver`** — The orchestrator.
It receives a `Scenario` and a `SolverConfiguration`, runs the time loop, and produces a `SimulationResult`. It has no knowledge of the physics: it only knows in what order to call the components.
 
### The two linking elements
 
**`Scenario`** — *What to solve.*
Aggregates one or more `Domain` (model, mesh, boundary conditions). It validates the consistency of the problem before solving and exposes the context requirements across all domains.
 
**`SolverConfiguration`** — *How to solve it.*
Groups the time configuration (`TimeConfiguration`), the choice of integrator (`IntegratorKind`), and the list of `ContextCalculator` instances provided by the user. It is the control panel that the solver consults to orchestrate each time step.
 
---
 
## Scenario — from single-domain to multi-domain
 
`Scenario` is designed for multi-domain from the very first milestone. The single-domain case ([Core Architecture](https://github.com/biface/oxiflow/milestone/12)) is the degenerate case: a single `Domain` in the vector. Domain coupling[^inv3] is introduced from v0.3.0 onwards.
 
```
Scenario
├── domains: Vec<Domain>           ← 1 domain at v0.1.0, N domains from v0.3.0
│   └── Domain
│       ├── id: DomainId           ← unique identifier (Hash + Eq)
│       ├── model: Box<dyn PhysicalModel>
│       ├── mesh:  Box<dyn Mesh>
│       └── boundary_conditions    (reserved v0.2.0)
├── couplings: Vec<CouplingOp>     (reserved v0.3.0, INV-3)
├── interfaces: Vec<Interface>     (reserved v0.3.0)
└── t_start: f64
```
 
### Chaining in multi-domain mode
 
In multi-domain mode, domains are not independent: they exchange information at interfaces. The chaining follows a contractual protocol:
 
```mermaid
sequenceDiagram
    participant S as Solver
    participant D1 as Domain 1
    participant D2 as Domain 2
    participant COP as CouplingOperator
 
    loop each step dt
        S->>D1: context_calculators → compute_physics
        S->>D2: context_calculators → compute_physics
        S->>COP: exchange(interface, D1.state, D2.state)
        note over COP: flux · continuity · constraint
        S->>D1: apply coupling flux
        S->>D2: apply coupling flux
        S->>D1: integrate → u_next
        S->>D2: integrate → u_next
    end
```
 
**Requirement aggregation.** `Scenario::context_requirements()` walks all domains, collects `required_variables()` from each physical model (and, from v0.2.0, from each boundary condition), and deduplicates. The solver verifies that the calculators supplied in `SolverConfiguration` cover all requirements before starting the loop.
 
**Validation.** `Scenario::validate()` detects inconsistencies before execution: incompatible meshes, duplicate domain identifiers, unmet context requirements. An explicit `OxiflowError` is returned to the caller rather than silently incorrect results.
 
**Ergonomic helpers.**
Unifying single- and multi-domain scenarios into one type avoids the need for a separate `MultiDomainScenario` struct and eliminates a breaking API change at v0.3.0. The initial implementation cost is marginally higher, but pays off across subsequent milestones. Helper functions cover common single-domain usage without verbosity:
 
```rust
// v0.1.0 — single domain, t_start = 0
Scenario::single(model, mesh)
 
// v0.1.0 — with a custom start time
Scenario::single_from(model, mesh, t_start)
 
// v0.2.0 — add boundary conditions
scenario.with_bcs(bcs)
 
// v0.3.0 — add a coupling operator
scenario.with_coupling(op)
```
 
---
 
## SolverConfiguration — the solver control panel
 
`SolverConfiguration` is the interface between the user and the resolution algorithm. It answers three questions: *how far* to simulate, *how* to integrate, *with what context*.
 
```rust
pub struct SolverConfiguration {
    pub time:        TimeConfiguration,               // how far and at what step
    pub integrator:  IntegratorKind,                  // Euler, RK4, DoPri45 (v0.4.0)…
    pub calculators: Vec<Box<dyn ContextCalculator>>, // user-supplied context
}
 
pub struct TimeConfiguration {
    pub t_end:        f64,
    pub step_control: StepControl,    // Fixed { dt } at v0.1.0, Adaptive at v0.4.0
    pub save_every:   Option<usize>,  // output sub-sampling
}
```
 
**Calculator chain.** The solver executes calculators in topological order (dependencies resolved at initialization). Each calculator produces a `ContextValue` keyed by a `ContextVariable` — a `Hash + Eq` key that serves as the shared vocabulary between `PhysicalModel` and `ContextCalculator`.
 
```mermaid
graph LR
    TC["TimeCalculator\n(built-in)"]
    GC["GradientCalculator\n(user-supplied)"]
    PM["PhysicalModel\nreads context"]
 
    TC -->|"ContextVariable::Time → Scalar(t)"| CTX["ComputeContext"]
    GC -->|"ContextVariable::Gradient → VectorField(∇u)"| CTX
    CTX -->|"compute_physics(u, ctx)"| PM
```
 
**No exposed `dx`/`nx`.** Spatial discretisation details (grid spacing, node count) remain internal to `ContextCalculator` implementations and the `Mesh`. No public API of `SolverConfiguration` exposes these quantities[^inv1].
 
---
 
## Contractual execution order
 
At each time step, the following order is mandatory. Deviating from it produces silently incorrect results:
 
```mermaid
sequenceDiagram
    participant S as Solver
    participant CTX as ComputeContext
    participant BC as Boundary conditions (v0.2.0)
    participant M as PhysicalModel
    participant I as Integrator
 
    loop each step dt
        S->>CTX: calculators → topological order
        S->>BC: apply(u, ctx)
        S->>M: compute_physics(u, ctx) → du/dt
        S->>I: integrate(du/dt, dt) → u_next
    end
```
 
---
 
## Mesh — INV-1 and module hierarchy
 
```
src/mesh/
├── mod.rs              ← Mesh trait + public re-exports
├── structured/
│   └── mod.rs          ← UniformGrid1D (v0.1.0)
└── unstructured/       ← RESERVED v2.0.0 (FEM)
```
 
No public API exposes `dx`, `nx`, or raw indices[^inv1]. All spatial references go through the `Mesh` trait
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
| Rank-4 tensor | `Tensor4` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
| Tensor field | `TensorField` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
 
Tensors of rank higher than 4 are outside the project scope. They may be contributed by third-party execution frameworks.
 
Covariant transformation semantics (`D'_ij = J_ik · D_kl · J_jl^T`) belong to `DiscreteOperator` (INV-2, v0.5.0), not to the data container.
 
---
 
## FEM invariants
 
| INV | Guarantee | Active from |
|---|---|---|
| INV-1 | No `dx`/`nx` in the public API | v0.1.0 |
| INV-2 | Integrators decoupled from the spatial scheme | v0.5.0 |
| INV-3 | Cross-domain coupling only via `CouplingOperator` | v0.3.0 |
| INV-4 | All public traits are object-safe | v2.0.0 |
 
---
 
## Design decision index
 
See [GitHub issues — type: decision](https://github.com/biface/oxiflow/issues?q=label%3A%22type%3A+decision%22)
 
[^inv1]: INV-1 — No `dx`/`nx` in the public API (active from v0.1.0).
[^inv3]: INV-3 — Cross-domain coupling only via `CouplingOperator` (active from v0.3.0).