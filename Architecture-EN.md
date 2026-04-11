# Architecture - Principles
 
🇬🇧 English | [🇫🇷 Français](Architecture-FR)
 
---
 
## WHAT / HOW separation
 
oxiflow enforces a strict three-pole separation:
 
```mermaid
graph TD
    PM["PhysicalModel\n(declares)"]
    CC["ContextCalculator\n(computes)"]
    SV["Solver\n(orchestrates)"]
    SC["Scenario\n— WHAT pole —"]
    CF["SolverConfiguration\n— HOW pole —"]
    SR["SimulationResult"]
 
    PM -->|contains| SC
    CC -->|contains| CF
    SV -->|receives| SC
    SV -->|receives| CF
    SV -->|produces| SR
```
 
| Pole | Type | Responsibility |
|---|---|---|
| WHAT | `Scenario` | Problem declaration: model, mesh, BCs, domains |
| HOW | `SolverConfiguration` | Solving parameters: integrator, step control, calculators |
| Execution | `Solver` | Orchestrates the time integration loop |
 
---
 
## Five components
 
```mermaid
graph TD
    subgraph "Shared vocabulary — src/context/"
        CV["ContextVariable\nHash+Eq key\n#[non_exhaustive]"]
        CVL["ContextValue\n6 active variants\n#[non_exhaustive]"]
        ERR["OxiflowError\n7 typed variants"]
        RC["RequiresContext\ntrait"]
    end
 
    subgraph "Actors"
        PM["PhysicalModel\ndeclares · computes"]
        CALC["ContextCalculator\nprovides · computes"]
        SOL["Solver\norchestrates"]
    end
 
    subgraph "WHAT — Scenario"
        DOM["Domain\nid · model · mesh"]
        SCEN["Scenario\nVec<Domain>"]
    end
 
    subgraph "HOW — SolverConfiguration"
        TC["TimeConfiguration\nt_end · StepControl"]
        CFG["SolverConfiguration\ntime · integrator · calculators"]
    end
 
    PM -->|RequiresContext| SCEN
    CALC -->|Vec<Box<dyn>>| CFG
    SOL -->|solve| SCEN
    SOL -->|solve| CFG
```
 
---
 
## Contractual execution order
 
Each time step must follow this order. Deviating produces silently incorrect results.
 
```mermaid
sequenceDiagram
    participant S as Solver
    participant CH as chain.rs
    participant CTX as ComputeContext
    participant BC as BoundaryConditions (J2)
    participant M as PhysicalModel
    participant I as Integrator
 
    S->>CH: build_calculator_chain()
    CH-->>S: ordered chain ✓ or MissingCalculator ✗
 
    loop each time step dt
        S->>CTX: calculators → topological order
        S->>BC: apply(u, ctx)
        S->>M: compute_physics(u, ctx) → du/dt
        S->>I: integrate(du/dt, dt) → u_next
    end
    S-->>S: SimulationResult
```
 
---
 
## Mesh — INV-1 and module hierarchy
 
```
src/mesh/
├── mod.rs              ← Mesh trait + public re-exports
├── structured/
│   └── mod.rs          ← UniformGrid1D (J1)
└── unstructured/       ← RESERVED J7 (FEM)
```
 
No public API exposes `dx`, `nx`, or raw node indices.
All spatial access goes through the `Mesh` trait (DD-007, DD-019).
 
---
 
## ContextValue — two orthogonal axes
 
| Axis | Variant | Active |
|---|---|---|
| Pointwise rank 0 | `Scalar(f64)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Logical flag | `Boolean(bool)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Pointwise rank 1 | `Vector(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Pointwise rank 2 | `Matrix(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Nodal scalar field | `ScalarField(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Nodal vector field | `VectorField(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Rank-4 tensor | `Tensor4` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
| Rank-2 tensor field | `TensorField` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
 
Tensors over rank 4 are not in the secope of this work but may be indtroduced in third-party frameworks.
 
---
 
## Design decision index
 
See [GitHub issues — type: decision](https://github.com/biface/oxiflow/issues?q=label%3A%22type%3A+decision%22)