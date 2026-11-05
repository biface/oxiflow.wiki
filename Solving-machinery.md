<a name="English"></a>
# Solving machinery

🇬🇧 English | [🇫🇷 Français](#French)

[Implicit solvers](Implicit-solvers#English) writes each implicit step as a residual to cancel, $`\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{0}`$, and solves it with Newton's method. This page looks inside that resolution: what one Newton iteration actually computes, what it costs, how oxiflow decides to stop, and how the cost is brought down. It applies identically to Backward Euler, Crank–Nicolson and BDF2.

- [The subject and its vocabulary](#the-subject-and-its-vocabulary)
- [Anatomy of one Newton iteration](#anatomy-of-one-newton-iteration)
- [Deciding when to stop](#deciding-when-to-stop)
- [The Jacobian and how it is computed](#the-jacobian-and-how-it-is-computed)
- [Recompute the Jacobian or keep it?](#recompute-the-jacobian-or-keep-it)
- [Exploiting the band structure](#exploiting-the-band-structure)
- [How oxiflow runs the loop](#how-oxiflow-runs-the-loop)
- [Dense or banded system](#dense-or-banded-system)
- [Computing the Jacobian in parallel](#computing-the-jacobian-in-parallel)
- [Where the settings come from](#where-the-settings-come-from)
- [When Newton does not converge](#when-newton-does-not-converge)

---

## The subject and its vocabulary

All three implicit integrators lead, at each step, to the same equation (see [Implicit solvers](Implicit-solvers#English)):

```math
\mathbf{R}(\mathbf{u}) = \alpha \cdot (\mathbf{u} - \mathbf{u}^{*}) - c \cdot \mathbf{f}(\mathbf{u}, t^{n+1}) = \mathbf{0}
```

where $\mathbf{u}$ gathers the $N$ unknowns of the step (one per node, or $d$ per node for a state with $d$ components), and $\alpha$, $c$, $`\mathbf{u}^{*}`$ are known. Newton's method approaches the solution by successive corrections. The words below are used throughout the page:

| Term | Meaning |
|---|---|
| **estimate** $`\mathbf{u}_k`$ | the current approximation of $\mathbf{u}^{n+1}$; the first one is $`\mathbf{u}_0 = \mathbf{u}^n`$ |
| **iteration** | one pass of the loop: from $`\mathbf{u}_k`$, compute a correction and the next estimate $`\mathbf{u}_{k+1}`$ |
| **correction** $`\delta\mathbf{u}_k`$ | the change applied to the estimate, $`\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k`$ |
| **residual** $`\mathbf{R}(\mathbf{u}_k)`$ | by how much the estimate fails to satisfy the equation; zero at the solution |
| **Jacobian** $J$ | the matrix of the derivatives of $\mathbf{f}$: entry $`J_{ij}`$ says how much $`f_i`$ changes when unknown $`u_j`$ changes |
| **assembly** | computing $J$ and building from it the matrix $`\alpha \cdot I - c \cdot J`$ of the linear system |
| **factorisation** | the expensive part of solving a linear system: rewriting its matrix as a product of two triangular matrices, which are then solved cheaply |
| **convergence** | the estimates getting closer and closer to the solution |
| **tolerance** | the error accepted: below it, the estimate is good enough and the loop stops |
| **budget** | the maximum number of iterations allowed in one step; once spent, the step fails |

## Anatomy of one Newton iteration

One iteration does four things:

1. **Evaluate the residual** at the estimate. It takes one evaluation of $\mathbf{f}$, the model's `compute_physics`.
2. **Assemble the matrix** $`A = \alpha \cdot I - c \cdot J(\mathbf{u}_k)`$. Computing $J$ is the costly part, as the section on the Jacobian shows.
3. **Solve the linear system** $`A \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)`$ for the correction.
4. **Update** the estimate, $`\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k`$, and test whether to stop.

**Why the linear solve is costly.** Solving a linear system means eliminating the unknowns one after the other (Gaussian elimination). Eliminating one unknown updates every remaining entry of the matrix, up to $N^2$ of them, and this is repeated for each of the $N$ unknowns: of the order of $N^3$ operations for a *dense* matrix, where every entry may be nonzero. At 1,000 unknowns, $N^3$ is already a billion operations per iteration.

**The LU factorisation.** A matrix is **triangular** when all its entries on one side of the diagonal are zero: *lower* triangular if the nonzeros are on and below the diagonal, *upper* triangular if they are on and above it. A system with a triangular matrix is solved by **substitution**: with a lower triangular matrix, the first equation contains a single unknown, the second contains that one and one new unknown, and so on, so the unknowns come out one at a time, in about $N^2$ operations in all. Gaussian elimination amounts to writing the matrix as the product $A = L \cdot U$ of a lower triangular matrix $L$ and an upper triangular one $U$; this is the **LU factorisation**, and it carries the $N^3$ cost. Once it is done, $`A \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)`$ is solved as two triangular systems, first $`L \cdot \mathbf{y} = -\mathbf{R}(\mathbf{u}_k)`$, then $`U \cdot \delta\mathbf{u}_k = \mathbf{y}`$, for about $N^2$ operations. A factorisation can therefore be reused for several right-hand sides, as long as the matrix does not change.

So two quantities drive the cost of a step: how many evaluations of $\mathbf{f}$ the Jacobian takes, and how expensive the factorisation is. The rest of the page shows how each is reduced.

## Deciding when to stop

**What is measured.** After each correction, two numbers say how far the loop still is from the solution:

- the size of the **residual** $`\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert`$: how badly the new estimate satisfies the equation;
- the size of the **correction** $`\lVert \delta\mathbf{u}_k \rVert`$: how much the estimate has just moved.

The double bars denote the *norm* of a vector, a single number measuring its size; oxiflow uses the Euclidean norm, the square root of the sum of the squared components.

**What it is compared with.** Each measure is compared with a tolerance made of two parts:

```math
\text{tol} = \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert
```

The relative part, proportional to the size of the state, makes the test independent of units: a concentration of $10^3$ and one of $10^{-3}$ are judged on the same number of significant digits. The absolute part takes over when the state is close to zero, where a purely relative tolerance would demand an impossible precision.

**Where the tolerance acts.** The tolerance appears in one place only: the test that ends the loop. After each correction, the loop checks

```math
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert < \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert
```

(and, depending on the criterion chosen, the same inequality on $`\lVert \delta\mathbf{u}_k \rVert`$). If it holds, $`\mathbf{u}_{k+1}`$ is taken as $\mathbf{u}^{n+1}$; otherwise another correction is computed. The tolerance never changes how a correction is computed — the linear system, the Jacobian, the update stay the same — it only decides *when* to stop correcting, hence how exactly the returned state satisfies the step equation.

**What the tolerance means for the state.** The residual is not the error on the state, but it controls it. Near the solution, the residual is the linear system's matrix applied to the error: $`\mathbf{R}(\mathbf{u}_{k+1}) \approx (\alpha \cdot I - c \cdot J) \cdot \mathbf{e}`$, where $`\mathbf{e} = \mathbf{u}_{k+1} - \mathbf{u}^{n+1}`$. For a problem whose modes decay (the eigenvalues $\lambda$ of $J$ have a negative real part), each mode of $\mathbf{e}$ is multiplied by $`\alpha - c \cdot \lambda`$, whose magnitude is at least $\alpha$: the error left on the state is at most of the order of the residual divided by $\alpha$ ($\alpha$ is 1 or 3/2). A tolerance of $`10^{-5}`$ therefore leaves an error of at most about $`10^{-5}`$ on $\mathbf{u}^{n+1}$, in the units of $\mathbf{u}$.

**Choosing it.** That stopping error adds to the time-integration error of the step. A tolerance too loose lets it dominate, and the order of the integrator is lost; a tolerance too tight costs iterations for a precision the time step does not deliver anyway, and below the finite-difference floor (next section) it cannot be reached at all and the step fails. A good tolerance sits well below the time-integration error but above that floor.

**Three criteria.** The loop can stop when the residual is small (the equation is satisfied), when the correction is small (the estimate no longer moves), or when both are. A small residual is the direct criterion. A small correction is useful in one situation explained below: when rounding errors keep the residual above a floor while the estimate has in fact stopped changing.

**Why a budget.** If the estimates do not converge — a time step too large, a starting estimate too far from the solution — the loop could run forever or drift. The budget caps the number of iterations. When it is spent without meeting the criterion, the step **fails** with an error rather than return a state that does not satisfy the equation.

## The Jacobian and how it is computed

**What it looks like.** Take linear diffusion on a 1D grid, $`f_i = D \cdot (u_{i-1} - 2 \cdot u_i + u_{i+1}) / \Delta x^2`$. Unknown $`f_i`$ depends only on $`u_{i-1}`$, $`u_i`$ and $`u_{i+1}`$, so row $i$ of $J$ has only three nonzero entries, $`D/\Delta x^2`$, $`-2 \cdot D/\Delta x^2`$ and $`D/\Delta x^2`$, on and next to the diagonal. Every other entry is zero. This is typical: a node only feels its neighbours.

**Computing it without asking the model.** Column $j$ of $J$ is the effect of unknown $j$ on all of $\mathbf{f}$. It can be measured by moving unknown $j$ alone by a small amount $\varepsilon$ and looking at how $\mathbf{f}$ responds:

```math
J_{:,j} \approx \frac{\mathbf{f}(\mathbf{u} + \varepsilon \cdot \mathbf{e}_j) - \mathbf{f}(\mathbf{u})}{\varepsilon}
```

where $`\mathbf{e}_j`$ is the vector with a 1 in position $j$ and zeros elsewhere. This is a **finite-difference** approximation: one evaluation of $\mathbf{f}(\mathbf{u})$, then one per column, $N + 1$ evaluations in total. Its advantage is that the model only ever provides $\mathbf{f}$, never its derivatives.

**Its precision limit.** The choice of $\varepsilon$ is a compromise. Too large, and the quotient measures an average slope over $\varepsilon$ rather than the derivative, which matters for a nonlinear $\mathbf{f}$. Too small, and the two values subtracted in the numerator agree on almost all their digits: the subtraction leaves mostly rounding noise, of the order of $`\epsilon_{machine} \approx 2 \cdot 10^{-16}`$ times the size of $\mathbf{f}$, which the division by $\varepsilon$ then magnifies. oxiflow uses $`\varepsilon = 10^{-7}`$, close to the square root of $`\epsilon_{machine}`$, the usual balance point. The rounding part remains: on very stiff problems, where the entries of $J$ are large, it keeps the residual from going below about $`10^{-6}`$ in oxiflow's stiffest tests, even when the step is solved exactly. This floor is the reason why the default tolerance of the implicit solvers ($`10^{-5}`$) is looser than a general-purpose one, and why the correction criterion exists.

## Recompute the Jacobian or keep it?

Newton's method takes the tangent of the residual at the current estimate. For a nonlinear $\mathbf{f}$, $J$ depends on $\mathbf{u}$: the tangent at $`\mathbf{u}_k`$ is not the tangent at $`\mathbf{u}_0`$. Two options follow.

- **Recompute $J$ at every estimate (full Newton).** Each correction uses the true tangent, and near the solution the error is roughly squared at every iteration: the number of correct digits doubles.
- **Compute $J$ once, at $`\mathbf{u}_0`$, and keep it (modified Newton).** Each iteration saves the $N + 1$ evaluations of the Jacobian, but the corrections use a slope that is no longer the right one: they fall short of the solution or overshoot it, and the error only shrinks by a roughly constant factor per iteration. That factor is the gap between the kept slope and the true slope at the solution: the further the solution is from $`\mathbf{u}_0`$, the larger the gap and the slower the convergence.

**An example.** Backward Euler on the nonlinear decay $u' = -u^2$, from $u^n = 1$ with $\Delta t = 1$: the step solves $`R(u) = u^2 + u - 1 = 0`$, whose root is $u^{n+1} = 0.6180339887\ldots$, and the slope of $R$ is $2 \cdot u + 1$.

| Iteration | Full Newton: estimate | error | Modified Newton (slope kept at 3): estimate | error |
|---|---|---|---|---|
| 1 | 0.666666667 | $`4.9 \cdot 10^{-2}`$ | 0.666666667 | $`4.9 \cdot 10^{-2}`$ |
| 2 | 0.619047619 | $`1.0 \cdot 10^{-3}`$ | 0.629629630 | $`1.2 \cdot 10^{-2}`$ |
| 3 | 0.618034448 | $`4.6 \cdot 10^{-7}`$ | 0.620941930 | $`2.9 \cdot 10^{-3}`$ |
| 4 | 0.618033989 | $`9.4 \cdot 10^{-14}`$ | 0.618771660 | $`7.4 \cdot 10^{-4}`$ |

Full Newton reaches machine precision in four iterations; modified Newton divides the error by about 4 per iteration, because the kept slope (3) differs from the true slope at the solution ($2.24$) by about a quarter. Each full-Newton iteration, however, costs a new Jacobian.

With the default tolerance of the implicit solvers ($`10^{-5} + 10^{-6} \cdot \lvert u \rvert`$), full Newton stops after 3 iterations, with an error of $`4.6 \cdot 10^{-7}`$ on $u^{n+1}$; modified Newton stops after 8, with an error of $`3.1 \cdot 10^{-6}`$: both below the tolerance, as [Deciding when to stop](#deciding-when-to-stop) predicts, but at very different costs.

**A middle way** keeps $J$ as long as the residual decreases fast enough and recomputes it as soon as the ratio of two successive residuals exceeds a threshold: modified Newton while it works, full Newton when it stalls.

On an affine $\mathbf{f}$, $J$ is constant: the three options are identical, and the first correction is already exact.

## Exploiting the band structure

**Where the band comes from.** The diffusion example generalises. A spatial scheme computes $`f_i`$ from a few neighbours of node $i$, its *stencil*. If the stencil reaches $s$ nodes on each side — its half-width: $s = 1$ for the centred Laplacian, up to 3 for WENO5 — then $`f_i`$ depends only on $`u_{i-s}, \dots, u_{i+s}`$, and every entry of $J$ more than $s$ places from the diagonal is zero. The nonzero entries form a **band** of half-width $k = s$ around the diagonal. With $d$ components per node, stored node by node (all components of node 1, then of node 2…), the dependence on $s$ neighbouring nodes spans more unknowns, and the half-width counted in unknowns becomes

```math
k = d \cdot (s + 1) - 1
```

![Dense vs. banded Jacobian sparsity pattern](dense-vs-banded.svg)

**A cheaper factorisation.** When the matrix is banded, eliminating one unknown only touches the entries inside the band, about $k^2$ of them instead of $N^2$. The factorisation then costs of the order of $`N \cdot k^2`$ operations instead of $N^3$: for a fixed stencil, the cost grows linearly with the number of unknowns.

**Fewer evaluations for the Jacobian.** Column $j$ of a banded $J$ has nonzero entries only in rows $j - k$ to $j + k$. Two columns at least $2k + 1$ apart therefore have no row in common. If both unknowns are moved at the same time, each row of $\mathbf{f}$ responds to only one of them, so both columns can be read from a single evaluation. Columns whose numbers differ by a multiple of $2k + 1$ are always that far apart: grouping columns by their number modulo $2k + 1$ gives $2k + 1$ groups (the *colours*) whose columns can all be moved together. The whole Jacobian then costs $2k + 2$ evaluations of $\mathbf{f}$ instead of $N + 1$ — 4 instead of 10,001 for the centred Laplacian on 10,000 nodes.

```mermaid
flowchart LR
    A["f(u) evaluated once"] --> B["Columns grouped by colour:\nj mod (2k + 1)"]
    B --> C["For each colour:\nmove all its unknowns together,\none evaluation of f"]
    C --> D["Each row of the band\nread for its single column"]
    D --> E["Banded J\nin 2k + 2 evaluations"]
```

## How oxiflow runs the loop

oxiflow implements the loop once, for the three integrators and both storage formats:

```mermaid
flowchart TD
    A["u_0 = u_n\nassemble α·I − c·J at u_0"] --> B["f evaluated at u_0"]
    B --> C["Residual R(u_k)"]
    C --> D["Linear solve:\n(α·I − c·J)·δu_k = −R(u_k)"]
    D --> E["u_k+1 = u_k + δu_k\nf evaluated at u_k+1, residual R(u_k+1)"]
    E --> F{"Criterion met?\n‖R(u_k+1)‖ < tol"}
    F -->|yes| G["u_n+1 = u_k+1"]
    F -->|no| H{"Budget left?"}
    H -->|no| I["OxiflowError::NewtonNotConverged\niterations, last residual"]
    H -->|yes| J{"JacobianStrategy"}
    J -->|ModifiedFrozen| C
    J -->|FullNewton| K["reassemble at u_k+1"]
    J -->|"ModifiedWithStagnationCheck:\nresidual ratio above threshold"| K
    J -->|"ModifiedWithStagnationCheck:\nstill decreasing"| C
    K --> C
```

**Stopping criterion: `NewtonConvergence`.** Three variants, each carrying the pair `tol_abs`, `tol_rel` of the tolerance above, tested after each correction:

| Variant | Stops when |
|---|---|
| `ResidualOnly` | the residual is below the tolerance |
| `CombinedOr` | the residual **or** the correction is below the tolerance |
| `CombinedAnd` | the residual **and** the correction are below the tolerance |

`ResidualOnly` costs nothing extra, since the residual is computed anyway. `CombinedOr` lets the loop stop when the residual is held up by the finite-difference floor while the correction has become negligible. `CombinedAnd` is the strictest.

**Jacobian: `JacobianStrategy`.** `ModifiedFrozen` (the default) is modified Newton: the Jacobian of $`\mathbf{u}_0`$ for the whole step. `FullNewton` reassembles it after every correction that did not meet the criterion. `ModifiedWithStagnationCheck { stagnation_ratio }` is the middle way: it reassembles when the new residual is more than `stagnation_ratio` times the previous one — with 0.9, when the residual has decreased by less than 10 % in one iteration.

**What is reused, what is not.** The assembled matrix is kept from one correction to the next, but the linear solver factorises it again at every correction. Keeping the Jacobian therefore saves its $N + 1$ (or $2k + 2$) evaluations of $\mathbf{f}$, not the factorisation.

**Boundary conditions.** Every evaluation of $\mathbf{f}$, including those that build $J$, goes through the contractual order of the solvers, boundary conditions included. A node whose value a condition imposes is not a free unknown: the condition resets it before the model sees the perturbation, so its column of $J$ is exactly zero.

## Dense or banded system

```mermaid
flowchart TD
    A["Implicit step"] --> B{"with_sparse_solver\nconfigured?"}
    B -->|no| D["Dense path"]
    B -->|yes| C{"with_jacobian_bandwidth given\nand N > sparse_threshold?"}
    C -->|no| D
    C -->|yes| E["Banded path"]
    D --> F["J by N + 1 evaluations of f\nfull matrix\nNalgebraDenseSolver: dense LU"]
    E --> G["J by 2k + 2 evaluations, colours\nonly the band stored\nFaerSparseSolver: sparse LU"]
    F --> H["Same Newton loop, same settings"]
    G --> H
```

- **Dense path**, always available: the full matrix, factorised by the solver's `LinearSolver`, `NalgebraDenseSolver` (the LU factorisation of `nalgebra`) by default, replaceable with `with_linear_solver`.
- **Banded path**, with the `sparse` feature: only the band is computed and stored, and it is factorised by `FaerSparseSolver` (the sparse LU factorisation of `faer`). It is taken only when three conditions hold:
  1. a banded solver is configured, `with_sparse_solver(Box::new(FaerSparseSolver))`;
  2. the half-width of the band is declared, `with_jacobian_bandwidth`: oxiflow does not guess the structure of the model, it is told;
  3. the system has more than `sparse_threshold` unknowns (100 by default, `with_sparse_threshold`): for a small system, the bookkeeping of the banded storage costs more than a small dense factorisation. The value 100 is a default, not a measured crossover.

**Which half-width to declare.** For a scalar state, the stencil half-width $s$ of the scheme, given by the `stencil_radius()` of the flux scheme ([DA-039](https://github.com/biface/oxiflow/issues/95)); for a state with $d$ components, $`d \cdot (s + 1) - 1`$. A declared half-width smaller than the real one silently drops entries of $J$: the corrections are then computed with a wrong matrix and converge slowly or not at all. It must cover the widest stencil of the model.

## Computing the Jacobian in parallel

The evaluations of $\mathbf{f}$ that build $J$ are independent of each other: one per column on the dense path, one per colour on the banded path. With the `parallel` feature, they can be distributed over several processor threads. Distributing work has a fixed cost (starting the tasks, waiting for all of them), so it pays only when each task is expensive enough.

Each implicit solver holds a threshold (`with_parallel_threshold`, 256 by default), compared with the number of unknowns $N$: below it, the evaluations run one after the other. Parallel and sequential computations give bit-for-bit identical Jacobians.

Whether the threshold is right depends mostly on the cost of one evaluation of $\mathbf{f}$, not on $N$. On the reference run of v0.10.0, a two-species Langmuir column, whose $\mathbf{f}$ is costly, runs about twice as fast in parallel on the dense path from 64 unknowns, while a 1D diffusion, whose $\mathbf{f}$ costs a few operations per node, is still 6 % slower in parallel at 512 nodes. On the banded path there are only $2k + 1$ tasks to distribute, so parallelism stays limited at any size: keep it sequential below about $10^4$ nodes (`with_parallel_threshold(usize::MAX)`). [Dispatch abaques](Dispatch-abaques#English) gives the measured crossovers.

## Where the settings come from

A solver built with `new()` and no other call uses the **zero-config** settings, the defaults below. Each builder changes one setting and leaves the others at their default. With the `sparse` and `serde` features, the settings can instead come from a configuration file through `IntegratorSpec`, whose missing fields take the same defaults.

| Setting | Default |
|---|---|
| Stopping criterion | `ResidualOnly`, `tol_abs` $`= 10^{-5}`$, `tol_rel` $`= 10^{-6}`$ |
| Jacobian strategy | `ModifiedFrozen` |
| Budget | 1 iteration |
| Banded path | off (no banded solver); threshold 100 unknowns |
| Parallel Jacobian | threshold 256 unknowns |

A budget of one iteration with a kept Jacobian is exactly the single correction oxiflow made before Newton was iterated ([DD-044](https://github.com/biface/oxiflow/issues/109)). It is exact when $\mathbf{f}$ is affine, since one correction then reaches the solution, and on a nonlinear $\mathbf{f}$ it reports `NewtonNotConverged` instead of silently returning an unconverged state. For a nonlinear model, raise the budget with `with_max_newton_iterations` and, if convergence is slow, switch to `JacobianStrategy::FullNewton`.

`NewtonConvergence::default()`, with `tol_abs` $`= 10^{-8}`$, is a stricter general-purpose starting point; no solver uses it unless it is passed to `with_newton_convergence`.

## When Newton does not converge

`OxiflowError::NewtonNotConverged { iterations, residual }` reports the budget spent and the size of the last residual. What to look at, in that order:

1. **A budget of one iteration on a nonlinear model**, the most common case: raise `with_max_newton_iterations`.
2. **A residual that decreases slowly** with the kept Jacobian: switch to `FullNewton` or `ModifiedWithStagnationCheck`.
3. **A residual stuck at a small value** ($`10^{-6}`$ to $`10^{-5}`$) on a very stiff problem: the finite-difference floor; use `CombinedOr`, or loosen `tol_abs`.
4. **A residual that grows**: the starting estimate $`\mathbf{u}^n`$ is too far from $\mathbf{u}^{n+1}$ for the tangents to lead to it; reduce $\Delta t$.

A linear system that cannot be factorised (singular matrix) stops the step with `OxiflowError::PreconditionFailed`; a non-finite state after the step is caught by the time loop (`OxiflowError::SolverDivergence`, see [Temporal integration](Temporal-integration#English)).

---

<a name="French"></a>
# Machinerie de résolution

[🇬🇧 English](#English) | 🇫🇷 Français

[Solveurs implicites](Implicit-solvers#French) écrit chaque pas implicite comme un résidu à annuler, $`\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{0}`$, et le résout par la méthode de Newton. Cette page regarde l'intérieur de cette résolution : ce que calcule réellement une itération de Newton, ce qu'elle coûte, comment oxiflow décide de s'arrêter, et comment le coût est réduit. Elle s'applique à l'identique à Euler implicite, Crank–Nicolson et BDF2.

- [Le sujet et son vocabulaire](#le-sujet-et-son-vocabulaire)
- [Anatomie d'une itération de Newton](#anatomie-dune-itération-de-newton)
- [Décider quand s'arrêter](#décider-quand-sarrêter)
- [Le jacobien et son calcul](#le-jacobien-et-son-calcul)
- [Recalculer le jacobien ou le garder ?](#recalculer-le-jacobien-ou-le-garder-)
- [Exploiter la structure en bande](#exploiter-la-structure-en-bande)
- [Comment oxiflow exécute la boucle](#comment-oxiflow-exécute-la-boucle)
- [Système dense ou bande](#système-dense-ou-bande)
- [Calculer le jacobien en parallèle](#calculer-le-jacobien-en-parallèle)
- [D'où viennent les réglages](#doù-viennent-les-réglages)
- [Quand Newton ne converge pas](#quand-newton-ne-converge-pas)

---

## Le sujet et son vocabulaire

Les trois intégrateurs implicites conduisent, à chaque pas, à la même équation (voir [Solveurs implicites](Implicit-solvers#French)) :

```math
\mathbf{R}(\mathbf{u}) = \alpha \cdot (\mathbf{u} - \mathbf{u}^{*}) - c \cdot \mathbf{f}(\mathbf{u}, t^{n+1}) = \mathbf{0}
```

où $\mathbf{u}$ rassemble les $N$ inconnues du pas (une par nœud, ou $d$ par nœud pour un état à $d$ composantes), et où $\alpha$, $c$, $`\mathbf{u}^{*}`$ sont connus. La méthode de Newton s'approche de la solution par corrections successives. Les mots ci-dessous sont employés dans toute la page :

| Terme | Sens |
|---|---|
| **estimation** $`\mathbf{u}_k`$ | l'approximation courante de $\mathbf{u}^{n+1}$ ; la première est $`\mathbf{u}_0 = \mathbf{u}^n`$ |
| **itération** | un passage de la boucle : depuis $`\mathbf{u}_k`$, calculer une correction et l'estimation suivante $`\mathbf{u}_{k+1}`$ |
| **correction** $`\delta\mathbf{u}_k`$ | la modification appliquée à l'estimation, $`\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k`$ |
| **résidu** $`\mathbf{R}(\mathbf{u}_k)`$ | de combien l'estimation manque à satisfaire l'équation ; nul à la solution |
| **jacobien** $J$ | la matrice des dérivées de $\mathbf{f}$ : l'entrée $`J_{ij}`$ dit de combien $`f_i`$ change quand l'inconnue $`u_j`$ change |
| **assemblage** | calculer $J$ et en construire la matrice $`\alpha \cdot I - c \cdot J`$ du système linéaire |
| **factorisation** | la partie coûteuse de la résolution d'un système linéaire : réécrire sa matrice comme le produit de deux matrices triangulaires, que l'on résout ensuite à peu de frais |
| **convergence** | le fait que les estimations se rapprochent de plus en plus de la solution |
| **tolérance** | l'erreur acceptée : en dessous, l'estimation est assez bonne et la boucle s'arrête |
| **budget** | le nombre maximal d'itérations permis dans un pas ; une fois épuisé, le pas échoue |

## Anatomie d'une itération de Newton

Une itération fait quatre choses :

1. **Évaluer le résidu** en l'estimation. Cela demande une évaluation de $\mathbf{f}$, le `compute_physics` du modèle.
2. **Assembler la matrice** $`A = \alpha \cdot I - c \cdot J(\mathbf{u}_k)`$. Le calcul de $J$ en est la partie coûteuse, comme le montre la section sur le jacobien.
3. **Résoudre le système linéaire** $`A \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)`$ pour obtenir la correction.
4. **Mettre à jour** l'estimation, $`\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k`$, et tester s'il faut s'arrêter.

**Pourquoi la résolution linéaire coûte cher.** Résoudre un système linéaire, c'est éliminer les inconnues l'une après l'autre (élimination de Gauss). Éliminer une inconnue met à jour toutes les entrées restantes de la matrice, jusqu'à $N^2$, et cela se répète pour chacune des $N$ inconnues : de l'ordre de $N^3$ opérations pour une matrice *dense*, où toute entrée peut être non nulle. À 1 000 inconnues, $N^3$ représente déjà un milliard d'opérations par itération.

**La factorisation LU.** Une matrice est **triangulaire** quand toutes ses entrées d'un côté de la diagonale sont nulles : *triangulaire inférieure* si les entrées non nulles sont sur la diagonale et en dessous, *triangulaire supérieure* si elles sont sur la diagonale et au-dessus. Un système à matrice triangulaire se résout par **substitution** : avec une matrice triangulaire inférieure, la première équation ne contient qu'une inconnue, la deuxième contient celle-là et une nouvelle, et ainsi de suite ; les inconnues sortent une à une, en environ $N^2$ opérations au total. L'élimination de Gauss revient à écrire la matrice comme le produit $A = L \cdot U$ d'une matrice triangulaire inférieure $L$ et d'une matrice triangulaire supérieure $U$ ; c'est la **factorisation LU**, et c'est elle qui coûte les $N^3$ opérations. Une fois faite, $`A \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)`$ se résout en deux systèmes triangulaires, d'abord $`L \cdot \mathbf{y} = -\mathbf{R}(\mathbf{u}_k)`$, puis $`U \cdot \delta\mathbf{u}_k = \mathbf{y}`$, pour environ $N^2$ opérations. Une factorisation peut donc resservir pour plusieurs seconds membres, tant que la matrice ne change pas.

Deux grandeurs gouvernent donc le coût d'un pas : combien d'évaluations de $\mathbf{f}$ demande le jacobien, et combien coûte la factorisation. La suite de la page montre comment chacune est réduite.

## Décider quand s'arrêter

**Ce qui est mesuré.** Après chaque correction, deux nombres disent à quelle distance de la solution la boucle se trouve encore :

- la taille du **résidu** $`\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert`$ : à quel point la nouvelle estimation satisfait mal l'équation ;
- la taille de la **correction** $`\lVert \delta\mathbf{u}_k \rVert`$ : de combien l'estimation vient de bouger.

Les doubles barres désignent la *norme* d'un vecteur, un nombre unique qui mesure sa taille ; oxiflow utilise la norme euclidienne, la racine carrée de la somme des carrés des composantes.

**À quoi on le compare.** Chaque mesure est comparée à une tolérance en deux parties :

```math
\text{tol} = \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert
```

La part relative, proportionnelle à la taille de l'état, rend le test indépendant des unités : une concentration de $10^3$ et une de $10^{-3}$ sont jugées sur le même nombre de chiffres significatifs. La part absolue prend le relais quand l'état est proche de zéro, là où une tolérance purement relative exigerait une précision impossible.

**Où agit la tolérance.** La tolérance n'intervient qu'à un seul endroit : le test qui termine la boucle. Après chaque correction, la boucle vérifie

```math
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert < \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert
```

(et, selon le critère choisi, la même inégalité sur $`\lVert \delta\mathbf{u}_k \rVert`$). Si elle est vérifiée, $`\mathbf{u}_{k+1}`$ est retenu comme $\mathbf{u}^{n+1}$ ; sinon, une nouvelle correction est calculée. La tolérance ne change jamais la façon de calculer une correction — le système linéaire, le jacobien, la mise à jour restent les mêmes — : elle décide seulement *quand* cesser de corriger, donc avec quelle exactitude l'état rendu satisfait l'équation du pas.

**Ce que la tolérance signifie pour l'état.** Le résidu n'est pas l'erreur sur l'état, mais il la contrôle. Près de la solution, le résidu est la matrice du système linéaire appliquée à l'erreur : $`\mathbf{R}(\mathbf{u}_{k+1}) \approx (\alpha \cdot I - c \cdot J) \cdot \mathbf{e}`$, où $`\mathbf{e} = \mathbf{u}_{k+1} - \mathbf{u}^{n+1}`$. Pour un problème dont les modes décroissent (les valeurs propres $\lambda$ de $J$ ont une partie réelle négative), chaque mode de $\mathbf{e}$ est multiplié par $`\alpha - c \cdot \lambda`$, de module au moins $\alpha$ : l'erreur laissée sur l'état est au plus de l'ordre du résidu divisé par $\alpha$ ($\alpha$ vaut 1 ou 3/2). Une tolérance de $`10^{-5}`$ laisse donc une erreur d'au plus $`10^{-5}`$ environ sur $\mathbf{u}^{n+1}$, dans les unités de $\mathbf{u}$.

**La choisir.** Cette erreur d'arrêt s'ajoute à l'erreur d'intégration en temps du pas. Une tolérance trop lâche la laisse dominer, et l'ordre de l'intégrateur est perdu ; une tolérance trop stricte coûte des itérations pour une précision que le pas de temps ne fournit pas de toute façon, et sous le plancher des différences finies (section suivante) elle ne peut pas être atteinte du tout et le pas échoue. Une bonne tolérance se situe bien en dessous de l'erreur d'intégration en temps, mais au-dessus de ce plancher.

**Trois critères.** La boucle peut s'arrêter quand le résidu est petit (l'équation est satisfaite), quand la correction est petite (l'estimation ne bouge plus), ou quand les deux le sont. Un résidu petit est le critère direct. Une correction petite sert dans une situation expliquée plus bas : quand les erreurs d'arrondi maintiennent le résidu au-dessus d'un plancher alors que l'estimation a en fait cessé de changer.

**Pourquoi un budget.** Si les estimations ne convergent pas — un pas de temps trop grand, une estimation de départ trop loin de la solution —, la boucle pourrait tourner sans fin ou dériver. Le budget plafonne le nombre d'itérations. Quand il est épuisé sans que le critère soit atteint, le pas **échoue** avec une erreur plutôt que de rendre un état qui ne satisfait pas l'équation.

## Le jacobien et son calcul

**À quoi il ressemble.** Prenons la diffusion linéaire sur une grille 1D, $`f_i = D \cdot (u_{i-1} - 2 \cdot u_i + u_{i+1}) / \Delta x^2`$. La composante $`f_i`$ ne dépend que de $`u_{i-1}`$, $`u_i`$ et $`u_{i+1}`$ : la ligne $i$ de $J$ n'a que trois entrées non nulles, $`D/\Delta x^2`$, $`-2 \cdot D/\Delta x^2`$ et $`D/\Delta x^2`$, sur la diagonale et à côté. Toutes les autres entrées sont nulles. C'est le cas général : un nœud ne ressent que ses voisins.

**Le calculer sans le demander au modèle.** La colonne $j$ de $J$ est l'effet de l'inconnue $j$ sur l'ensemble de $\mathbf{f}$. On peut la mesurer en déplaçant la seule inconnue $j$ d'une petite quantité $\varepsilon$ et en regardant comment $\mathbf{f}$ réagit :

```math
J_{:,j} \approx \frac{\mathbf{f}(\mathbf{u} + \varepsilon \cdot \mathbf{e}_j) - \mathbf{f}(\mathbf{u})}{\varepsilon}
```

où $`\mathbf{e}_j`$ est le vecteur qui vaut 1 en position $j$ et 0 ailleurs. C'est une approximation par **différences finies** : une évaluation de $\mathbf{f}(\mathbf{u})$, puis une par colonne, $N + 1$ évaluations au total. Son avantage : le modèle ne fournit jamais que $\mathbf{f}$, jamais ses dérivées.

**Sa limite de précision.** Le choix de $\varepsilon$ est un compromis. Trop grand, le quotient mesure une pente moyenne sur $\varepsilon$ plutôt que la dérivée, ce qui compte pour un $\mathbf{f}$ non linéaire. Trop petit, les deux valeurs soustraites au numérateur coïncident sur presque tous leurs chiffres : la soustraction ne laisse guère que du bruit d'arrondi, de l'ordre de $`\epsilon_{machine} \approx 2 \cdot 10^{-16}`$ fois la taille de $\mathbf{f}$, que la division par $\varepsilon$ amplifie ensuite. oxiflow utilise $`\varepsilon = 10^{-7}`$, proche de la racine carrée de $`\epsilon_{machine}`$, le point d'équilibre habituel. La part d'arrondi demeure : sur les problèmes très raides, où les entrées de $J$ sont grandes, elle empêche le résidu de descendre sous environ $`10^{-6}`$ dans les tests les plus raides d'oxiflow, même quand le pas est résolu exactement. Ce plancher explique pourquoi la tolérance par défaut des solveurs implicites ($`10^{-5}`$) est plus lâche qu'une tolérance générique, et pourquoi le critère sur la correction existe.

## Recalculer le jacobien ou le garder ?

La méthode de Newton prend la tangente du résidu en l'estimation courante. Pour un $\mathbf{f}$ non linéaire, $J$ dépend de $\mathbf{u}$ : la tangente en $`\mathbf{u}_k`$ n'est pas la tangente en $`\mathbf{u}_0`$. Deux options en découlent.

- **Recalculer $J$ en chaque estimation (Newton complet).** Chaque correction utilise la vraie tangente, et près de la solution l'erreur est à peu près élevée au carré à chaque itération : le nombre de chiffres justes double.
- **Calculer $J$ une fois, en $`\mathbf{u}_0`$, et le garder (Newton modifié).** Chaque itération économise les $N + 1$ évaluations du jacobien, mais les corrections utilisent une pente qui n'est plus la bonne : elles s'arrêtent avant la solution ou la dépassent, et l'erreur ne diminue que d'un facteur à peu près constant par itération. Ce facteur est l'écart entre la pente gardée et la vraie pente à la solution : plus la solution est loin de $`\mathbf{u}_0`$, plus l'écart est grand et plus la convergence est lente.

**Un exemple.** Euler implicite sur la décroissance non linéaire $u' = -u^2$, depuis $u^n = 1$ avec $\Delta t = 1$ : le pas résout $`R(u) = u^2 + u - 1 = 0`$, de racine $u^{n+1} = 0{,}6180339887\ldots$, et la pente de $R$ vaut $2 \cdot u + 1$.

| Itération | Newton complet : estimation | erreur | Newton modifié (pente gardée à 3) : estimation | erreur |
|---|---|---|---|---|
| 1 | 0,666666667 | $`4{,}9 \cdot 10^{-2}`$ | 0,666666667 | $`4{,}9 \cdot 10^{-2}`$ |
| 2 | 0,619047619 | $`1{,}0 \cdot 10^{-3}`$ | 0,629629630 | $`1{,}2 \cdot 10^{-2}`$ |
| 3 | 0,618034448 | $`4{,}6 \cdot 10^{-7}`$ | 0,620941930 | $`2{,}9 \cdot 10^{-3}`$ |
| 4 | 0,618033989 | $`9{,}4 \cdot 10^{-14}`$ | 0,618771660 | $`7{,}4 \cdot 10^{-4}`$ |

Newton complet atteint la précision machine en quatre itérations ; Newton modifié divise l'erreur par 4 environ à chaque itération, parce que la pente gardée (3) diffère d'environ un quart de la vraie pente à la solution ($2{,}24$). Chaque itération de Newton complet coûte en revanche un nouveau jacobien.

Avec la tolérance par défaut des solveurs implicites ($`10^{-5} + 10^{-6} \cdot \lvert u \rvert`$), Newton complet s'arrête après 3 itérations, avec une erreur de $`4{,}6 \cdot 10^{-7}`$ sur $u^{n+1}$ ; Newton modifié s'arrête après 8, avec une erreur de $`3{,}1 \cdot 10^{-6}`$ : toutes deux sous la tolérance, comme le prévoit [Décider quand s'arrêter](#décider-quand-sarrêter), mais pour des coûts très différents.

**Une voie intermédiaire** garde $J$ tant que le résidu diminue assez vite et le recalcule dès que le rapport de deux résidus successifs dépasse un seuil : Newton modifié tant que cela marche, Newton complet quand cela cale.

Sur un $\mathbf{f}$ affine, $J$ est constant : les trois options sont identiques, et la première correction est déjà exacte.

## Exploiter la structure en bande

**D'où vient la bande.** L'exemple de la diffusion se généralise. Un schéma spatial calcule $`f_i`$ à partir de quelques voisins du nœud $i$, son *stencil*. Si le stencil atteint $s$ nœuds de chaque côté — sa demi-largeur : $s = 1$ pour le laplacien centré, jusqu'à 3 pour WENO5 —, alors $`f_i`$ ne dépend que de $`u_{i-s}, \dots, u_{i+s}`$, et toute entrée de $J$ à plus de $s$ places de la diagonale est nulle. Les entrées non nulles forment une **bande** de demi-largeur $k = s$ autour de la diagonale. Avec $d$ composantes par nœud, rangées nœud par nœud (toutes les composantes du nœud 1, puis du nœud 2…), la dépendance à $s$ nœuds voisins couvre plus d'inconnues, et la demi-largeur comptée en inconnues devient

```math
k = d \cdot (s + 1) - 1
```

![Motif de parcimonie dense vs bande du jacobien](dense-vs-banded.svg)

**Une factorisation moins chère.** Quand la matrice est en bande, éliminer une inconnue ne touche que les entrées de la bande, environ $k^2$ au lieu de $N^2$. La factorisation coûte alors de l'ordre de $`N \cdot k^2`$ opérations au lieu de $N^3$ : pour un stencil fixé, le coût croît linéairement avec le nombre d'inconnues.

**Moins d'évaluations pour le jacobien.** La colonne $j$ d'un $J$ en bande n'a d'entrées non nulles que sur les lignes $j - k$ à $j + k$. Deux colonnes distantes d'au moins $2k + 1$ n'ont donc aucune ligne en commun. Si l'on déplace les deux inconnues en même temps, chaque ligne de $\mathbf{f}$ ne réagit qu'à l'une d'elles : les deux colonnes se lisent sur une seule évaluation. Les colonnes dont les numéros diffèrent d'un multiple de $2k + 1$ sont toujours aussi éloignées : regrouper les colonnes selon leur numéro modulo $2k + 1$ donne $2k + 1$ groupes (les *couleurs*) dont toutes les colonnes peuvent être déplacées ensemble. Le jacobien entier coûte alors $2k + 2$ évaluations de $\mathbf{f}$ au lieu de $N + 1$ — 4 au lieu de 10 001 pour le laplacien centré sur 10 000 nœuds.

```mermaid
flowchart LR
    A["f(u) évalué une fois"] --> B["Colonnes regroupées par couleur :\nj mod (2k + 1)"]
    B --> C["Pour chaque couleur :\ndéplacer toutes ses inconnues ensemble,\nune évaluation de f"]
    C --> D["Chaque ligne de la bande\nlue pour sa colonne unique"]
    D --> E["J en bande\nen 2k + 2 évaluations"]
```

## Comment oxiflow exécute la boucle

oxiflow implémente la boucle une seule fois, pour les trois intégrateurs et les deux formats de stockage :

```mermaid
flowchart TD
    A["u_0 = u_n\nassembler α·I − c·J en u_0"] --> B["f évalué en u_0"]
    B --> C["Résidu R(u_k)"]
    C --> D["Résolution linéaire :\n(α·I − c·J)·δu_k = −R(u_k)"]
    D --> E["u_k+1 = u_k + δu_k\nf évalué en u_k+1, résidu R(u_k+1)"]
    E --> F{"Critère atteint ?\n‖R(u_k+1)‖ < tol"}
    F -->|oui| G["u_n+1 = u_k+1"]
    F -->|non| H{"Budget restant ?"}
    H -->|non| I["OxiflowError::NewtonNotConverged\nitérations, dernier résidu"]
    H -->|oui| J{"JacobianStrategy"}
    J -->|ModifiedFrozen| C
    J -->|FullNewton| K["réassembler en u_k+1"]
    J -->|"ModifiedWithStagnationCheck :\nrapport des résidus au-dessus du seuil"| K
    J -->|"ModifiedWithStagnationCheck :\nrésidu encore en baisse"| C
    K --> C
```

**Critère d'arrêt : `NewtonConvergence`.** Trois variantes, chacune portant la paire `tol_abs`, `tol_rel` de la tolérance ci-dessus, testée après chaque correction :

| Variante | S'arrête quand |
|---|---|
| `ResidualOnly` | le résidu est sous la tolérance |
| `CombinedOr` | le résidu **ou** la correction est sous la tolérance |
| `CombinedAnd` | le résidu **et** la correction sont sous la tolérance |

`ResidualOnly` ne coûte rien de plus, puisque le résidu est calculé de toute façon. `CombinedOr` permet à la boucle de s'arrêter quand le résidu est retenu par le plancher des différences finies alors que la correction est devenue négligeable. `CombinedAnd` est le plus strict.

**Jacobien : `JacobianStrategy`.** `ModifiedFrozen` (par défaut) est le Newton modifié : le jacobien de $`\mathbf{u}_0`$ pour tout le pas. `FullNewton` le réassemble après chaque correction qui n'a pas atteint le critère. `ModifiedWithStagnationCheck { stagnation_ratio }` est la voie intermédiaire : il le réassemble quand le nouveau résidu dépasse `stagnation_ratio` fois le précédent — avec 0,9, quand le résidu a diminué de moins de 10 % en une itération.

**Ce qui est réutilisé, ce qui ne l'est pas.** La matrice assemblée est conservée d'une correction à l'autre, mais le solveur linéaire la factorise à nouveau à chaque correction. Garder le jacobien économise donc ses $N + 1$ (ou $2k + 2$) évaluations de $\mathbf{f}$, pas la factorisation.

**Conditions aux limites.** Chaque évaluation de $\mathbf{f}$, y compris celles qui construisent $J$, passe par l'ordre contractuel des solveurs, conditions aux limites comprises. Un nœud dont une condition impose la valeur n'est pas une inconnue libre : la condition le remet en place avant que le modèle voie la perturbation, et sa colonne de $J$ est exactement nulle.

## Système dense ou bande

```mermaid
flowchart TD
    A["Pas implicite"] --> B{"with_sparse_solver\nconfiguré ?"}
    B -->|non| D["Chemin dense"]
    B -->|oui| C{"with_jacobian_bandwidth fourni\net N > sparse_threshold ?"}
    C -->|non| D
    C -->|oui| E["Chemin bande"]
    D --> F["J par N + 1 évaluations de f\nmatrice complète\nNalgebraDenseSolver : LU dense"]
    E --> G["J par 2k + 2 évaluations, couleurs\nseule la bande est stockée\nFaerSparseSolver : LU creuse"]
    F --> H["Même boucle de Newton, mêmes réglages"]
    G --> H
```

- **Chemin dense**, toujours disponible : la matrice complète, factorisée par le `LinearSolver` du solveur, `NalgebraDenseSolver` (la factorisation LU de `nalgebra`) par défaut, remplaçable par `with_linear_solver`.
- **Chemin bande**, avec la feature `sparse` : seule la bande est calculée et stockée, et elle est factorisée par `FaerSparseSolver` (la factorisation LU creuse de `faer`). Il n'est emprunté que si trois conditions sont réunies :
  1. un solveur bande est configuré, `with_sparse_solver(Box::new(FaerSparseSolver))` ;
  2. la demi-largeur de la bande est déclarée, `with_jacobian_bandwidth` : oxiflow ne devine pas la structure du modèle, on la lui indique ;
  3. le système a plus de `sparse_threshold` inconnues (100 par défaut, `with_sparse_threshold`) : pour un petit système, la gestion du stockage en bande coûte plus qu'une petite factorisation dense. La valeur 100 est un défaut, pas un point de bascule mesuré.

**Quelle demi-largeur déclarer.** Pour un état scalaire, la demi-largeur $s$ du stencil du schéma, donnée par le `stencil_radius()` du schéma de flux ([DA-039](https://github.com/biface/oxiflow/issues/95)) ; pour un état à $d$ composantes, $`d \cdot (s + 1) - 1`$. Une demi-largeur déclarée plus petite que la vraie fait perdre silencieusement des entrées de $J$ : les corrections sont alors calculées avec une matrice fausse et convergent lentement, voire pas du tout. Elle doit couvrir le stencil le plus large du modèle.

## Calculer le jacobien en parallèle

Les évaluations de $\mathbf{f}$ qui construisent $J$ sont indépendantes les unes des autres : une par colonne sur le chemin dense, une par couleur sur le chemin bande. Avec la feature `parallel`, elles peuvent être réparties sur plusieurs fils d'exécution du processeur. Répartir le travail a un coût fixe (lancer les tâches, attendre qu'elles finissent toutes) : cela ne paie que si chaque tâche est assez coûteuse.

Chaque solveur implicite porte un seuil (`with_parallel_threshold`, 256 par défaut), comparé au nombre d'inconnues $N$ : en dessous, les évaluations s'enchaînent l'une après l'autre. Les calculs parallèle et séquentiel donnent des jacobiens identiques bit à bit.

Que le seuil soit le bon dépend surtout du coût d'une évaluation de $\mathbf{f}$, pas de $N$. Sur le calcul de référence de v0.10.0, une colonne de Langmuir à deux espèces, dont le $\mathbf{f}$ est coûteux, va environ deux fois plus vite en parallèle sur le chemin dense dès 64 inconnues, alors qu'une diffusion 1D, dont le $\mathbf{f}$ coûte quelques opérations par nœud, reste 6 % plus lente en parallèle à 512 nœuds. Sur le chemin bande, il n'y a que $2k + 1$ tâches à répartir, et le parallélisme reste limité à toute taille : gardez-le séquentiel en dessous d'environ $10^4$ nœuds (`with_parallel_threshold(usize::MAX)`). [Abaques de dispatch](Dispatch-abaques#French) donne les points de bascule mesurés.

## D'où viennent les réglages

Un solveur construit par `new()` sans autre appel utilise les réglages **zéro-config**, les valeurs par défaut ci-dessous. Chaque builder change un réglage et laisse les autres à leur valeur par défaut. Avec les features `sparse` et `serde`, les réglages peuvent venir à la place d'un fichier de configuration, par `IntegratorSpec`, dont les champs absents prennent les mêmes valeurs par défaut.

| Réglage | Par défaut |
|---|---|
| Critère d'arrêt | `ResidualOnly`, `tol_abs` $`= 10^{-5}`$, `tol_rel` $`= 10^{-6}`$ |
| Stratégie de jacobien | `ModifiedFrozen` |
| Budget | 1 itération |
| Chemin bande | désactivé (pas de solveur bande) ; seuil 100 inconnues |
| Jacobien parallèle | seuil 256 inconnues |

Un budget d'une itération avec un jacobien gardé, c'est exactement la correction unique que faisait oxiflow avant que Newton soit itéré ([DD-044](https://github.com/biface/oxiflow/issues/109)). Il est exact quand $\mathbf{f}$ est affine, puisqu'une correction atteint alors la solution ; sur un $\mathbf{f}$ non linéaire, il signale `NewtonNotConverged` au lieu de rendre en silence un état non convergé. Pour un modèle non linéaire, augmentez le budget par `with_max_newton_iterations` et, si la convergence est lente, passez à `JacobianStrategy::FullNewton`.

`NewtonConvergence::default()`, avec `tol_abs` $`= 10^{-8}`$, est un point de départ générique plus strict ; aucun solveur ne l'utilise s'il n'est pas passé à `with_newton_convergence`.

## Quand Newton ne converge pas

`OxiflowError::NewtonNotConverged { iterations, residual }` indique le budget dépensé et la taille du dernier résidu. Ce qu'il faut regarder, dans l'ordre :

1. **Un budget d'une itération sur un modèle non linéaire**, le cas le plus courant : augmentez `with_max_newton_iterations`.
2. **Un résidu qui baisse lentement** avec le jacobien gardé : passez à `FullNewton` ou à `ModifiedWithStagnationCheck`.
3. **Un résidu bloqué à une petite valeur** ($`10^{-6}`$ à $`10^{-5}`$) sur un problème très raide : le plancher des différences finies ; utilisez `CombinedOr`, ou relâchez `tol_abs`.
4. **Un résidu qui grandit** : l'estimation de départ $`\mathbf{u}^n`$ est trop loin de $\mathbf{u}^{n+1}$ pour que les tangentes y mènent ; réduisez $\Delta t$.

Un système linéaire qui ne peut pas être factorisé (matrice singulière) arrête le pas sur `OxiflowError::PreconditionFailed` ; un état non fini après le pas est intercepté par la boucle en temps (`OxiflowError::SolverDivergence`, voir [Intégration temporelle](Temporal-integration#French)).
