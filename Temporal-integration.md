<a name="English"></a>
# Temporal integration

🇬🇧 English | [🇫🇷 Français](#French)

Once space is discretised ([Numerical integrators](Numerical-integrators#English)), a simulation is a system of ordinary differential equations to advance in time. This page covers the theory common to every time integrator of oxiflow — order, stability, stiffness — then how oxiflow drives time, composes integrators within a domain and across domains, and resumes a run. The integrators themselves are described in [Explicit solvers](Explicit-solvers#English) and [Implicit solvers](Implicit-solvers#English).

- [The subject: advancing a system of ODEs](#the-subject-advancing-a-system-of-odes)
- [Accuracy: consistency and order](#accuracy-consistency-and-order)
- [Stability: the test equation](#stability-the-test-equation)
- [Stiffness and the limits of explicit steps](#stiffness-and-the-limits-of-explicit-steps)
- [A-stability and L-stability](#a-stability-and-l-stability)
- [How oxiflow drives time](#how-oxiflow-drives-time)
- [Composing integrators within a domain: operator splitting](#composing-integrators-within-a-domain-operator-splitting)
- [Composing domains: multi-domain coupling](#composing-domains-multi-domain-coupling)
- [Resuming a run](#resuming-a-run)

---

## The subject: advancing a system of ODEs

The semi-discrete system is an initial value problem:

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad \mathbf{u}(t_0) = \mathbf{u}_0
```

A time integrator computes approximations $`\mathbf{u}^n \approx \mathbf{u}(t^n)`$ at instants $`t^n = t_0 + n \cdot \Delta t`$, one step at a time. A **one-step** method computes $`\mathbf{u}^{n+1}`$ from $`\mathbf{u}^n`$ alone (Forward Euler, RK4, DoPri45, Backward Euler, Crank–Nicolson); a **multistep** method also uses earlier states (BDF2 uses $`\mathbf{u}^{n-1}`$). A method is **explicit** if $`\mathbf{u}^{n+1}`$ is given by a formula of known states, **implicit** if it is the solution of an equation (see [Solving machinery](Solving-machinery#English)).

Two questions decide whether the computed sequence is any good: does it approach the exact solution when $\Delta t$ shrinks (accuracy), and does it stay bounded when the exact solution does (stability)?

## Accuracy: consistency and order

The **local truncation error** $\tau$ is the error a single step makes when it starts from the exact solution:

```math
\tau^{n+1} = \mathbf{u}(t^{n+1}) - \Phi_{\Delta t}(\mathbf{u}(t^n))
```

where $`\Phi_{\Delta t}`$ is the step of the method. A method is **consistent** if $\tau$ vanishes faster than $\Delta t$, and of **order** $q$ if

```math
\tau = O(\Delta t^{q+1})
```

Over a fixed interval $`T = t_{end} - t_0`$, the method takes $`T / \Delta t`$ steps, and the local errors add up to a **global error** of order $\Delta t^q$: halving $\Delta t$ divides it by $2^q$. Consistency alone is not enough for that: the errors must not be amplified from one step to the next, which is what stability guarantees (consistency plus stability give convergence).

| Integrator | Type | Order $q$ | Halving $\Delta t$ divides the error by |
|---|---|---|---|
| Forward Euler | explicit, one step | 1 | 2 |
| Fourth-order Runge–Kutta (RK4) | explicit, one step | 4 | 16 |
| Dormand–Prince (DoPri45) | explicit, one step, adaptive | 5 (error estimate of order 4) | 32 |
| Backward Euler | implicit, one step | 1 | 2 |
| Crank–Nicolson | implicit, one step | 2 | 4 |
| Second-order backward differentiation formula (BDF2) | implicit, two steps | 2 | 4 |

## Stability: the test equation

Stability is studied on the simplest equation that decays, the **test equation**

```math
u' = \lambda \cdot u, \qquad \mathrm{Re}(\lambda) < 0
```

whose exact solution $`u(t) = u_0 \cdot e^{\lambda t}`$ tends to zero. One step of a one-step method gives

```math
u^{n+1} = R(z) \cdot u^n, \qquad z = \lambda \cdot \Delta t
```

where $R$ is the **amplification factor** of the method. After $n$ steps, $`u^n = R(z)^n \cdot u_0`$: the numerical solution decays only if $`\lvert R(z) \rvert \le 1`$. The set of complex numbers $z$ where this holds is the **stability region** of the method.

| Integrator | Amplification factor $R(z)$ |
|---|---|
| Forward Euler | $1 + z$ |
| RK4 | $1 + z + z^2/2 + z^3/6 + z^4/24$ |
| Backward Euler | $1/(1 - z)$ |
| Crank–Nicolson | $(1 + z/2)/(1 - z/2)$ |

BDF2, a two-step method, has no single amplification factor; its stability is read from the roots of its characteristic polynomial, with the same conclusions as below.

**From one equation to a system.** For $`\mathbf{u}' = \mathbf{f}(\mathbf{u}, t)`$, the role of $\lambda$ is played by the eigenvalues $`\lambda_j`$ of the Jacobian matrix $`\partial \mathbf{f} / \partial \mathbf{u}`$: each mode of the solution behaves like a test equation, and every $`z_j = \lambda_j \cdot \Delta t`$ must lie in the stability region.

## Stiffness and the limits of explicit steps

The eigenvalues of a semi-discrete system depend on the mesh. Two cases cover most of oxiflow's domains:

- **Diffusion** with the centred Laplacian: the eigenvalues are real, between $`-4 D / \Delta x^2`$ and $0$. Forward Euler, whose stability region is the disk of centre $-1$ and radius $1$, is stable only if

```math
\Delta t \le \frac{\Delta x^2}{2 D}
```

- **Transport** at speed $v$ with an upwind scheme: the eigenvalues lie on a circle of centre $`-v/\Delta x`$ and radius $`v/\Delta x`$. Forward Euler is stable only under the **Courant–Friedrichs–Lewy (CFL) condition**

```math
\frac{v \cdot \Delta t}{\Delta x} \le 1
```

  With a centred scheme the eigenvalues are purely imaginary, outside the Forward Euler region for every $\Delta t$; RK4, whose region covers the imaginary axis up to about $\pm 2.83$, handles them under a CFL-type condition.

A system is **stiff** when its eigenvalues span very different magnitudes: some modes decay much faster than the dynamics of interest. Diffusion is the typical case: refining the mesh by a factor 2 multiplies the fastest eigenvalue by 4, so an explicit $\Delta t$ must shrink by 4 to resolve modes that vanish almost instantly and that nobody wants to follow. Fast reaction or adsorption kinetics coupled to slow transport give the same situation. The stability limit, not the accuracy wanted, then dictates $\Delta t$: this is the reason implicit methods exist.

The explicit integrators of oxiflow check the advective limit themselves, with a bound of 1 on the Courant number computed from the wave speed the model declares ([DA-073](https://github.com/biface/oxiflow/issues/229)): Forward Euler and RK4 refuse a larger step, DoPri45 shortens its own ([Explicit solvers](Explicit-solvers#English), [Spatial integrators](Spatial-integrators#stability-check)). The implicit integrators have no such limit and do not check. The diffusion limit is checked by no integrator: there, choosing $\Delta t$ is the caller's responsibility.

## A-stability and L-stability

- A method is **A-stable** if its stability region contains the whole left half-plane $`\mathrm{Re}(z) < 0`$: every decaying mode stays bounded, whatever $\Delta t$. No explicit method is A-stable, since a polynomial $R$ grows without bound. Backward Euler, Crank–Nicolson and BDF2 are A-stable.
- A method is **L-stable** if it is A-stable and moreover $`R(z) \to 0`$ when $`z \to -\infty`$: a very fast mode is not only bounded but damped out in one step, as the physics would do. Backward Euler ($`R \to 0`$) and BDF2 are L-stable; Crank–Nicolson is not, its factor tends to $-1$, so a very stiff mode flips sign at each step and decays slowly.

Neither property says anything about accuracy on the slow dynamics: Backward Euler damps every mode strongly but is only first-order, Crank–Nicolson is second-order but leaves stiff modes oscillating. BDF2 combines second order and L-stability, and sits at a theoretical limit: an A-stable linear multistep method cannot exceed order 2 (Dahlquist's second barrier). [Implicit solvers](Implicit-solvers#English) illustrates these behaviours on a stiff mode.

## How oxiflow drives time

**Configuration.** The time range and the step are described by `TimeConfiguration`: the end time `t_end`, the step control, and an optional `save_every` that keeps one state out of every `save_every` steps in the result. The step control is `StepControl::Fixed { dt }` for every integrator but one; DoPri45 takes `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` and refuses a fixed step, and the fixed-step integrators refuse an adaptive one. The start time belongs to the scenario (`Scenario::single_from`, `Scenario::with_t_start`). The integrator is chosen by building a `Solver`; `IntegratorKind` only labels which method ran.

**The fixed-step loop.** Every fixed-step integrator (Forward Euler, RK4, Backward Euler, Crank–Nicolson, BDF2) runs the same driver:

```mermaid
flowchart TD
    A["Scenario::validate"] --> B["Build the calculator chain\nfrom the context requirements"]
    B --> C["u = initial state\nboundary conditions applied at t_start"]
    C --> D["n_steps = round((t_end − t_start) / dt)"]
    D --> E["step k: t = t_start + k·dt\nu_next = step(u, history, t, dt)"]
    E --> F["Boundary conditions applied\nto u_next at t + dt"]
    F --> G["Shift the history\n(history_depth past states)"]
    G --> H{"check_finite"}
    H -->|"non-finite value"| I["divergence snapshot\non_divergence()\nOxiflowError::SolverDivergence"]
    H -->|ok| J{"k+1 multiple\nof save_every?"}
    J -->|yes| K["Save state and time"]
    J -->|no| L{"Last step?"}
    K --> L
    L -->|no| E
    L -->|yes| M["SimulationResult\nstates, times, n_steps"]
```

Each time is computed as `t_start + k·dt`, so the run ends at `t_start + n_steps·dt`, the multiple of `dt` closest to `t_end`. A non-finite value stops the run with `OxiflowError::SolverDivergence` and hands `Solver::on_divergence` a `SimulationSnapshot` of the partial trajectory, never a silent `NaN` propagating to the end.

**Single steps.** The step itself is the `SteppableSolver::step` primitive, which the loop above, the operator splitting and the multi-domain orchestrator all reuse. `SteppableSolver::history_depth` says how many past states a method needs (0 for one-step methods, 1 for BDF2); whoever drives the steps keeps that many.

**Adaptive steps.** DoPri45 chooses its own $\Delta t$ from an embedded error estimate and runs its own loop, with the same divergence handling; it implements `Solver` only (see [Explicit solvers](Explicit-solvers#English)).

## Composing integrators within a domain: operator splitting

**Theory.** When $\mathbf{f}$ is a sum of contributions of different nature, $`\mathbf{f} = \mathbf{f}_1 + \mathbf{f}_2`$ — a stiff reaction and a mild transport, for instance — each can be advanced by the method that suits it. Writing $`\Phi_i(\Delta t)`$ for one step of contribution $i$ alone:

- **Lie–Trotter** splitting, $`\Phi_2(\Delta t) \circ \Phi_1(\Delta t)`$, is first order;
- **Strang** splitting, symmetric, is second order:

```math
\mathbf{u}^{n+1} = \Phi_1(\Delta t / 2) \circ \Phi_2(\Delta t) \circ \Phi_1(\Delta t / 2)(\mathbf{u}^n)
```

The splitting error comes from the fact that the contributions do not commute: if $`\Phi_1`$ and $`\Phi_2`$ commuted, any order of composition would be exact. The symmetry of Strang's scheme cancels the leading error term, the same idea as Crank–Nicolson averaging both ends of a step. The overall order is the lowest of the splitting order and the orders of the sub-integrators, and splitting does not remove the stability limit of an explicit sub-integrator.

For $n \ge 2$ contributions, the symmetric structure extends outward:

```math
\Phi_1(\Delta t/2) \circ \cdots \circ \Phi_{n-1}(\Delta t/2) \circ \Phi_n(\Delta t) \circ \Phi_{n-1}(\Delta t/2) \circ \cdots \circ \Phi_1(\Delta t/2)
```

**oxiflow.** `OperatorSplittingSolver` composes $n \ge 2$ `SplitOperator`s, each with its own `Domain` (same mesh, its own model) and its own `SteppableSolver`, all acting on one shared state. `OperatorSplittingSolver::strang` is the constructor for two contributions. Construction checks that there are at least two operators, that every sub-solver is a one-step method, and that the scheme is `SplittingScheme::Strang`; `SplittingScheme::LieTrotter` is reserved ([DA-037](https://github.com/biface/oxiflow/issues/90)) and refused until a case needs it. The outer `Scenario` carries the sum of the contributions (a `CompositeModel`), which gives the context requirements and the initial state, and a monolithic reference run for comparison. `IntegratorKind::Imex` labels it.

```mermaid
flowchart LR
    A["u_n"] --> B["Φ1 over Δt/2"]
    B --> C["Φ2 over Δt"]
    C --> D["Φ1 over Δt/2"]
    D --> E{"check_finite"}
    E -->|ok| F["u_n+1"]
    E -->|"non-finite value"| G["divergence snapshot\non_divergence()\nSolverDivergence"]
```

![Strang splitting's palindromic composition](strang-splitting.svg)

For $n = 2$, one outer step costs three sub-steps: two half-steps of $`\Phi_1`$ and one full step of $`\Phi_2`$.

This is a coupling in time within one domain's state, not the coupling between domains below.

## Composing domains: multi-domain coupling

**Theory.** Several domains — a channel and a lake, two media in contact — each have their own semi-discrete system, linked at their interfaces. Advancing them together requires a common sequence of instants and a rule for exchanging information between them. The simplest rule advances every domain over the step with the state of the others frozen at the start, then applies the coupling. This is a splitting between the evolution of each domain and the coupling, of Lie type: its error is first order in $\Delta t$ in general, whatever the order of each domain's integrator.

**oxiflow.** `MultiDomainOrchestrator` drives one `SteppableSolver` per domain, so each domain keeps the method that suits its physics, and couples them through `CouplingOperator`s (INV-3). In this first version $\Delta t$ is synchronised across domains ([DA-031](https://github.com/biface/oxiflow/issues/82)): per-domain steps (multirate, sub-cycling) are deferred until a concrete case needs them. `OrchestratorConfig` carries the time configuration and the calculators shared by all domains; the result is a `MultiDomainSimulationResult`.

```mermaid
sequenceDiagram
    participant O as MultiDomainOrchestrator
    participant D as Domain solvers
    participant C as CouplingOperators
    O->>O: Scenario::validate
    loop every step t to t + dt
        O->>D: Phase 1: step every domain from the pre-step state
        Note over D: independent, in parallel above parallel_threshold
        D-->>O: new states, written in sequence
        O->>C: Phase 2: apply each coupling in declaration order
        C-->>O: coupled MultiDomainState
        O->>O: check_finite on every domain, save
    end
```

Phase 1 runs the domains in parallel when the total number of unknowns of all domains reaches `parallel_threshold` (default 5,000, to calibrate on the host: see [Dispatch abaques](Dispatch-abaques#English)); couplings always run in sequence, after every domain has been written. The lahar–lake example (`examples/lahar_lake_wave.rs`) couples a channel and a lake on two grids this way.

## Resuming a run

**Theory.** A one-step method's next state depends only on the current state, the time and the step: restarting from a saved state continues exactly the same sequence. A multistep method also needs its past states; restarting without them means taking its start-up step again, and the restarted run departs from the uninterrupted one.

**oxiflow.** A `SimulationSnapshot` stores the state, the time, the number of steps, the time configuration and the integrator label ([DT-025](https://github.com/biface/oxiflow/issues/66)). To resume, the caller rebuilds the scenario, wraps the model in `PrescribedInitialState` with the saved state, sets the start time with `Scenario::with_t_start`, and runs again. `Scenario::validate` checks that the prescribed state has the size the mesh expects.

```mermaid
sequenceDiagram
    participant U as Caller
    participant S as First run
    participant R as Resumed run
    U->>S: solve up to t_N
    S-->>U: SimulationSnapshot(state, t_N, n_steps)
    U->>U: PrescribedInitialState(model, state)
    U->>U: Scenario::with_t_start(t_N)
    U->>R: solve from t_N
    R-->>U: continuation of the trajectory
```

What a resume reproduces, compared with an uninterrupted run:

- **One-step integrators:** the same states, bit for bit, for a model that does not read the time.
- **Times:** equal to rounding only. The resumed run computes `t_N + k·dt` where the uninterrupted one computes `(N + k)·dt`; a model that reads the time sees those last-bit differences.
- **BDF2:** the snapshot carries no history, so the resumed run starts again with its Backward Euler start-up step and departs from the uninterrupted run from there.

---

<a name="French"></a>
# Intégration temporelle

[🇬🇧 English](#English) | 🇫🇷 Français

Une fois l'espace discrétisé ([Intégration et solveurs numériques](Numerical-integrators#French)), une simulation est un système d'équations différentielles ordinaires à faire avancer dans le temps. Cette page traite la théorie commune à tous les intégrateurs temporels d'oxiflow — ordre, stabilité, raideur —, puis la façon dont oxiflow conduit le temps, compose des intégrateurs dans un domaine et entre domaines, et reprend un calcul. Les intégrateurs eux-mêmes sont décrits dans [Solveurs explicites](Explicit-solvers#French) et [Solveurs implicites](Implicit-solvers#French).

- [Le sujet : faire avancer un système d'EDO](#le-sujet--faire-avancer-un-système-dedo)
- [Précision : consistance et ordre](#précision--consistance-et-ordre)
- [Stabilité : l'équation test](#stabilité--léquation-test)
- [Raideur et limites des pas explicites](#raideur-et-limites-des-pas-explicites)
- [A-stabilité et L-stabilité](#a-stabilité-et-l-stabilité)
- [Comment oxiflow conduit le temps](#comment-oxiflow-conduit-le-temps)
- [Composer des intégrateurs dans un domaine : la séparation d'opérateurs](#composer-des-intégrateurs-dans-un-domaine--la-séparation-dopérateurs)
- [Composer des domaines : le couplage multi-domaines](#composer-des-domaines--le-couplage-multi-domaines)
- [Reprendre un calcul](#reprendre-un-calcul)

---

## Le sujet : faire avancer un système d'EDO

Le système semi-discret est un problème à valeur initiale :

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad \mathbf{u}(t_0) = \mathbf{u}_0
```

Un intégrateur temporel calcule des approximations $`\mathbf{u}^n \approx \mathbf{u}(t^n)`$ aux instants $`t^n = t_0 + n \cdot \Delta t`$, pas à pas. Une méthode **à un pas** calcule $`\mathbf{u}^{n+1}`$ à partir de $`\mathbf{u}^n`$ seul (Euler explicite, RK4, DoPri45, Euler implicite, Crank–Nicolson) ; une méthode **multipas** utilise aussi des états antérieurs (BDF2 utilise $`\mathbf{u}^{n-1}`$). Une méthode est **explicite** si $`\mathbf{u}^{n+1}`$ est donné par une formule d'états connus, **implicite** s'il est la solution d'une équation (voir [Machinerie de résolution](Solving-machinery#French)).

Deux questions décident de la qualité de la suite calculée : s'approche-t-elle de la solution exacte quand $\Delta t$ diminue (précision), et reste-t-elle bornée quand la solution exacte l'est (stabilité) ?

## Précision : consistance et ordre

L'**erreur de troncature locale** $\tau$ est l'erreur que commet un seul pas quand il part de la solution exacte :

```math
\tau^{n+1} = \mathbf{u}(t^{n+1}) - \Phi_{\Delta t}(\mathbf{u}(t^n))
```

où $`\Phi_{\Delta t}`$ est le pas de la méthode. Une méthode est **consistante** si $\tau$ tend vers zéro plus vite que $\Delta t$, et d'**ordre** $q$ si

```math
\tau = O(\Delta t^{q+1})
```

Sur un intervalle fixé $`T = t_{end} - t_0`$, la méthode fait $`T / \Delta t`$ pas, et les erreurs locales s'additionnent en une **erreur globale** d'ordre $\Delta t^q$ : diviser $\Delta t$ par deux divise l'erreur par $2^q$. La consistance seule n'y suffit pas : il faut que les erreurs ne soient pas amplifiées d'un pas à l'autre, ce que garantit la stabilité (consistance et stabilité donnent la convergence).

| Intégrateur | Type | Ordre $q$ | Diviser $\Delta t$ par deux divise l'erreur par |
|---|---|---|---|
| Euler explicite | explicite, à un pas | 1 | 2 |
| Runge–Kutta d'ordre quatre (RK4) | explicite, à un pas | 4 | 16 |
| Dormand–Prince (DoPri45) | explicite, à un pas, adaptatif | 5 (estimation d'erreur d'ordre 4) | 32 |
| Euler implicite | implicite, à un pas | 1 | 2 |
| Crank–Nicolson | implicite, à un pas | 2 | 4 |
| Formule de différentiation rétrograde d'ordre deux (BDF2) | implicite, à deux pas | 2 | 4 |

## Stabilité : l'équation test

La stabilité s'étudie sur l'équation la plus simple qui décroît, l'**équation test**

```math
u' = \lambda \cdot u, \qquad \mathrm{Re}(\lambda) < 0
```

dont la solution exacte $`u(t) = u_0 \cdot e^{\lambda t}`$ tend vers zéro. Un pas d'une méthode à un pas donne

```math
u^{n+1} = R(z) \cdot u^n, \qquad z = \lambda \cdot \Delta t
```

où $R$ est le **facteur d'amplification** de la méthode. Après $n$ pas, $`u^n = R(z)^n \cdot u_0`$ : la solution numérique ne décroît que si $`\lvert R(z) \rvert \le 1`$. L'ensemble des nombres complexes $z$ où c'est le cas est la **région de stabilité** de la méthode.

| Intégrateur | Facteur d'amplification $R(z)$ |
|---|---|
| Euler explicite | $1 + z$ |
| RK4 | $1 + z + z^2/2 + z^3/6 + z^4/24$ |
| Euler implicite | $1/(1 - z)$ |
| Crank–Nicolson | $(1 + z/2)/(1 - z/2)$ |

BDF2, méthode à deux pas, n'a pas de facteur d'amplification unique ; sa stabilité se lit sur les racines de son polynôme caractéristique, avec les mêmes conclusions que ci-dessous.

**D'une équation à un système.** Pour $`\mathbf{u}' = \mathbf{f}(\mathbf{u}, t)`$, le rôle de $\lambda$ est tenu par les valeurs propres $`\lambda_j`$ de la matrice jacobienne $`\partial \mathbf{f} / \partial \mathbf{u}`$ : chaque mode de la solution se comporte comme une équation test, et chaque $`z_j = \lambda_j \cdot \Delta t`$ doit se trouver dans la région de stabilité.

## Raideur et limites des pas explicites

Les valeurs propres d'un système semi-discret dépendent du maillage. Deux cas couvrent la plupart des domaines d'oxiflow :

- **Diffusion** avec le laplacien centré : les valeurs propres sont réelles, entre $`-4 D / \Delta x^2`$ et $0$. Euler explicite, dont la région de stabilité est le disque de centre $-1$ et de rayon $1$, n'est stable que si

```math
\Delta t \le \frac{\Delta x^2}{2 D}
```

- **Transport** à la vitesse $v$ avec un schéma décentré amont : les valeurs propres sont sur un cercle de centre $`-v/\Delta x`$ et de rayon $`v/\Delta x`$. Euler explicite n'est stable que sous la **condition de Courant–Friedrichs–Lewy (CFL)**

```math
\frac{v \cdot \Delta t}{\Delta x} \le 1
```

  Avec un schéma centré, les valeurs propres sont imaginaires pures, hors de la région d'Euler explicite pour tout $\Delta t$ ; RK4, dont la région couvre l'axe imaginaire jusqu'à environ $\pm 2{,}83$, les traite sous une condition de type CFL.

Un système est **raide** quand ses valeurs propres s'étalent sur des ordres de grandeur très différents : certains modes décroissent bien plus vite que la dynamique qui intéresse. La diffusion en est le cas typique : raffiner le maillage d'un facteur 2 multiplie la valeur propre la plus rapide par 4, si bien qu'un $\Delta t$ explicite doit être divisé par 4 pour suivre des modes qui disparaissent presque instantanément et que personne ne cherche à suivre. Une cinétique de réaction ou d'adsorption rapide couplée à un transport lent produit la même situation. C'est alors la limite de stabilité, et non la précision voulue, qui impose $\Delta t$ : c'est la raison d'être des méthodes implicites.

Les intégrateurs explicites d'oxiflow vérifient eux-mêmes la limite advective, avec une borne de 1 sur le nombre de Courant calculé à partir de la vitesse d'onde que déclare le modèle ([DA-073](https://github.com/biface/oxiflow/issues/229)) : Euler explicite et RK4 refusent un pas plus grand, DoPri45 raccourcit le sien ([Solveurs explicites](Explicit-solvers#French), [Intégrateurs spatiaux](Spatial-integrators#contrôle-de-stabilité)). Les intégrateurs implicites n'ont pas cette limite et ne contrôlent pas. La limite de diffusion n'est contrôlée par aucun intégrateur : là, le choix de $\Delta t$ revient à l'appelant.

## A-stabilité et L-stabilité

- Une méthode est **A-stable** si sa région de stabilité contient tout le demi-plan gauche $`\mathrm{Re}(z) < 0`$ : tout mode qui décroît reste borné, quel que soit $\Delta t$. Aucune méthode explicite n'est A-stable, puisqu'un polynôme $R$ croît sans borne. Euler implicite, Crank–Nicolson et BDF2 sont A-stables.
- Une méthode est **L-stable** si elle est A-stable et si de plus $`R(z) \to 0`$ quand $`z \to -\infty`$ : un mode très rapide n'est pas seulement borné mais amorti en un pas, comme le ferait la physique. Euler implicite ($`R \to 0`$) et BDF2 sont L-stables ; Crank–Nicolson ne l'est pas, son facteur tend vers $-1$ : un mode très raide change de signe à chaque pas et décroît lentement.

Aucune de ces propriétés ne dit rien de la précision sur la dynamique lente : Euler implicite amortit fortement tous les modes mais n'est que d'ordre un, Crank–Nicolson est d'ordre deux mais laisse osciller les modes raides. BDF2 réunit l'ordre deux et la L-stabilité, et se trouve à une limite théorique : une méthode multipas linéaire A-stable ne peut pas dépasser l'ordre deux (seconde barrière de Dahlquist). [Solveurs implicites](Implicit-solvers#French) illustre ces comportements sur un mode raide.

## Comment oxiflow conduit le temps

**Configuration.** L'intervalle de temps et le pas sont décrits par `TimeConfiguration` : l'instant final `t_end`, le contrôle du pas, et un `save_every` facultatif qui ne garde dans le résultat qu'un état tous les `save_every` pas. Le contrôle du pas est `StepControl::Fixed { dt }` pour tous les intégrateurs sauf un ; DoPri45 prend `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` et refuse un pas fixe, et les intégrateurs à pas fixe refusent un pas adaptatif. L'instant initial appartient au scénario (`Scenario::single_from`, `Scenario::with_t_start`). L'intégrateur se choisit en construisant un `Solver` ; `IntegratorKind` ne fait qu'étiqueter la méthode utilisée.

**La boucle à pas fixe.** Tous les intégrateurs à pas fixe (Euler explicite, RK4, Euler implicite, Crank–Nicolson, BDF2) passent par le même pilote :

```mermaid
flowchart TD
    A["Scenario::validate"] --> B["Construire la chaîne de calculateurs\nà partir des besoins de contexte"]
    B --> C["u = état initial\nconditions aux limites appliquées à t_start"]
    C --> D["n_steps = round((t_end − t_start) / dt)"]
    D --> E["pas k : t = t_start + k·dt\nu_next = step(u, history, t, dt)"]
    E --> F["Conditions aux limites appliquées\nà u_next à t + dt"]
    F --> G["Décaler l'historique\n(history_depth états passés)"]
    G --> H{"check_finite"}
    H -->|"valeur non finie"| I["instantané de divergence\non_divergence()\nOxiflowError::SolverDivergence"]
    H -->|ok| J{"k+1 multiple\nde save_every ?"}
    J -->|oui| K["Sauvegarder l'état et l'instant"]
    J -->|non| L{"Dernier pas ?"}
    K --> L
    L -->|non| E
    L -->|oui| M["SimulationResult\nstates, times, n_steps"]
```

Chaque instant est calculé comme `t_start + k·dt` : le calcul s'arrête donc à `t_start + n_steps·dt`, le multiple de `dt` le plus proche de `t_end`. Une valeur non finie arrête le calcul sur `OxiflowError::SolverDivergence` et transmet à `Solver::on_divergence` un `SimulationSnapshot` de la trajectoire partielle : jamais de `NaN` silencieux propagé jusqu'à la fin.

**Pas isolés.** Le pas lui-même est la primitive `SteppableSolver::step`, que réutilisent la boucle ci-dessus, la séparation d'opérateurs et l'orchestrateur multi-domaines. `SteppableSolver::history_depth` indique combien d'états passés une méthode demande (0 pour les méthodes à un pas, 1 pour BDF2) ; celui qui conduit les pas en conserve autant.

**Pas adaptatifs.** DoPri45 choisit lui-même son $\Delta t$ à partir d'une estimation d'erreur emboîtée et conduit sa propre boucle, avec le même traitement de la divergence ; il n'implémente que `Solver` (voir [Solveurs explicites](Explicit-solvers#French)).

## Composer des intégrateurs dans un domaine : la séparation d'opérateurs

**Théorie.** Quand $\mathbf{f}$ est une somme de contributions de natures différentes, $`\mathbf{f} = \mathbf{f}_1 + \mathbf{f}_2`$ — une réaction raide et un transport modéré, par exemple —, chacune peut être avancée par la méthode qui lui convient. En notant $`\Phi_i(\Delta t)`$ un pas de la contribution $i$ seule :

- la séparation de **Lie–Trotter**, $`\Phi_2(\Delta t) \circ \Phi_1(\Delta t)`$, est d'ordre un ;
- la séparation de **Strang**, symétrique, est d'ordre deux :

```math
\mathbf{u}^{n+1} = \Phi_1(\Delta t / 2) \circ \Phi_2(\Delta t) \circ \Phi_1(\Delta t / 2)(\mathbf{u}^n)
```

L'erreur de séparation vient de ce que les contributions ne commutent pas : si $`\Phi_1`$ et $`\Phi_2`$ commutaient, tout ordre de composition serait exact. La symétrie du schéma de Strang annule le terme d'erreur principal, la même idée que la moyenne des deux extrémités du pas dans Crank–Nicolson. L'ordre global est le plus faible de l'ordre de la séparation et des ordres des sous-intégrateurs, et la séparation ne supprime pas la limite de stabilité d'un sous-intégrateur explicite.

Pour $n \ge 2$ contributions, la structure symétrique s'étend vers l'extérieur :

```math
\Phi_1(\Delta t/2) \circ \cdots \circ \Phi_{n-1}(\Delta t/2) \circ \Phi_n(\Delta t) \circ \Phi_{n-1}(\Delta t/2) \circ \cdots \circ \Phi_1(\Delta t/2)
```

**oxiflow.** `OperatorSplittingSolver` compose $n \ge 2$ `SplitOperator`, chacun avec son propre `Domain` (même maillage, son propre modèle) et son propre `SteppableSolver`, tous agissant sur un même état partagé. `OperatorSplittingSolver::strang` est le constructeur pour deux contributions. La construction vérifie qu'il y a au moins deux opérateurs, que chaque sous-solveur est une méthode à un pas, et que le schéma est `SplittingScheme::Strang` ; `SplittingScheme::LieTrotter` est réservé ([DA-037](https://github.com/biface/oxiflow/issues/90)) et refusé tant qu'aucun cas ne le demande. Le `Scenario` extérieur porte la somme des contributions (un `CompositeModel`), ce qui fournit les besoins de contexte et l'état initial, et un calcul monolithique de référence pour comparer. `IntegratorKind::Imex` l'étiquette.

```mermaid
flowchart LR
    A["u_n"] --> B["Φ1 sur Δt/2"]
    B --> C["Φ2 sur Δt"]
    C --> D["Φ1 sur Δt/2"]
    D --> E{"check_finite"}
    E -->|ok| F["u_n+1"]
    E -->|"valeur non finie"| G["instantané de divergence\non_divergence()\nSolverDivergence"]
```

![Composition palindromique de la séparation de Strang](strang-splitting.svg)

Pour $n = 2$, un pas extérieur coûte trois sous-pas : deux demi-pas de $`\Phi_1`$ et un pas complet de $`\Phi_2`$.

Il s'agit d'un couplage en temps au sein de l'état d'un seul domaine, pas du couplage entre domaines qui suit.

## Composer des domaines : le couplage multi-domaines

**Théorie.** Plusieurs domaines — un chenal et un lac, deux milieux en contact — ont chacun leur système semi-discret, liés à leurs interfaces. Les faire avancer ensemble demande une suite commune d'instants et une règle d'échange entre eux. La règle la plus simple fait avancer chaque domaine sur le pas avec l'état des autres figé au début, puis applique le couplage. C'est une séparation entre l'évolution de chaque domaine et le couplage, de type Lie : son erreur est d'ordre un en $\Delta t$ en général, quel que soit l'ordre de l'intégrateur de chaque domaine.

**oxiflow.** `MultiDomainOrchestrator` conduit un `SteppableSolver` par domaine, si bien que chaque domaine garde la méthode qui convient à sa physique, et les couple par des `CouplingOperator` (INV-3). Dans cette première version, $\Delta t$ est synchronisé entre les domaines ([DA-031](https://github.com/biface/oxiflow/issues/82)) : les pas propres à chaque domaine (multirate, sous-cyclage) sont reportés jusqu'à ce qu'un cas concret les demande. `OrchestratorConfig` porte la configuration temporelle et les calculateurs partagés par tous les domaines ; le résultat est un `MultiDomainSimulationResult`.

```mermaid
sequenceDiagram
    participant O as MultiDomainOrchestrator
    participant D as Solveurs des domaines
    participant C as CouplingOperators
    O->>O: Scenario::validate
    loop chaque pas de t à t + dt
        O->>D: Phase 1 : avancer chaque domaine depuis l'état d'avant le pas
        Note over D: indépendants, en parallèle au-delà de parallel_threshold
        D-->>O: nouveaux états, écrits en séquence
        O->>C: Phase 2 : appliquer chaque couplage dans l'ordre de déclaration
        C-->>O: MultiDomainState couplé
        O->>O: check_finite sur chaque domaine, sauvegarde
    end
```

La phase 1 exécute les domaines en parallèle quand le nombre total d'inconnues de tous les domaines atteint `parallel_threshold` (5 000 par défaut, à calibrer sur la machine : voir [Abaques de dispatch](Dispatch-abaques#French)) ; les couplages s'exécutent toujours en séquence, une fois tous les domaines écrits. L'exemple lahar–lac (`examples/lahar_lake_wave.rs`) couple ainsi un chenal et un lac sur deux grilles.

## Reprendre un calcul

**Théorie.** L'état suivant d'une méthode à un pas ne dépend que de l'état courant, de l'instant et du pas : repartir d'un état sauvegardé poursuit exactement la même suite. Une méthode multipas demande aussi ses états passés ; repartir sans eux oblige à refaire son pas de démarrage, et le calcul repris s'écarte du calcul ininterrompu.

**oxiflow.** Un `SimulationSnapshot` conserve l'état, l'instant, le nombre de pas, la configuration temporelle et l'étiquette de l'intégrateur ([DT-025](https://github.com/biface/oxiflow/issues/66)). Pour reprendre, l'appelant reconstruit le scénario, enveloppe le modèle dans `PrescribedInitialState` avec l'état sauvegardé, fixe l'instant initial par `Scenario::with_t_start` et relance. `Scenario::validate` vérifie que l'état imposé a la taille qu'attend le maillage.

```mermaid
sequenceDiagram
    participant U as Appelant
    participant S as Premier calcul
    participant R as Calcul repris
    U->>S: solve jusqu'à t_N
    S-->>U: SimulationSnapshot(state, t_N, n_steps)
    U->>U: PrescribedInitialState(model, state)
    U->>U: Scenario::with_t_start(t_N)
    U->>R: solve depuis t_N
    R-->>U: suite de la trajectoire
```

Ce qu'une reprise reproduit, par rapport à un calcul ininterrompu :

- **Intégrateurs à un pas :** les mêmes états, bit à bit, pour un modèle qui ne lit pas le temps.
- **Instants :** égaux à l'arrondi près seulement. Le calcul repris calcule `t_N + k·dt` là où le calcul ininterrompu calcule `(N + k)·dt` ; un modèle qui lit le temps voit ces écarts sur les derniers bits.
- **BDF2 :** l'instantané ne porte pas d'historique, le calcul repris recommence donc par son pas de démarrage en Euler implicite et s'écarte du calcul ininterrompu à partir de là.
