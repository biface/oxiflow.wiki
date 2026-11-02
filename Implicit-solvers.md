<a name="English"></a>
# Implicit solvers

🇬🇧 English | [🇫🇷 Français](#French)

An implicit integrator evaluates the slope at the state it is looking for, so each step is an equation to solve. This page starts from that equation: how it is written as a residual to cancel, why one linear solve is enough when $\mathbf{f}$ is affine, and how Newton's method handles the general case. It then shows that oxiflow's three implicit integrators — Backward Euler, Crank–Nicolson and BDF2 — lead to the same kind of equation, and how each is organised and run. Stability is introduced with a two-line example in [Numerical integrators](Numerical-integrators#English), and its precise notions (A-stability, L-stability, stiffness) are defined in [Temporal integration](Temporal-integration#English); the details of the resolution (stopping criteria, Jacobian, dense or banded linear system) are in [Solving machinery](Solving-machinery#English).

- [The subject: an equation at every step](#the-subject-an-equation-at-every-step)
- [Cancelling the residual](#cancelling-the-residual)
- [One residual for every implicit integrator](#one-residual-for-every-implicit-integrator)
- [Backward Euler](#backward-euler)
- [Crank–Nicolson](#cranknicolson)
- [Second-order backward differentiation formula (BDF2)](#second-order-backward-differentiation-formula-bdf2)
- [Configuring an implicit solver](#configuring-an-implicit-solver)
- [Choosing an implicit integrator](#choosing-an-implicit-integrator)

---

## The subject: an equation at every step

Over one step, the explicit and the implicit Euler methods differ only in where the slope is taken:

```math
\text{explicit:} \quad \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\text{implicit:} \quad \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

The explicit step is a formula: everything on the right is known. In the implicit step the unknown $\mathbf{u}^{n+1}$ appears on both sides; the step is no longer computed, it is *solved*.

The reward is stability. Taking the slope at the end of the step makes the method A-stable: on a stiff problem — diffusion on a fine mesh, fast reaction or adsorption kinetics — $\Delta t$ is no longer limited by the fastest modes, only by the accuracy wanted on the dynamics of interest (see [Temporal integration](Temporal-integration#English)). The price is an equation of $N$ unknowns at every step.

## Cancelling the residual

Moving every term to one side turns the step into the search for the root of a function, the **residual**:

```math
\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{u}^{n+1} - \mathbf{u}^n - \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) = \mathbf{0}
```

For any candidate $\mathbf{u}$, $\mathbf{R}(\mathbf{u})$ measures by how much $\mathbf{u}$ fails to satisfy the step; the step is solved when the residual vanishes. How hard that is depends on the shape of $\mathbf{f}$.

### When f is affine: one linear solve

If $\mathbf{f}$ is affine in $\mathbf{u}$ — first order, $`\mathbf{f}(\mathbf{u}, t) = A \cdot \mathbf{u} + \mathbf{b}(t)`$ with a constant matrix $A$, as for linear diffusion — the residual is affine too, a straight line in one dimension:

```math
\mathbf{R}(\mathbf{u}) = (I - \Delta t \cdot A) \cdot \mathbf{u} - \mathbf{u}^n - \Delta t \cdot \mathbf{b}(t^{n+1})
```

Its root is obtained in one go, by a single linear solve:

```math
(I - \Delta t \cdot A) \cdot \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{b}(t^{n+1})
```

### When f is nonlinear: Newton's method

Adsorption isotherms, reaction terms, Burgers' advection make $\mathbf{f}$ nonlinear. The residual is then a curve, and no single linear solve lands on its root. The simplest remedy is Newton's method, which builds a sequence of estimates $`\mathbf{u}_0, \mathbf{u}_1, \mathbf{u}_2, \dots`$ converging to $\mathbf{u}^{n+1}$:

1. **Start** from a known state, the previous one: $`\mathbf{u}_0 = \mathbf{u}^n`$.
2. **Linearise.** Near the current estimate $`\mathbf{u}_k`$, replace $\mathbf{f}$ by its tangent, its first-order expansion with the Jacobian matrix $`J = \partial \mathbf{f} / \partial \mathbf{u}`$:

```math
\mathbf{f}(\mathbf{u}, t^{n+1}) \approx \mathbf{f}(\mathbf{u}_k, t^{n+1}) + J(\mathbf{u}_k) \cdot (\mathbf{u} - \mathbf{u}_k)
```

   so that the residual becomes affine around $`\mathbf{u}_k`$:

```math
\mathbf{R}(\mathbf{u}) \approx \mathbf{R}(\mathbf{u}_k) + (I - \Delta t \cdot J(\mathbf{u}_k)) \cdot (\mathbf{u} - \mathbf{u}_k)
```

3. **Solve the affine case.** Setting this approximation to zero gives the correction $`\delta\mathbf{u}_k`$ by one linear solve:

```math
(I - \Delta t \cdot J(\mathbf{u}_k)) \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)
```

4. **Update** the estimate:

```math
\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k = \mathbf{u}_k - (I - \Delta t \cdot J(\mathbf{u}_k))^{-1} \cdot \mathbf{R}(\mathbf{u}_k)
```

5. **Test.** The step is done when the residual at the new estimate is small enough:

```math
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert < \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert \quad \Longrightarrow \quad \mathbf{u}^{n+1} = \mathbf{u}_{k+1}
```

   Otherwise the loop goes back to step 2 from the new estimate, as long as the iteration budget — the maximum number of iterations allowed in one step — is not spent; past it, the step fails rather than return an inaccurate state.

Each correction is only approximate because the tangent is not the curve, but near the root the error is roughly squared at every iteration, so a few iterations usually suffice. The affine case is the special case where the tangent is the function itself: the first correction lands exactly on $\mathbf{u}^{n+1}$.

![Newton-Raphson tangent-line convergence](newton-iteration.svg)

```mermaid
flowchart TD
    A["Implicit step: R(u_n+1) = 0"] --> B{"f affine in u?"}
    B -->|"yes: R is a straight line"| C["One linear solve\nu_n+1 exact"]
    B -->|"no: R is a curve"| S["u_0 = u_n"]
    S --> D["Tangent of f at u_k\n(Jacobian J)"]
    D --> E["Linear solve for the correction δu_k"]
    E --> F["u_k+1 = u_k + δu_k"]
    F --> G{"Residual at u_k+1\nsmall enough?"}
    G -->|yes| H["u_n+1 = u_k+1"]
    G -->|"no, budget left"| D
    G -->|"no, budget exhausted"| I["NewtonNotConverged"]
```

**What oxiflow does with this.** oxiflow does not ask the model whether $\mathbf{f}$ is affine: it always runs the Newton loop, and on an affine $\mathbf{f}$ the first correction already satisfies the stopping criterion. Nor does it ask the model for its Jacobian: $J$ is approximated by finite differences of $\mathbf{f}$, so a model only ever provides `compute_physics`. By default the Jacobian is computed once per step, at $`\mathbf{u}_0`$, and reused for every correction (*modified* Newton): each iteration is cheaper, but the error then decreases by a roughly constant factor per iteration instead of being squared; recomputing it at every estimate, as in step 2, is the `JacobianStrategy::FullNewton` option. The default budget is a single iteration, enough for an affine $\mathbf{f}$; a nonlinear model needs a larger budget, set with `with_max_newton_iterations`, otherwise the step stops with `OxiflowError::NewtonNotConverged` instead of returning an unconverged state.

## One residual for every implicit integrator

Backward Euler, Crank–Nicolson and BDF2 differ in how they weigh the slope and the past states, but each step can be written as the same residual shape:

```math
\mathbf{R}(\mathbf{u}) = \alpha \cdot (\mathbf{u} - \mathbf{u}^{*}) - c \cdot \mathbf{f}(\mathbf{u}, t^{n+1})
```

where only three quantities change from one integrator to another: a coefficient $\alpha$, a coefficient $c$ in front of the unknown slope, and a known vector $`\mathbf{u}^{*}`$ gathering everything computed from past states.

| Integrator | $\alpha$ | $c$ | $`\mathbf{u}^{*}`$ |
|---|---|---|---|
| Backward Euler | $1$ | $\Delta t$ | $\mathbf{u}^n$ |
| Crank–Nicolson | $1$ | $\Delta t / 2$ | $`\mathbf{u}^n + \frac{\Delta t}{2} \cdot \mathbf{f}(\mathbf{u}^n, t^n)`$ |
| BDF2 | $3/2$ | $\Delta t$ | $`(4 \cdot \mathbf{u}^n - \mathbf{u}^{n-1}) / 3`$ |

Each Newton correction then solves

```math
(\alpha \cdot I - c \cdot J(\mathbf{u}_k)) \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)
```

This is why oxiflow has a single Newton loop, a single residual, a single Jacobian computation and a single choice of storage for the three integrators: each one only supplies its triple $`(\alpha, c, \mathbf{u}^{*})`$.

---

## Backward Euler

### Principle

The slope is taken at the end of the step, the formula of the first section. Backward Euler is first order; its amplification factor is

```math
R(z) = \frac{1}{1 - z}
```

which stays below 1 in magnitude on the whole left half-plane (A-stable) and tends to 0 when $z \to -\infty$ (L-stable): a very stiff mode is damped out in one step, as the physics would do. The price of that strong damping is accuracy: the method also damps the slow modes somewhat, and its error only decreases linearly with $\Delta t$.

![Backward Euler A-stability region vs. Forward Euler's bounded disk](backward-euler-stability.svg)

### How oxiflow runs it

```mermaid
flowchart TD
    A["f(u_n) evaluated\n(contractual order: calculators, boundary conditions, compute_physics)"] --> B["Triple: α = 1, c = Δt, u* = u_n"]
    B --> C{"Banded solver configured,\nbandwidth given and N > sparse_threshold?"}
    C -->|no| D["Dense system α·I − c·J"]
    C -->|yes| E["Banded system α·I − c·J"]
    D --> F["Newton loop"]
    E --> F
    F --> G["u_next"]
```

`BackwardEulerSolver` implements `Solver`, through the common fixed-step loop of [Temporal integration](Temporal-integration#English), and `SteppableSolver::step` with no past state (`history_depth() = 0`), so it can be a sub-integrator of the operator splitting or of the orchestrator. Built with `BackwardEulerSolver::new()`, it uses the zero-config Newton settings: a single iteration, a frozen Jacobian (`JacobianStrategy::ModifiedFrozen`), and a residual tolerance of $`10^{-5}`$ absolute and $`10^{-6}`$ relative — exact on affine problems. The state is a `ContextValue::ScalarField` or a `ContextValue::VectorField`. `IntegratorKind::BackwardEuler` labels it.

- **Cost per step:** one evaluation of the Jacobian (by finite differences of $\mathbf{f}$) and one linear solve per Newton iteration, plus one evaluation of $\mathbf{f}$ for each residual; in exchange, a $\Delta t$ limited by accuracy alone.
- **Divergence:** `OxiflowError::NewtonNotConverged` if the budget runs out before the criterion is met; otherwise the fixed-step loop checks every state and stops on a non-finite value with `OxiflowError::SolverDivergence` and a `SimulationSnapshot`.

---

## Crank–Nicolson

### Principle

The slope is the average of the slopes at both ends of the step, the trapezoidal rule:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{2} \cdot (\mathbf{f}(\mathbf{u}^n, t^n) + \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}))
```

Backward Euler and Crank–Nicolson are the two implicit members of the **θ-method** family,

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot (\theta \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) + (1 - \theta) \cdot \mathbf{f}(\mathbf{u}^n, t^n))
```

with $\theta = 1$ for Backward Euler and $\theta = 1/2$ for Crank–Nicolson ($\theta = 0$ would be Forward Euler). Only $\theta = 1/2$ is second order: the symmetric average cancels the first-order error term. Its amplification factor

```math
R(z) = \frac{1 + z/2}{1 - z/2}
```

stays below 1 in magnitude on the whole left half-plane (A-stable) but tends to $-1$ when $z \to -\infty$: Crank–Nicolson is not L-stable. A very stiff mode is not damped out; it changes sign at every step and decays slowly, which shows as oscillations near sharp fronts or discontinuous initial data.

![Crank-Nicolson: converges via a decaying, sign-flipping oscillation](crank-nicolson-stability.svg)

### How oxiflow runs it

Exactly as Backward Euler, with the triple $\alpha = 1$, $c = \Delta t / 2$, $`\mathbf{u}^{*} = \mathbf{u}^n + \frac{\Delta t}{2} \cdot \mathbf{f}(\mathbf{u}^n, t^n)`$: the slope at the start of the step is evaluated once, then the same Newton loop and the same dense or banded choice apply. `CrankNicolsonSolver` has the same builders and the same zero-config settings as `BackwardEulerSolver`; `IntegratorKind::CrankNicolson` labels it.

- **Cost per step:** that of Backward Euler plus the evaluation of $\mathbf{f}(\mathbf{u}^n)$, for second-order accuracy.
- **Divergence:** as Backward Euler. A run that oscillates without diverging is the method's lack of L-stability, not a fault: BDF2 or Backward Euler damp those modes.

---

## Second-order backward differentiation formula (BDF2)

### Principle

Instead of averaging slopes, BDF2 approximates the time derivative at $t^{n+1}$ by differentiating the parabola through the last three states, and sets it equal to the slope at $t^{n+1}$:

```math
\frac{3 \cdot \mathbf{u}^{n+1} - 4 \cdot \mathbf{u}^n + \mathbf{u}^{n-1}}{2 \cdot \Delta t} = \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

It is a two-step method: it needs $`\mathbf{u}^{n-1}`$ in addition to $\mathbf{u}^n$. It is second order, A-stable and L-stable — it combines the accuracy of Crank–Nicolson with the damping of Backward Euler — and sits at Dahlquist's barrier: no A-stable linear multistep method exceeds order 2.

**Start-up.** On the first step there is no $`\mathbf{u}^{n-1}`$: the first step is a Backward Euler step, after which BDF2 has the history it needs.

![BDF2 multistep dependency and Backward-Euler bootstrap](bdf2-multistep.svg)

### How oxiflow runs it

```mermaid
flowchart TD
    A{"Past state u_n−1 available?"}
    A -->|"no: first step"| B["Backward Euler step\nα = 1, c = Δt, u* = u_n"]
    A -->|yes| C["BDF2 step\nα = 3/2, c = Δt, u* = (4·u_n − u_n−1)/3"]
    B --> D["Same Newton loop, same settings\ndense or banded system"]
    C --> D
    D --> E["u_next, u_n kept as history"]
```

`BDF2Solver` declares `history_depth() = 1`: the fixed-step loop, the operator splitting or the orchestrator keeps the previous state and passes it to each step. Both the start-up step and the BDF2 steps go through the same Newton loop with the solver's own settings, so a nonlinear model configured with a larger budget is solved to the same tolerance from the very first step. `BDF2Solver` has the same builders as the two others, including the banded ones; `IntegratorKind::BDF2` labels it.

- **Cost per step:** that of Backward Euler — one Newton resolution per step — with one extra state kept in memory.
- **Divergence:** as Backward Euler, start-up step included.
- **Resuming a run:** a `SimulationSnapshot` carries no history, so a resumed BDF2 run starts again with a Backward Euler step and departs from the uninterrupted run from there (see [Temporal integration](Temporal-integration#English)).

The higher-order formulas of the family (BDF3 to BDF6) are not implemented; they lose A-stability, and none of oxiflow's current domains needs them.

---

## Configuring an implicit solver

The three solvers share the same builders; each one changes a single setting and leaves the others at their defaults.

| Builder | Setting | Default |
|---|---|---|
| `with_max_newton_iterations` | Newton iteration budget | 1 |
| `with_newton_convergence` | stopping criterion (`NewtonConvergence`) | residual, $`10^{-5}`$ absolute, $`10^{-6}`$ relative |
| `with_jacobian_strategy` | when the Jacobian is recomputed (`JacobianStrategy`) | `ModifiedFrozen`: once per step |
| `with_linear_solver` | dense linear solver (`LinearSolver`) | `NalgebraDenseSolver` |
| `with_sparse_solver` | banded linear solver (`SparseLinearSolver`), `sparse` feature | none: dense system |
| `with_jacobian_bandwidth` | half-bandwidth of the Jacobian, `sparse` feature | none |
| `with_sparse_threshold` | size above which the banded system is used, `sparse` feature | 100 unknowns |
| `with_parallel_threshold` | size above which the Jacobian is assembled in parallel, `parallel` feature | see [Dispatch abaques](Dispatch-abaques#English) |

With the `sparse` and `serde` features, the same settings can come from a configuration file through `IntegratorSpec`, which has one variant per implicit integrator (`BackwardEuler`, `CrankNicolson`, `BDF2`) with the same fields and the same defaults as the builders. [Solving machinery](Solving-machinery#English) explains what each setting changes in the resolution.

## Choosing an implicit integrator

| Situation | Integrator |
|---|---|
| Very stiff problem, robustness first, first-order accuracy acceptable | Backward Euler |
| Smooth solution, second order wanted, no sharp front | Crank–Nicolson |
| Stiff problem with sharp fronts or discontinuous data, second order wanted | BDF2 |
| Several terms of very different stiffness in one domain | operator splitting, with an implicit sub-integrator for the stiff term (see [Temporal integration](Temporal-integration#English)) |

---

<a name="French"></a>
# Solveurs implicites

[🇬🇧 English](#English) | 🇫🇷 Français

Un intégrateur implicite évalue la pente en l'état qu'il cherche : chaque pas est donc une équation à résoudre. Cette page part de cette équation : comment elle s'écrit comme un résidu à annuler, pourquoi une seule résolution linéaire suffit quand $\mathbf{f}$ est affine, et comment la méthode de Newton traite le cas général. Elle montre ensuite que les trois intégrateurs implicites d'oxiflow — Euler implicite, Crank–Nicolson et BDF2 — conduisent au même type d'équation, et comment chacun est organisé et exécuté. La stabilité est introduite sur un exemple en deux lignes dans [Intégration et solveurs numériques](Numerical-integrators#French), et ses notions précises (A-stabilité, L-stabilité, raideur) sont définies dans [Intégration temporelle](Temporal-integration#French) ; le détail de la résolution (critères d'arrêt, jacobien, système linéaire dense ou bande) se trouve dans [Machinerie de résolution](Solving-machinery#French).

- [Le sujet : une équation à chaque pas](#le-sujet--une-équation-à-chaque-pas)
- [Annuler le résidu](#annuler-le-résidu)
- [Un même résidu pour tous les intégrateurs implicites](#un-même-résidu-pour-tous-les-intégrateurs-implicites)
- [Euler implicite](#euler-implicite)
- [Crank–Nicolson](#cranknicolson-1)
- [Formule de différentiation rétrograde d'ordre deux (BDF2)](#formule-de-différentiation-rétrograde-dordre-deux-bdf2)
- [Régler un solveur implicite](#régler-un-solveur-implicite)
- [Choisir un intégrateur implicite](#choisir-un-intégrateur-implicite)

---

## Le sujet : une équation à chaque pas

Sur un pas, les méthodes d'Euler explicite et implicite ne diffèrent que par l'endroit où la pente est prise :

```math
\text{explicite :} \quad \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\text{implicite :} \quad \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

Le pas explicite est une formule : tout ce qui est à droite est connu. Dans le pas implicite, l'inconnue $\mathbf{u}^{n+1}$ apparaît des deux côtés ; le pas ne se calcule plus, il se *résout*.

La contrepartie est la stabilité. Prendre la pente à la fin du pas rend la méthode A-stable : sur un problème raide — diffusion sur maillage fin, cinétique de réaction ou d'adsorption rapide —, $\Delta t$ n'est plus limité par les modes les plus rapides, seulement par la précision voulue sur la dynamique qui intéresse (voir [Intégration temporelle](Temporal-integration#French)). Le prix est une équation à $N$ inconnues à chaque pas.

## Annuler le résidu

En passant tous les termes du même côté, le pas devient la recherche de la racine d'une fonction, le **résidu** :

```math
\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{u}^{n+1} - \mathbf{u}^n - \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) = \mathbf{0}
```

Pour tout candidat $\mathbf{u}$, $\mathbf{R}(\mathbf{u})$ mesure de combien $\mathbf{u}$ manque à satisfaire le pas ; le pas est résolu quand le résidu s'annule. La difficulté dépend de la forme de $\mathbf{f}$.

### Quand f est affine : une seule résolution linéaire

Si $\mathbf{f}$ est affine en $\mathbf{u}$ — ordre un, $`\mathbf{f}(\mathbf{u}, t) = A \cdot \mathbf{u} + \mathbf{b}(t)`$ avec une matrice $A$ constante, comme pour la diffusion linéaire —, le résidu est affine lui aussi, une droite en dimension un :

```math
\mathbf{R}(\mathbf{u}) = (I - \Delta t \cdot A) \cdot \mathbf{u} - \mathbf{u}^n - \Delta t \cdot \mathbf{b}(t^{n+1})
```

Sa racine s'obtient d'un coup, par une seule résolution linéaire :

```math
(I - \Delta t \cdot A) \cdot \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{b}(t^{n+1})
```

### Quand f est non linéaire : la méthode de Newton

Les isothermes d'adsorption, les termes de réaction, l'advection de Burgers rendent $\mathbf{f}$ non linéaire. Le résidu est alors une courbe, et aucune résolution linéaire unique ne tombe sur sa racine. Le remède le plus simple est la méthode de Newton, qui construit une suite d'estimations $`\mathbf{u}_0, \mathbf{u}_1, \mathbf{u}_2, \dots`$ qui converge vers $\mathbf{u}^{n+1}$ :

1. **Partir** d'un état connu, le précédent : $`\mathbf{u}_0 = \mathbf{u}^n`$.
2. **Linéariser.** Près de l'estimation courante $`\mathbf{u}_k`$, remplacer $\mathbf{f}$ par sa tangente, son développement au premier ordre avec la matrice jacobienne $`J = \partial \mathbf{f} / \partial \mathbf{u}`$ :

```math
\mathbf{f}(\mathbf{u}, t^{n+1}) \approx \mathbf{f}(\mathbf{u}_k, t^{n+1}) + J(\mathbf{u}_k) \cdot (\mathbf{u} - \mathbf{u}_k)
```

   ce qui rend le résidu affine autour de $`\mathbf{u}_k`$ :

```math
\mathbf{R}(\mathbf{u}) \approx \mathbf{R}(\mathbf{u}_k) + (I - \Delta t \cdot J(\mathbf{u}_k)) \cdot (\mathbf{u} - \mathbf{u}_k)
```

3. **Résoudre le cas affine.** Annuler cette approximation donne la correction $`\delta\mathbf{u}_k`$ par une résolution linéaire :

```math
(I - \Delta t \cdot J(\mathbf{u}_k)) \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)
```

4. **Mettre à jour** l'estimation :

```math
\mathbf{u}_{k+1} = \mathbf{u}_k + \delta\mathbf{u}_k = \mathbf{u}_k - (I - \Delta t \cdot J(\mathbf{u}_k))^{-1} \cdot \mathbf{R}(\mathbf{u}_k)
```

5. **Tester.** Le pas est terminé quand le résidu en la nouvelle estimation est assez petit :

```math
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert < \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert \quad \Longrightarrow \quad \mathbf{u}^{n+1} = \mathbf{u}_{k+1}
```

   Sinon, la boucle reprend à l'étape 2 depuis la nouvelle estimation, tant que le budget d'itérations — le nombre maximal d'itérations permis dans un pas — n'est pas épuisé ; au-delà, le pas échoue plutôt que de rendre un état inexact.

Chaque correction n'est qu'approchée, parce que la tangente n'est pas la courbe ; mais près de la racine l'erreur est à peu près élevée au carré à chaque itération, et quelques itérations suffisent en général. Le cas affine est le cas particulier où la tangente est la fonction elle-même : la première correction tombe exactement sur $\mathbf{u}^{n+1}$.

![Convergence par tangentes successives (Newton-Raphson)](newton-iteration.svg)

```mermaid
flowchart TD
    A["Pas implicite : R(u_n+1) = 0"] --> B{"f affine en u ?"}
    B -->|"oui : R est une droite"| C["Une résolution linéaire\nu_n+1 exact"]
    B -->|"non : R est une courbe"| S["u_0 = u_n"]
    S --> D["Tangente de f en u_k\n(jacobien J)"]
    D --> E["Résolution linéaire de la correction δu_k"]
    E --> F["u_k+1 = u_k + δu_k"]
    F --> G{"Résidu en u_k+1\nassez petit ?"}
    G -->|oui| H["u_n+1 = u_k+1"]
    G -->|"non, budget restant"| D
    G -->|"non, budget épuisé"| I["NewtonNotConverged"]
```

**Ce qu'oxiflow en fait.** oxiflow ne demande pas au modèle si $\mathbf{f}$ est affine : il exécute toujours la boucle de Newton, et sur un $\mathbf{f}$ affine la première correction satisfait déjà le critère d'arrêt. Il ne lui demande pas non plus son jacobien : $J$ est approché par différences finies de $\mathbf{f}$, si bien qu'un modèle ne fournit jamais que `compute_physics`. Par défaut, le jacobien est calculé une fois par pas, en $`\mathbf{u}_0`$, et réutilisé pour toutes les corrections (Newton *modifié*) : chaque itération coûte moins, mais l'erreur diminue alors d'un facteur à peu près constant par itération au lieu d'être élevée au carré ; le recalculer en chaque estimation, comme à l'étape 2, est l'option `JacobianStrategy::FullNewton`. Le budget par défaut est d'une seule itération, ce qui suffit pour un $\mathbf{f}$ affine ; un modèle non linéaire demande un budget plus grand, réglé par `with_max_newton_iterations`, faute de quoi le pas s'arrête sur `OxiflowError::NewtonNotConverged` au lieu de rendre un état non convergé.

## Un même résidu pour tous les intégrateurs implicites

Euler implicite, Crank–Nicolson et BDF2 diffèrent par la façon de pondérer la pente et les états passés, mais chaque pas s'écrit avec la même forme de résidu :

```math
\mathbf{R}(\mathbf{u}) = \alpha \cdot (\mathbf{u} - \mathbf{u}^{*}) - c \cdot \mathbf{f}(\mathbf{u}, t^{n+1})
```

où trois grandeurs seulement changent d'un intégrateur à l'autre : un coefficient $\alpha$, un coefficient $c$ devant la pente inconnue, et un vecteur connu $`\mathbf{u}^{*}`$ qui rassemble tout ce qui se calcule à partir des états passés.

| Intégrateur | $\alpha$ | $c$ | $`\mathbf{u}^{*}`$ |
|---|---|---|---|
| Euler implicite | $1$ | $\Delta t$ | $\mathbf{u}^n$ |
| Crank–Nicolson | $1$ | $\Delta t / 2$ | $`\mathbf{u}^n + \frac{\Delta t}{2} \cdot \mathbf{f}(\mathbf{u}^n, t^n)`$ |
| BDF2 | $3/2$ | $\Delta t$ | $`(4 \cdot \mathbf{u}^n - \mathbf{u}^{n-1}) / 3`$ |

Chaque correction de Newton résout alors

```math
(\alpha \cdot I - c \cdot J(\mathbf{u}_k)) \cdot \delta\mathbf{u}_k = -\mathbf{R}(\mathbf{u}_k)
```

C'est pourquoi oxiflow n'a qu'une boucle de Newton, un résidu, un calcul de jacobien et un choix de stockage pour les trois intégrateurs : chacun ne fournit que son triplet $`(\alpha, c, \mathbf{u}^{*})`$.

---

## Euler implicite

### Principe

La pente est prise à la fin du pas, la formule de la première section. Euler implicite est d'ordre un ; son facteur d'amplification est

```math
R(z) = \frac{1}{1 - z}
```

qui reste inférieur à 1 en module sur tout le demi-plan gauche (A-stable) et tend vers 0 quand $z \to -\infty$ (L-stable) : un mode très raide est amorti en un pas, comme le ferait la physique. Le prix de cet amortissement fort est la précision : la méthode amortit aussi un peu les modes lents, et son erreur ne décroît que linéairement avec $\Delta t$.

![Région de A-stabilité d'Euler implicite comparée au disque borné d'Euler explicite](backward-euler-stability.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart TD
    A["f(u_n) évalué\n(ordre contractuel : calculateurs, conditions aux limites, compute_physics)"] --> B["Triplet : α = 1, c = Δt, u* = u_n"]
    B --> C{"Solveur bande configuré,\nlargeur de bande fournie et N > sparse_threshold ?"}
    C -->|non| D["Système dense α·I − c·J"]
    C -->|oui| E["Système bande α·I − c·J"]
    D --> F["Boucle de Newton"]
    E --> F
    F --> G["u_next"]
```

`BackwardEulerSolver` implémente `Solver`, par la boucle à pas fixe commune d'[Intégration temporelle](Temporal-integration#French), et `SteppableSolver::step` sans état passé (`history_depth() = 0`) : il peut donc être sous-intégrateur de la séparation d'opérateurs ou de l'orchestrateur. Construit par `BackwardEulerSolver::new()`, il utilise les réglages de Newton zéro-config : une seule itération, un jacobien figé (`JacobianStrategy::ModifiedFrozen`) et une tolérance sur le résidu de $`10^{-5}`$ en absolu et $`10^{-6}`$ en relatif — exacts sur les problèmes affines. L'état est un `ContextValue::ScalarField` ou un `ContextValue::VectorField`. `IntegratorKind::BackwardEuler` l'étiquette.

- **Coût par pas :** une évaluation du jacobien (par différences finies de $\mathbf{f}$) et une résolution linéaire par itération de Newton, plus une évaluation de $\mathbf{f}$ par résidu ; en échange, un $\Delta t$ limité par la seule précision.
- **Divergence :** `OxiflowError::NewtonNotConverged` si le budget s'épuise avant que le critère soit atteint ; sinon, la boucle à pas fixe contrôle chaque état et s'arrête sur une valeur non finie avec `OxiflowError::SolverDivergence` et un `SimulationSnapshot`.

---

## Crank–Nicolson

### Principe

La pente est la moyenne des pentes aux deux extrémités du pas, la règle des trapèzes :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{2} \cdot (\mathbf{f}(\mathbf{u}^n, t^n) + \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}))
```

Euler implicite et Crank–Nicolson sont les deux membres implicites de la famille de la **θ-méthode**,

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot (\theta \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) + (1 - \theta) \cdot \mathbf{f}(\mathbf{u}^n, t^n))
```

avec $\theta = 1$ pour Euler implicite et $\theta = 1/2$ pour Crank–Nicolson ($\theta = 0$ serait Euler explicite). Seul $\theta = 1/2$ est d'ordre deux : la moyenne symétrique annule le terme d'erreur d'ordre un. Son facteur d'amplification

```math
R(z) = \frac{1 + z/2}{1 - z/2}
```

reste inférieur à 1 en module sur tout le demi-plan gauche (A-stable) mais tend vers $-1$ quand $z \to -\infty$ : Crank–Nicolson n'est pas L-stable. Un mode très raide n'est pas amorti ; il change de signe à chaque pas et décroît lentement, ce qui se voit sous forme d'oscillations près des fronts raides ou de données initiales discontinues.

![Crank–Nicolson : convergence par une oscillation qui change de signe et s'amortit](crank-nicolson-stability.svg)

### Comment oxiflow l'exécute

Exactement comme Euler implicite, avec le triplet $\alpha = 1$, $c = \Delta t / 2$, $`\mathbf{u}^{*} = \mathbf{u}^n + \frac{\Delta t}{2} \cdot \mathbf{f}(\mathbf{u}^n, t^n)`$ : la pente au début du pas est évaluée une fois, puis la même boucle de Newton et le même choix dense ou bande s'appliquent. `CrankNicolsonSolver` a les mêmes builders et les mêmes réglages zéro-config que `BackwardEulerSolver` ; `IntegratorKind::CrankNicolson` l'étiquette.

- **Coût par pas :** celui d'Euler implicite plus l'évaluation de $\mathbf{f}(\mathbf{u}^n)$, pour une précision d'ordre deux.
- **Divergence :** comme Euler implicite. Un calcul qui oscille sans diverger traduit l'absence de L-stabilité de la méthode, pas un défaut : BDF2 ou Euler implicite amortissent ces modes.

---

## Formule de différentiation rétrograde d'ordre deux (BDF2)

### Principe

Au lieu de moyenner des pentes, BDF2 approche la dérivée en temps à $t^{n+1}$ en dérivant la parabole qui passe par les trois derniers états, et l'égale à la pente à $t^{n+1}$ :

```math
\frac{3 \cdot \mathbf{u}^{n+1} - 4 \cdot \mathbf{u}^n + \mathbf{u}^{n-1}}{2 \cdot \Delta t} = \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

C'est une méthode à deux pas : elle demande $`\mathbf{u}^{n-1}`$ en plus de $\mathbf{u}^n$. Elle est d'ordre deux, A-stable et L-stable — elle réunit la précision de Crank–Nicolson et l'amortissement d'Euler implicite — et se trouve à la barrière de Dahlquist : aucune méthode multipas linéaire A-stable ne dépasse l'ordre deux.

**Démarrage.** Au premier pas, il n'y a pas de $`\mathbf{u}^{n-1}`$ : le premier pas est un pas d'Euler implicite, après lequel BDF2 dispose de l'historique dont il a besoin.

![Dépendance multipas de BDF2 et démarrage par Euler implicite](bdf2-multistep.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart TD
    A{"État passé u_n−1 disponible ?"}
    A -->|"non : premier pas"| B["Pas d'Euler implicite\nα = 1, c = Δt, u* = u_n"]
    A -->|oui| C["Pas BDF2\nα = 3/2, c = Δt, u* = (4·u_n − u_n−1)/3"]
    B --> D["Même boucle de Newton, mêmes réglages\nsystème dense ou bande"]
    C --> D
    D --> E["u_next, u_n gardé en historique"]
```

`BDF2Solver` déclare `history_depth() = 1` : la boucle à pas fixe, la séparation d'opérateurs ou l'orchestrateur conserve l'état précédent et le transmet à chaque pas. Le pas de démarrage comme les pas BDF2 passent par la même boucle de Newton avec les réglages du solveur : un modèle non linéaire configuré avec un budget plus grand est résolu à la même tolérance dès le premier pas. `BDF2Solver` a les mêmes builders que les deux autres, y compris ceux du système bande ; `IntegratorKind::BDF2` l'étiquette.

- **Coût par pas :** celui d'Euler implicite — une résolution de Newton par pas —, avec un état supplémentaire gardé en mémoire.
- **Divergence :** comme Euler implicite, pas de démarrage compris.
- **Reprise d'un calcul :** un `SimulationSnapshot` ne porte pas d'historique ; un calcul BDF2 repris recommence donc par un pas d'Euler implicite et s'écarte à partir de là du calcul ininterrompu (voir [Intégration temporelle](Temporal-integration#French)).

Les formules d'ordre supérieur de la famille (BDF3 à BDF6) ne sont pas implémentées ; elles perdent la A-stabilité, et aucun des domaines actuels d'oxiflow n'en a besoin.

---

## Régler un solveur implicite

Les trois solveurs partagent les mêmes builders ; chacun modifie un seul réglage et laisse les autres à leur valeur par défaut.

| Builder | Réglage | Par défaut |
|---|---|---|
| `with_max_newton_iterations` | budget d'itérations de Newton | 1 |
| `with_newton_convergence` | critère d'arrêt (`NewtonConvergence`) | résidu, $`10^{-5}`$ en absolu, $`10^{-6}`$ en relatif |
| `with_jacobian_strategy` | quand le jacobien est recalculé (`JacobianStrategy`) | `ModifiedFrozen` : une fois par pas |
| `with_linear_solver` | solveur linéaire dense (`LinearSolver`) | `NalgebraDenseSolver` |
| `with_sparse_solver` | solveur linéaire bande (`SparseLinearSolver`), feature `sparse` | aucun : système dense |
| `with_jacobian_bandwidth` | demi-largeur de bande du jacobien, feature `sparse` | aucune |
| `with_sparse_threshold` | taille au-delà de laquelle le système bande est utilisé, feature `sparse` | 100 inconnues |
| `with_parallel_threshold` | taille au-delà de laquelle le jacobien est assemblé en parallèle, feature `parallel` | voir [Abaques de dispatch](Dispatch-abaques#French) |

Avec les features `sparse` et `serde`, les mêmes réglages peuvent venir d'un fichier de configuration par `IntegratorSpec`, qui a une variante par intégrateur implicite (`BackwardEuler`, `CrankNicolson`, `BDF2`), avec les mêmes champs et les mêmes valeurs par défaut que les builders. [Machinerie de résolution](Solving-machinery#French) explique ce que chaque réglage change dans la résolution.

## Choisir un intégrateur implicite

| Situation | Intégrateur |
|---|---|
| Problème très raide, robustesse avant tout, précision d'ordre un acceptable | Euler implicite |
| Solution régulière, ordre deux voulu, pas de front raide | Crank–Nicolson |
| Problème raide avec fronts raides ou données discontinues, ordre deux voulu | BDF2 |
| Plusieurs termes de raideurs très différentes dans un domaine | séparation d'opérateurs, avec un sous-intégrateur implicite pour le terme raide (voir [Intégration temporelle](Temporal-integration#French)) |
