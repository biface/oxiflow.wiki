<a name="English"></a>
# Explicit solvers

🇬🇧 English | [🇫🇷 Français](#French)

An explicit integrator computes the next state from states it already knows: no equation is solved, each step is a fixed sequence of evaluations of $\mathbf{f}$. This page explains the family oxiflow's three explicit integrators belong to, Runge–Kutta methods, then how each of them — Forward Euler, RK4 and DoPri45 — is organised and run. The theory common to every integrator (order, stability, the CFL condition) is in [Temporal integration](Temporal-integration#English); [Numerical integrators](Numerical-integrators#English) introduces stability with a two-line example.

- [The subject: Runge–Kutta methods](#the-subject-rungekutta-methods)
- [Adapting the step: embedded pairs](#adapting-the-step-embedded-pairs)
- [Forward Euler](#forward-euler)
- [Fourth-order Runge–Kutta (RK4)](#fourth-order-rungekutta-rk4)
- [Dormand–Prince (DoPri45)](#dormandprince-dopri45)
- [Choosing an explicit integrator](#choosing-an-explicit-integrator)

---

## The subject: Runge–Kutta methods

Over one step, the exact solution satisfies

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \int_{t^n}^{t^{n+1}} \mathbf{f}(\mathbf{u}(t), t) \, dt
```

An explicit method approximates that integral of the slope with what it can compute. Forward Euler uses the slope at the start of the step only. Runge–Kutta methods do better by **sampling the slope at several points inside the step** — the *stages* — each point being predicted from the slopes already computed, then combining the samples into a weighted average.

**General form.** A Runge–Kutta method with $s$ stages computes, for $i = 1, \dots, s$,

```math
\mathbf{k}_i = \mathbf{f}\left(\mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j, \; t^n + c_i \cdot \Delta t\right)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \sum_{i=1}^{s} b_i \cdot \mathbf{k}_i
```

Each stage only uses the stages before it ($`j = 1, \dots, i-1`$): this is what makes the method explicit.

**Why a tableau.** These two formulas describe every Runge–Kutta method; what tells one method from another is only a set of numbers: the nodes $`c_i`$ (where in the step each slope is sampled), the coefficients $`a_{ij}`$ (how each predicted point is built from the slopes already known) and the weights $`b_i`$ (how the slopes are averaged). Butcher's tableau arranges them in a fixed grid:

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ |
|---|---|---|---|
| $`c_1 = 0`$ | | | |
| $`c_2`$ | $`a_{21}`$ | | |
| $`c_3`$ | $`a_{31}`$ | $`a_{32}`$ | |
| **weights** | $`b_1`$ | $`b_2`$ | $`b_3`$ |

It is a formalisation in a precise sense: the tableau *is* the method. Reading it row by row gives the stages; an integrator's code is a loop over its rows; and the properties of the method — its order, its stability — are computed from its entries alone, without running anything. The empty upper triangle, nothing on or above the diagonal, is the visual signature of an explicit method. Forward Euler is the one-row tableau $`c_1 = 0`$, $`b_1 = 1`$; the tableaux of RK4 and DoPri45 are given in their sections.

**Order conditions.** The entries of the tableau are not arbitrary. Expanding both the exact solution and the numerical step in powers of $\Delta t$ and requiring the two expansions to agree term by term gives algebraic equations on the entries, one per term to match. For order 1 the single condition is $`\sum_i b_i = 1`$ (the weights form an average); order 2 adds $`\sum_i b_i \cdot c_i = 1/2`$; the number of conditions then grows quickly — 1, 2, 4, 8 and 17 conditions in total for orders 1 to 5. Four stages are enough for order 4, but order 5 needs at least six.

**Stability: where the polynomial comes from.** Apply one step to the test equation $u' = \lambda \cdot u$ of [Temporal integration](Temporal-integration#English), whose exact solution is multiplied by $`e^{\lambda \cdot \Delta t}`$ over a step, and write $z = \lambda \cdot \Delta t$. Every slope is then $\lambda$ times a predicted value. The first one is $`\Delta t \cdot k_1 = z \cdot u^n`$; the second, $`\Delta t \cdot k_2 = z \cdot (u^n + a_{21} \cdot \Delta t \cdot k_1) = z \cdot (1 + a_{21} \cdot z) \cdot u^n`$; each further stage multiplies the previous ones by $z$ once more. So $`\Delta t \cdot k_i`$ is $u^n$ times a polynomial in $z$ of degree $i$, and the weighted sum gives

```math
u^{n+1} = R(z) \cdot u^n, \qquad R(z) = 1 + \sum_{i=1}^{s} b_i \cdot \frac{\Delta t \cdot k_i}{u^n}
```

a polynomial in $z$ of degree at most $s$, entirely determined by the tableau: the **stability polynomial**. For Forward Euler, $R(z) = 1 + z$. For RK4, $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$: the first five terms of $`e^z`$, the exact factor — an order-4 method reproduces the exponential up to $z^4$.

The numerical solution decays only where $`\lvert R(z) \rvert \le 1`$. A polynomial grows without bound when $\lvert z \rvert$ grows, so that region is always bounded: for a given problem ($\lambda$ fixed), $\Delta t$ must stay below a limit set by the fastest dynamics. This is why explicit methods are chosen for accuracy per unit of work, not for stiff problems.

## Adapting the step: embedded pairs

A fixed $\Delta t$ must suit the hardest moment of the whole run. An adaptive method chooses $\Delta t$ step by step, which requires an estimate of the error each step makes.

An **embedded pair** obtains that estimate almost for free: from the same stages $`\mathbf{k}_i`$, two sets of weights give two solutions of different orders, $p$ and $\hat{p} = p - 1$. Their difference

```math
\mathbf{e} = \Delta t \cdot \sum_{i=1}^{s} (b_i - \hat{b}_i) \cdot \mathbf{k}_i
```

estimates the local error of the lower-order solution, and is used as a conservative measure for the higher-order one that is actually kept (*local extrapolation*).

The estimate is measured against a tolerance mixing an absolute and a relative part, component by component, into one number $\text{err}$; the step is **accepted** if $\text{err} \le 1$ and **rejected** otherwise. In both cases the next step size follows from the way the error scales: since $\text{err}$ behaves like $\Delta t^{\hat{p}}$ to $\Delta t^{\hat{p}+1}$ depending on whether the error is counted per step or per unit of time, the classical update is

```math
\Delta t_{new} = \Delta t \cdot \text{safety} \cdot \text{err}^{-1/k}
```

with $k$ of the order of $\hat{p}$ and a safety factor below 1 to make a rejection unlikely. A *proportional-integral* (PI) controller also uses the previous error, which damps oscillations of the step size.

---

## Forward Euler

### Principle

The slope at the start of the step is assumed to hold over the whole step: the solution follows its tangent.

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

It is a one-stage Runge–Kutta method ($`b_1 = 1`$), of order 1, with amplification factor $R(z) = 1 + z$: its stability region is the disk of centre $-1$ and radius $1$, which gives the CFL condition $`v \cdot \Delta t / \Delta x \le 1`$ for upwind transport and $`\Delta t \le \Delta x^2 / (2 D)`$ for centred diffusion.

![Forward Euler tangent-line step](euler-step.svg)

### How oxiflow runs it

```mermaid
flowchart LR
    A["calculators needed by the\nboundary conditions"] --> B["boundary conditions\napplied to u"]
    B --> C["remaining calculators"]
    C --> D["f = compute_physics(u)\nconstrained nodes held"]
    D --> E["u_next = u + Δt · f"]
```

`ForwardEulerSolver` implements `Solver`, through the common fixed-step loop described in [Temporal integration](Temporal-integration#English), and `SteppableSolver::step`, with no past state (`history_depth() = 0`), which lets the orchestrator and the operator splitting use it. The state is a `ContextValue::ScalarField` or a `ContextValue::VectorField`. `IntegratorKind::Euler` labels it.

- **Cost:** one evaluation of $\mathbf{f}$ per step, the cheapest step of all; the price is in the number of steps, since the error only decreases linearly with $\Delta t$.
- **Stability:** not checked by the solver — $\Delta t$ is the caller's choice; the finite-volume and WENO schemes check the advective CFL condition on their side.
- **Divergence:** the fixed-step loop checks every state; a non-finite value stops the run with `OxiflowError::SolverDivergence` and a `SimulationSnapshot` of the partial trajectory.

---

## Fourth-order Runge–Kutta (RK4)

### Principle

Four slopes are sampled: at the start, twice at the middle of the step (the second sample predicted with the first, the third with the second), and at the end; Simpson-like weights combine them.

```math
\mathbf{k}_1 = \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\mathbf{k}_2 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_1, \; t^n + \tfrac{\Delta t}{2}), \qquad \mathbf{k}_3 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_2, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_4 = \mathbf{f}(\mathbf{u}^n + \Delta t \cdot \mathbf{k}_3, \; t^n + \Delta t)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{6} \cdot (\mathbf{k}_1 + 2 \cdot \mathbf{k}_2 + 2 \cdot \mathbf{k}_3 + \mathbf{k}_4)
```

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/2 | 1/2 | | | |
| 1/2 | 0 | 1/2 | | |
| 1 | 0 | 0 | 1 | |
| **weights $`b_j`$** | **1/6** | **1/3** | **1/3** | **1/6** |

The weights satisfy the 8 order conditions up to order 4. The stability polynomial $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ covers the real axis down to about $-2.79$ and the imaginary axis up to about $\pm 2.83$, which also makes RK4 usable for centred transport, whose eigenvalues are imaginary.

![RK4 four-stage slope evaluation](rk4-stages.svg)

### How oxiflow runs it

```mermaid
flowchart TD
    A["k1 = f(u, t)\nboundary conditions applied to u"] --> B["u2 = u + Δt/2 · k1\nboundary conditions applied to u2"]
    B --> C["k2 = f(u2, t + Δt/2)"]
    C --> D["u3 = u + Δt/2 · k2\nboundary conditions applied to u3"]
    D --> E["k3 = f(u3, t + Δt/2)"]
    E --> F["u4 = u + Δt · k3\nboundary conditions applied to u4"]
    F --> G["k4 = f(u4, t + Δt)"]
    G --> H["u_next = u + Δt/6 · (k1 + 2·k2 + 2·k3 + k4)"]
```

Every stage goes through the same contractual evaluation as Forward Euler, so the boundary conditions are applied to each intermediate state $`\mathbf{u}_2`$, $`\mathbf{u}_3`$, $`\mathbf{u}_4`$, at the time of its stage. The time seen by the calculators changes from stage to stage ($t$, $t + \Delta t/2$, $t + \Delta t/2$, $t + \Delta t$); the step size they see stays the outer $\Delta t$. The stage states and the final combination are computed with `ContextValue::add_scaled` and `ContextValue::linear_combination`, for scalar and vector states alike.

`RK4Solver` has the same structure as `ForwardEulerSolver`: `Solver` through the fixed-step loop, `SteppableSolver` with `history_depth() = 0`, label `IntegratorKind::RK4`.

- **Cost:** four evaluations of $\mathbf{f}$ and four boundary-condition applications per step, for an error divided by 16 when $\Delta t$ is halved; on a smooth problem, far fewer steps than Forward Euler for the same accuracy.
- **Stability and divergence:** as Forward Euler — the caller chooses $\Delta t$, the loop stops on a non-finite value.

---

## Dormand–Prince (DoPri45)

### Principle

Dormand and Prince's 1980 pair has seven stages and two sets of weights: a solution of order 5, which is kept, and an embedded solution of order 4, used only through its difference with the first to estimate the error. The pair is built so that the seventh stage is evaluated exactly at the order-5 solution (*first same as last*, FSAL): the solution needs no extra weighted sum. Its coefficients satisfy the 17 order conditions up to order 5 for the kept weights and exactly the 8 conditions up to order 4 for the embedded ones; oxiflow's tests check this on the constants themselves.

**Error norm.** For each component $i$ of the state (every node, and every component of a vector state),

```math
\text{err} = \sqrt{\frac{1}{n} \cdot \sum_{i=1}^{n} \left(\frac{e_i}{\text{atol} + \text{rtol} \cdot \lvert y_i \rvert}\right)^2}
```

where $y$ is the order-5 solution and $e$ the error estimate; the step is accepted if $\text{err} \le 1$.

**Step-size controller.** The next step size follows a PI controller (Gustafsson):

```math
\Delta t_{new} = \Delta t \cdot \text{clamp}\left(0.9 \cdot \text{err}^{-\beta_1} \cdot \text{err}_{prev}^{\beta_2}, \; 0.2, \; 5\right), \qquad \beta_1 = \frac{0.7}{4}, \quad \beta_2 = \frac{0.4}{4}
```

with the order of the error estimate, 4, in the exponents. On the first step, without a previous error, it falls back to the proportional rule $`\Delta t \cdot 0.9 \cdot \text{err}^{-1/4}`$. The result is then kept between $`\Delta t_{min}`$ and $`\Delta t_{max}`$.

![Adaptive step size shrinking with curvature](dopri45-adaptive.svg)

### How oxiflow runs it

DoPri45 is configured with `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` and refuses a fixed step. It runs its own loop:

```mermaid
flowchart TD
    A["local_dt = min(dt, t_end − t)"] --> B["7 stages\norder-5 solution y and error estimate e"]
    B --> C["err = RMS norm of e\nscaled by atol + rtol·abs(y)"]
    C --> D{"err ≤ 1 ?"}
    D -->|yes| E["u = y, t = t + local_dt\nboundary conditions, check_finite"]
    E --> F["dt = PI controller\nsave every save_every accepted steps"]
    F --> G{"t reached t_end ?"}
    G -->|no| A
    G -->|yes| H["SimulationResult\naccepted and rejected steps in metadata"]
    D -->|no| I["local_dt = controller suggestion"]
    I --> J{"50 rejections in a row\nor suggestion ≤ dt_min ?"}
    J -->|no| B
    J -->|yes| K["divergence snapshot, on_divergence()\nOxiflowError::SolverDivergence"]
```

- **Landing on `t_end`:** the last step is shortened so that the run ends exactly at `t_end`.
- **Cost:** seven evaluations of $\mathbf{f}$ per attempted step, accepted or rejected. The seventh slope is not reused as the first slope of the next step, so FSAL saves the weighted sum but not an evaluation. Rejected steps are pure overhead, which the safety factor keeps rare.
- **Divergence:** two paths, both ending in `OxiflowError::SolverDivergence` with a `SimulationSnapshot` of the partial trajectory: a non-finite accepted state, or a step that cannot meet the tolerance (50 rejections in a row, or a suggested step at or below `dt_min`).
- **Result:** `n_steps` counts accepted steps; the metadata keys `solver.accepted_steps` and `solver.rejected_steps` give both counts; `save_every` counts accepted steps.

`DoPri45Solver` implements `Solver` only: its step size is its own, while the orchestrator and the operator splitting impose a common $\Delta t$ (DA-031), so it cannot be one of their sub-integrators. The controller, `StepSizeController` (`solver::methods::step_control`), is public and knows nothing of Runge–Kutta methods: it takes an error, returns accept or reject and the next step size, and could serve another adaptive integrator. `IntegratorKind::DoPri45` labels it.

---

## Choosing an explicit integrator

| Situation | Integrator |
|---|---|
| Quick exploration, first-order spatial scheme, very cheap $\mathbf{f}$ | Forward Euler |
| Smooth solution, fixed $\Delta t$ wanted (comparison, coupling, splitting) | RK4 |
| Solution with fast and slow phases, accuracy target rather than a $\Delta t$ | DoPri45 |
| Stiff problem: diffusion on a fine mesh, fast kinetics | none — see [Implicit solvers](Implicit-solvers#English) |

---

<a name="French"></a>
# Solveurs explicites

[🇬🇧 English](#English) | 🇫🇷 Français

Un intégrateur explicite calcule l'état suivant à partir d'états qu'il connaît déjà : aucune équation n'est résolue, chaque pas est une suite fixe d'évaluations de $\mathbf{f}$. Cette page explique la famille à laquelle appartiennent les trois intégrateurs explicites d'oxiflow, les méthodes de Runge–Kutta, puis comment chacun d'eux — Euler explicite, RK4 et DoPri45 — est organisé et exécuté. La théorie commune à tous les intégrateurs (ordre, stabilité, condition CFL) se trouve dans [Intégration temporelle](Temporal-integration#French) ; [Intégration et solveurs numériques](Numerical-integrators#French) introduit la stabilité sur un exemple en deux lignes.

- [Le sujet : les méthodes de Runge–Kutta](#le-sujet--les-méthodes-de-rungekutta)
- [Adapter le pas : les paires emboîtées](#adapter-le-pas--les-paires-emboîtées)
- [Euler explicite](#euler-explicite)
- [Runge–Kutta d'ordre quatre (RK4)](#rungekutta-dordre-quatre-rk4)
- [Dormand–Prince (DoPri45)](#dormandprince-dopri45-1)
- [Choisir un intégrateur explicite](#choisir-un-intégrateur-explicite)

---

## Le sujet : les méthodes de Runge–Kutta

Sur un pas, la solution exacte vérifie

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \int_{t^n}^{t^{n+1}} \mathbf{f}(\mathbf{u}(t), t) \, dt
```

Une méthode explicite approche cette intégrale de la pente avec ce qu'elle sait calculer. Euler explicite n'utilise que la pente au début du pas. Les méthodes de Runge–Kutta font mieux en **échantillonnant la pente en plusieurs points du pas** — les *étages* —, chaque point étant prédit à partir des pentes déjà calculées, puis en combinant ces échantillons en une moyenne pondérée.

**Forme générale.** Une méthode de Runge–Kutta à $s$ étages calcule, pour $i = 1, \dots, s$,

```math
\mathbf{k}_i = \mathbf{f}\left(\mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j, \; t^n + c_i \cdot \Delta t\right)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \sum_{i=1}^{s} b_i \cdot \mathbf{k}_i
```

Chaque étage n'utilise que les étages qui le précèdent ($`j = 1, \dots, i-1`$) : c'est ce qui rend la méthode explicite.

**Pourquoi un tableau.** Ces deux formules décrivent toutes les méthodes de Runge–Kutta ; ce qui distingue une méthode d'une autre n'est qu'un ensemble de nombres : les nœuds $`c_i`$ (où, dans le pas, chaque pente est échantillonnée), les coefficients $`a_{ij}`$ (comment chaque point prédit est construit à partir des pentes déjà connues) et les poids $`b_i`$ (comment les pentes sont moyennées). Le tableau de Butcher les range dans une grille fixe :

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ |
|---|---|---|---|
| $`c_1 = 0`$ | | | |
| $`c_2`$ | $`a_{21}`$ | | |
| $`c_3`$ | $`a_{31}`$ | $`a_{32}`$ | |
| **poids** | $`b_1`$ | $`b_2`$ | $`b_3`$ |

C'est une formalisation au sens précis : le tableau *est* la méthode. Le lire ligne par ligne donne les étages ; le code d'un intégrateur est une boucle sur ses lignes ; et les propriétés de la méthode — son ordre, sa stabilité — se calculent à partir de ses seules entrées, sans rien exécuter. Le triangle supérieur vide, rien sur ni au-dessus de la diagonale, est la signature visuelle d'une méthode explicite. Euler explicite est le tableau à une ligne $`c_1 = 0`$, $`b_1 = 1`$ ; les tableaux de RK4 et de DoPri45 sont donnés dans leurs sections.

**Conditions d'ordre.** Les entrées du tableau ne sont pas arbitraires. Développer la solution exacte et le pas numérique en puissances de $\Delta t$, et exiger que les deux développements coïncident terme à terme, donne des équations algébriques sur les entrées, une par terme. Pour l'ordre un, l'unique condition est $`\sum_i b_i = 1`$ (les poids forment une moyenne) ; l'ordre deux ajoute $`\sum_i b_i \cdot c_i = 1/2`$ ; le nombre de conditions croît ensuite vite — 1, 2, 4, 8 et 17 conditions au total pour les ordres un à cinq. Quatre étages suffisent pour l'ordre quatre, mais l'ordre cinq en demande au moins six.

**Stabilité : d'où vient le polynôme.** Appliquons un pas à l'équation test $u' = \lambda \cdot u$ d'[Intégration temporelle](Temporal-integration#French), dont la solution exacte est multipliée par $`e^{\lambda \cdot \Delta t}`$ sur un pas, et notons $z = \lambda \cdot \Delta t$. Chaque pente vaut alors $\lambda$ fois une valeur prédite. La première donne $`\Delta t \cdot k_1 = z \cdot u^n`$ ; la deuxième, $`\Delta t \cdot k_2 = z \cdot (u^n + a_{21} \cdot \Delta t \cdot k_1) = z \cdot (1 + a_{21} \cdot z) \cdot u^n`$ ; chaque étage suivant multiplie les précédents une fois de plus par $z$. Ainsi $`\Delta t \cdot k_i`$ vaut $u^n$ fois un polynôme en $z$ de degré $i$, et la somme pondérée donne

```math
u^{n+1} = R(z) \cdot u^n, \qquad R(z) = 1 + \sum_{i=1}^{s} b_i \cdot \frac{\Delta t \cdot k_i}{u^n}
```

un polynôme en $z$ de degré au plus $s$, entièrement déterminé par le tableau : le **polynôme de stabilité**. Pour Euler explicite, $R(z) = 1 + z$. Pour RK4, $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ : les cinq premiers termes de $`e^z`$, le facteur exact — une méthode d'ordre quatre reproduit l'exponentielle jusqu'à $z^4$.

La solution numérique ne décroît que là où $`\lvert R(z) \rvert \le 1`$. Un polynôme croît sans borne quand $\lvert z \rvert$ grandit : cette région est donc toujours bornée, et pour un problème donné ($\lambda$ fixé), $\Delta t$ doit rester sous une limite fixée par la dynamique la plus rapide. C'est pourquoi les méthodes explicites se choisissent pour leur précision par unité de travail, pas pour les problèmes raides.

## Adapter le pas : les paires emboîtées

Un $\Delta t$ fixe doit convenir au moment le plus difficile de tout le calcul. Une méthode adaptative choisit $\Delta t$ pas à pas, ce qui demande une estimation de l'erreur commise à chaque pas.

Une **paire emboîtée** obtient cette estimation presque gratuitement : à partir des mêmes étages $`\mathbf{k}_i`$, deux jeux de poids donnent deux solutions d'ordres différents, $p$ et $\hat{p} = p - 1$. Leur différence

```math
\mathbf{e} = \Delta t \cdot \sum_{i=1}^{s} (b_i - \hat{b}_i) \cdot \mathbf{k}_i
```

estime l'erreur locale de la solution d'ordre inférieur, et sert de mesure prudente pour la solution d'ordre supérieur, qui est celle que l'on garde (*extrapolation locale*).

L'estimation est rapportée à une tolérance qui mêle une part absolue et une part relative, composante par composante, en un seul nombre $\text{err}$ ; le pas est **accepté** si $\text{err} \le 1$ et **rejeté** sinon. Dans les deux cas, le pas suivant découle de la façon dont l'erreur varie : comme $\text{err}$ se comporte comme $\Delta t^{\hat{p}}$ à $\Delta t^{\hat{p}+1}$ selon qu'on compte l'erreur par pas ou par unité de temps, la mise à jour classique est

```math
\Delta t_{new} = \Delta t \cdot \text{safety} \cdot \text{err}^{-1/k}
```

avec $k$ de l'ordre de $\hat{p}$ et un facteur de sécurité inférieur à 1 pour rendre un rejet improbable. Un contrôleur *proportionnel-intégral* (PI) utilise aussi l'erreur précédente, ce qui amortit les oscillations du pas.

---

## Euler explicite

### Principe

La pente au début du pas est supposée valoir sur tout le pas : la solution suit sa tangente.

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

C'est une méthode de Runge–Kutta à un étage ($`b_1 = 1`$), d'ordre un, de facteur d'amplification $R(z) = 1 + z$ : sa région de stabilité est le disque de centre $-1$ et de rayon $1$, d'où la condition CFL $`v \cdot \Delta t / \Delta x \le 1`$ pour le transport décentré amont et $`\Delta t \le \Delta x^2 / (2 D)`$ pour la diffusion centrée.

![Pas d'Euler explicite le long de la tangente](euler-step.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart LR
    A["calculateurs dont dépendent\nles conditions aux limites"] --> B["conditions aux limites\nappliquées à u"]
    B --> C["autres calculateurs"]
    C --> D["f = compute_physics(u)\nnœuds contraints maintenus"]
    D --> E["u_next = u + Δt · f"]
```

`ForwardEulerSolver` implémente `Solver`, par la boucle à pas fixe commune décrite dans [Intégration temporelle](Temporal-integration#French), et `SteppableSolver::step`, sans état passé (`history_depth() = 0`), ce qui permet à l'orchestrateur et à la séparation d'opérateurs de l'utiliser. L'état est un `ContextValue::ScalarField` ou un `ContextValue::VectorField`. `IntegratorKind::Euler` l'étiquette.

- **Coût :** une évaluation de $\mathbf{f}$ par pas, le pas le moins cher de tous ; le prix est dans le nombre de pas, puisque l'erreur ne décroît que linéairement avec $\Delta t$.
- **Stabilité :** non vérifiée par le solveur — $\Delta t$ est le choix de l'appelant ; les schémas en volumes finis et WENO vérifient de leur côté la condition CFL advective.
- **Divergence :** la boucle à pas fixe contrôle chaque état ; une valeur non finie arrête le calcul sur `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle.

---

## Runge–Kutta d'ordre quatre (RK4)

### Principe

Quatre pentes sont échantillonnées : au début, deux fois au milieu du pas (le deuxième échantillon prédit avec le premier, le troisième avec le deuxième), et à la fin ; des poids de type Simpson les combinent.

```math
\mathbf{k}_1 = \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\mathbf{k}_2 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_1, \; t^n + \tfrac{\Delta t}{2}), \qquad \mathbf{k}_3 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_2, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_4 = \mathbf{f}(\mathbf{u}^n + \Delta t \cdot \mathbf{k}_3, \; t^n + \Delta t)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{6} \cdot (\mathbf{k}_1 + 2 \cdot \mathbf{k}_2 + 2 \cdot \mathbf{k}_3 + \mathbf{k}_4)
```

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/2 | 1/2 | | | |
| 1/2 | 0 | 1/2 | | |
| 1 | 0 | 0 | 1 | |
| **poids $`b_j`$** | **1/6** | **1/3** | **1/3** | **1/6** |

Les poids satisfont les 8 conditions d'ordre jusqu'à l'ordre quatre. Le polynôme de stabilité $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ couvre l'axe réel jusqu'à environ $-2{,}79$ et l'axe imaginaire jusqu'à environ $\pm 2{,}83$, ce qui rend aussi RK4 utilisable pour le transport centré, dont les valeurs propres sont imaginaires.

![Évaluation des quatre pentes de RK4](rk4-stages.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart TD
    A["k1 = f(u, t)\nconditions aux limites appliquées à u"] --> B["u2 = u + Δt/2 · k1\nconditions aux limites appliquées à u2"]
    B --> C["k2 = f(u2, t + Δt/2)"]
    C --> D["u3 = u + Δt/2 · k2\nconditions aux limites appliquées à u3"]
    D --> E["k3 = f(u3, t + Δt/2)"]
    E --> F["u4 = u + Δt · k3\nconditions aux limites appliquées à u4"]
    F --> G["k4 = f(u4, t + Δt)"]
    G --> H["u_next = u + Δt/6 · (k1 + 2·k2 + 2·k3 + k4)"]
```

Chaque étage passe par la même évaluation contractuelle qu'Euler explicite : les conditions aux limites sont donc appliquées à chaque état intermédiaire $`\mathbf{u}_2`$, $`\mathbf{u}_3`$, $`\mathbf{u}_4`$, à l'instant de son étage. L'instant vu par les calculateurs change d'un étage à l'autre ($t$, $t + \Delta t/2$, $t + \Delta t/2$, $t + \Delta t$) ; le pas qu'ils voient reste le $\Delta t$ extérieur. Les états d'étage et la combinaison finale sont calculés par `ContextValue::add_scaled` et `ContextValue::linear_combination`, pour les états scalaires comme vectoriels.

`RK4Solver` a la même structure que `ForwardEulerSolver` : `Solver` par la boucle à pas fixe, `SteppableSolver` avec `history_depth() = 0`, étiquette `IntegratorKind::RK4`.

- **Coût :** quatre évaluations de $\mathbf{f}$ et quatre applications des conditions aux limites par pas, pour une erreur divisée par 16 quand $\Delta t$ est divisé par deux ; sur un problème régulier, bien moins de pas qu'Euler explicite pour la même précision.
- **Stabilité et divergence :** comme Euler explicite — l'appelant choisit $\Delta t$, la boucle s'arrête sur une valeur non finie.

---

## Dormand–Prince (DoPri45)

### Principe

La paire de Dormand et Prince (1980) a sept étages et deux jeux de poids : une solution d'ordre cinq, que l'on garde, et une solution emboîtée d'ordre quatre, utilisée seulement par sa différence avec la première pour estimer l'erreur. La paire est construite pour que le septième étage soit évalué exactement en la solution d'ordre cinq (*first same as last*, FSAL) : la solution ne demande pas de somme pondérée supplémentaire. Ses coefficients satisfont les 17 conditions d'ordre jusqu'à l'ordre cinq pour les poids gardés, et exactement les 8 conditions jusqu'à l'ordre quatre pour les poids emboîtés ; les tests d'oxiflow le vérifient sur les constantes elles-mêmes.

**Norme d'erreur.** Pour chaque composante $i$ de l'état (chaque nœud, et chaque composante d'un état vectoriel),

```math
\text{err} = \sqrt{\frac{1}{n} \cdot \sum_{i=1}^{n} \left(\frac{e_i}{\text{atol} + \text{rtol} \cdot \lvert y_i \rvert}\right)^2}
```

où $y$ est la solution d'ordre cinq et $e$ l'estimation d'erreur ; le pas est accepté si $\text{err} \le 1$.

**Contrôleur du pas.** Le pas suivant suit un contrôleur PI (Gustafsson) :

```math
\Delta t_{new} = \Delta t \cdot \text{clamp}\left(0.9 \cdot \text{err}^{-\beta_1} \cdot \text{err}_{prev}^{\beta_2}, \; 0.2, \; 5\right), \qquad \beta_1 = \frac{0.7}{4}, \quad \beta_2 = \frac{0.4}{4}
```

avec l'ordre de l'estimation d'erreur, 4, dans les exposants. Au premier pas, faute d'erreur précédente, il se replie sur la règle proportionnelle $`\Delta t \cdot 0.9 \cdot \text{err}^{-1/4}`$. Le résultat est ensuite maintenu entre $`\Delta t_{min}`$ et $`\Delta t_{max}`$.

![Pas adaptatif qui se resserre avec la courbure](dopri45-adaptive.svg)

### Comment oxiflow l'exécute

DoPri45 se configure avec `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` et refuse un pas fixe. Il conduit sa propre boucle :

```mermaid
flowchart TD
    A["local_dt = min(dt, t_end − t)"] --> B["7 étages\nsolution d'ordre cinq y et estimation d'erreur e"]
    B --> C["err = norme RMS de e\nrapportée à atol + rtol·abs(y)"]
    C --> D{"err ≤ 1 ?"}
    D -->|oui| E["u = y, t = t + local_dt\nconditions aux limites, check_finite"]
    E --> F["dt = contrôleur PI\nsauvegarde tous les save_every pas acceptés"]
    F --> G{"t a atteint t_end ?"}
    G -->|non| A
    G -->|oui| H["SimulationResult\npas acceptés et rejetés dans les métadonnées"]
    D -->|non| I["local_dt = suggestion du contrôleur"]
    I --> J{"50 rejets de suite\nou suggestion ≤ dt_min ?"}
    J -->|non| B
    J -->|oui| K["instantané de divergence, on_divergence()\nOxiflowError::SolverDivergence"]
```

- **Arrivée sur `t_end` :** le dernier pas est raccourci pour que le calcul s'arrête exactement à `t_end`.
- **Coût :** sept évaluations de $\mathbf{f}$ par pas tenté, accepté ou rejeté. La septième pente n'est pas réutilisée comme première pente du pas suivant : FSAL économise la somme pondérée, pas une évaluation. Les pas rejetés sont du travail perdu, que le facteur de sécurité rend rare.
- **Divergence :** deux voies, qui aboutissent toutes deux à `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle : un état accepté non fini, ou un pas qui ne peut pas respecter la tolérance (50 rejets de suite, ou un pas suggéré inférieur ou égal à `dt_min`).
- **Résultat :** `n_steps` compte les pas acceptés ; les clés de métadonnées `solver.accepted_steps` et `solver.rejected_steps` donnent les deux décomptes ; `save_every` compte les pas acceptés.

`DoPri45Solver` n'implémente que `Solver` : son pas lui appartient, alors que l'orchestrateur et la séparation d'opérateurs imposent un $\Delta t$ commun (DA-031) ; il ne peut donc pas être l'un de leurs sous-intégrateurs. Le contrôleur, `StepSizeController` (`solver::methods::step_control`), est public et ignore tout des méthodes de Runge–Kutta : il prend une erreur, renvoie l'acceptation ou le rejet et le pas suivant, et pourrait servir à un autre intégrateur adaptatif. `IntegratorKind::DoPri45` l'étiquette.

---

## Choisir un intégrateur explicite

| Situation | Intégrateur |
|---|---|
| Exploration rapide, schéma spatial d'ordre un, $\mathbf{f}$ très peu coûteux | Euler explicite |
| Solution régulière, $\Delta t$ fixe voulu (comparaison, couplage, séparation) | RK4 |
| Solution avec des phases rapides et lentes, cible de précision plutôt qu'un $\Delta t$ | DoPri45 |
| Problème raide : diffusion sur maillage fin, cinétique rapide | aucun — voir [Solveurs implicites](Implicit-solvers#French) |
