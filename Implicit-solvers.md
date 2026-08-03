<a name="English"></a>
# Implicit solvers

🇬🇧 English | [🇫🇷 Français](#French)

The three implicit `IntegratorKind` variants. Each reduces its step to a nonlinear equation solved via the shared machinery covered separately in [Solving machinery](Solving-machinery) — the Newton loop and the dense/sparse linear dispatch are **not** repeated here; each section below states only what is specific to that integrator (its own formula, its own residual-shape parameters, its own gaps) and cross-references Solving machinery for the rest.

## Documents

- [Backward Euler](#backward-euler)
- [Crank-Nicolson](#crank-nicolson)
- [BDF2](#bdf2)

---

## What does "stiff" mean?

Every section on this page eventually says a problem is "stiff" or talks about a "stiff mode" — worth defining before any of it means much. A system is **stiff** when it contains widely separated timescales: some components evolve (or decay) far faster than others, within the same simulation. A single linear equation $u' = \lambda u$ is the simplest example — "stiff" means $|\lambda|$ is large relative to the timescale you actually care about resolving.

In the physical domains oxiflow targets, stiffness is the rule rather than the exception: local adsorption/reaction kinetics that equilibrate almost instantly, coupled to a much slower convective or diffusive transport (chromatography, reaction-diffusion — see [Physical domains and equations](Physical-equations)); a boundary layer that adjusts in microseconds next to a bulk flow evolving over minutes; any system where a fast, usually uninteresting internal adjustment coexists with the slow dynamics that are the actual point of the simulation.

**Why this matters for choosing a solver.** [Explicit solvers](Explicit-solvers)' CFL condition is exactly a statement about the *fastest* component: `dt` must be small enough for that component's stability, even if nobody cares about resolving it accurately — the slow dynamics that matter get dragged along at a step size dictated entirely by the part of the system that is least interesting. This is the entire reason implicit methods exist: freeing the choice of `dt` from the fastest mode's stability requirement, so it can instead be chosen based on the accuracy needed on the slow dynamics alone. Every "stiff mode" mentioned below is exactly one of these fast, usually-uninteresting components — never the physically meaningful part of the solution.

---

## The generalised theta method

Backward Euler and Crank-Nicolson are not two unrelated formulas — they are the same one-parameter family, evaluated at two different points:

$$u^{n+1} = u^n + \Delta t\left[\theta\, f(u^{n+1}, t^{n+1}) + (1-\theta)\, f(u^n, t^n)\right], \qquad \theta \in [0, 1]$$

$\theta$ is a dial between two ways of evaluating the derivative across the step: $\theta = 0$ evaluates it entirely at the *start* (Forward Euler — explicit, no equation to solve); $\theta = 1$ evaluates it entirely at the *end* (Backward Euler — fully implicit); $\theta = 0.5$ averages both ends equally (Crank-Nicolson — the trapezoidal rule applied to $f$). This is exactly why oxiflow's code shares one function, `theta_method_step_newton`, between the two implicit cases below instead of writing each from scratch: they differ only in the value of $\theta$ passed in, nothing else about the mechanics changes.

### A-stability and L-stability, for newcomers

Both terms describe how a method behaves on the simplest possible stiff test problem, $u' = \lambda u$ with $\text{Re}(\lambda) < 0$ — a mode that *should* decay over time. Applying one step gives $u^{n+1} = R(z)\,u^n$ for some **amplification factor** $R(z)$, where $z = \lambda\Delta t$; repeating the step just multiplies by $R(z)$ again each time, so the long-run behaviour of the numerical solution is entirely governed by whether $|R(z)|$ is above or below $1$.

- **Explicit** methods (Forward Euler, RK4) have $R(z)$ that only stays $\le 1$ in magnitude for a *bounded* region of $z$ — this is exactly the CFL restriction from [Explicit solvers](Explicit-solvers): pick `dt` too large relative to how fast the physics decays, and the numerical solution blows up even though the true one is shrinking.
- **A-stable** means $|R(z)| \le 1$ for *every* $z$ with $\text{Re}(z) < 0$ — no matter how large `dt` is, or how fast the physical mode decays, the numerical solution never blows up. This is what "no CFL restriction" means in practice for Backward Euler, Crank-Nicolson, and BDF2 below: stability stops being a reason to pick a small `dt` — accuracy becomes the only remaining reason.
- **L-stable** is strictly stronger: not only bounded, but $R(z) \to 0$ as $z \to -\infty$ — an extremely stiff mode (one that physically should vanish almost instantly compared to `dt`) is also driven to (near) zero by the method itself, matching the physics. A-stable *without* being L-stable means the method stays bounded but can fail to mimic that fast physical decay — it can instead sit there oscillating in sign at close to its original amplitude, which is bounded (not unstable) but visibly not what the real solution is doing.

Every diagram below plots exactly this scenario for a single very stiff mode: what the true solution does (collapses to ~zero almost immediately) against what each method's numerical trajectory does — the same comparison style as [Explicit solvers](Explicit-solvers)' own diagrams, rather than an abstract stability-region plot.

---

<a name="backward-euler"></a>
## Backward Euler

### Narrative

The simplest implicit method: `f` evaluated at the *end* of the step rather than the start, at the cost of solving a nonlinear equation for `u^{n+1}` — via [Newton iteration](Solving-machinery#newton-iteration) — instead of a direct extrapolation. `BackwardEulerSolver::new()` (zero-config) is not a special case bolted onto the Newton loop: it *is* the Newton loop, called with `max_newton_iterations = 1` and `stiff_jacobian_convergence()`, which reproduces the historical pre-DD-044 single-correction behaviour exactly — see [Newton iteration](Solving-machinery#newton-iteration) for why a single correction is already exact on an affine `f`.

### Formulation

$$u^{n+1} = u^n + \Delta t \cdot f(u^{n+1}, t^{n+1})$$

A thin wrapper around the shared theta method (`θ=1`) — in the [Newton residual convention](Solving-machinery#newton-iteration), $\alpha = 1$, $c = \Delta t$, $u^{*} = u^n$ (the $(1-\theta)$ term vanishes entirely at `θ=1`).

### Flow

```mermaid
flowchart TD
    A["step() called"] --> B{"sparse_solver\nconfigured?"}
    B -->|no| C["theta_method_step_newton, θ=1\n(dense, iterated Newton)"]
    B -->|yes| D["theta_method_step_adaptive, θ=1\n(single correction — see Solving machinery)"]
```

*(Full detail on both branches — the Newton loop, the CPR-coloured sparse dispatch, and the gap where the sparse branch bypasses Newton entirely — lives in [Solving machinery](Solving-machinery); this diagram only situates Backward Euler's own `θ=1` entry point.)*

![Backward Euler A-stability region vs. Forward Euler's bounded disk](backward-euler-stability.svg)

### Stability

Unconditionally A-stable for `f` affine in `u` — no CFL-style restriction on `dt`, unlike the explicit solvers. Also **L-stable**: the amplification factor $R(z) = 1/(1-z)$ (with $z = \lambda\Delta t$) tends to $0$ as $z \to -\infty$, so the strongest, stiffest modes are damped most aggressively — exactly the property that lets a stiff problem that would blow up under `ForwardEulerSolver` stay bounded here, at any `dt`. The price for that aggressive damping: only **1st-order accurate** ($O(\Delta t)$ global error) — see [Crank-Nicolson](#crank-nicolson)'s stability section for why this matters more than it might seem.

### Divergence behaviour

Nothing specific beyond what [Newton iteration](Solving-machinery#newton-iteration) already covers (`OxiflowError::NewtonNotConverged` when the dense/iterated path exhausts its budget) and the shared `check_finite`/`SolverDivergence`/`SimulationSnapshot` mechanism common to every solver on this wiki.

### Cost

One linear solve per Newton iteration (see [Solving machinery](Solving-machinery#densesparse-linear-dispatch) for the dense/sparse cost breakdown itself); at the zero-config default (`max_newton_iterations = 1`), exactly one solve per step — the same per-step cost as the pre-DD-044 implementation, by construction.

### oxiflow abstraction layer

`BackwardEulerSolver` — the same builders as documented in full in [Solving machinery](Solving-machinery) (`with_newton_convergence`, `with_jacobian_strategy`, `with_max_newton_iterations`, and, under `sparse`, `with_sparse_solver`/`with_sparse_threshold`/`with_jacobian_bandwidth`), applied with `θ=1` baked in. `IntegratorKind::BackwardEuler` is its label; `IntegratorSpec::BackwardEuler { newton, sparse }` is its serialisable builder counterpart (see [Explicit solvers](Explicit-solvers) for the label-vs-build distinction, first introduced there).

---

<a name="crank-nicolson"></a>
## Crank-Nicolson

### Narrative

Identical structure to Backward Euler in every respect except one number: `θ=0.5` instead of `θ=1`. Averaging `f` at both ends of the step rather than evaluating it only at the end buys a full order of accuracy, at the cost of a qualitatively different stability behaviour on very stiff problems (see below) — the choice between the two is exactly that trade-off, not a strict improvement either way.

### Formulation

$$u^{n+1} = u^n + \frac{\Delta t}{2}\left[f(u^n, t^n) + f(u^{n+1}, t^{n+1})\right]$$

In the [Newton residual convention](Solving-machinery#newton-iteration): $\alpha = 1$, $c = \tfrac{\Delta t}{2}$, $u^{*} = u^n + \tfrac{\Delta t}{2}f(u^n)$ — the $(1-\theta)$ term no longer vanishes at `θ=0.5`, unlike Backward Euler.

### Flow

Identical dispatch structure to Backward Euler — see that section's diagram, with `θ=0.5` substituted throughout. The sparse-bypasses-Newton gap documented in [Solving machinery](Solving-machinery#densesparse-linear-dispatch) applies identically here.

![Crank-Nicolson: converges via a decaying, sign-flipping oscillation](crank-nicolson-stability.svg)

### Stability

A-stable — same region as Backward Euler — but **not L-stable**: the amplification factor $R(z) = \dfrac{1+z/2}{1-z/2}$ is negative and its magnitude approaches (without ever reaching) $1$ as $z \to -\infty$, rather than approaching $0$ as Backward Euler's does. For any actual, finite `dt` the method still converges — $|R(z)| < 1$ strictly, so the diagram above genuinely spirals in toward the true baseline — but a very stiff mode does so by flipping sign every step, decaying only slowly, in stark contrast to Backward Euler collapsing to the baseline in a single step. This is why Crank-Nicolson is preferred when 2nd-order accuracy matters more than aggressively damping every mode — and why Backward Euler or BDF2 (both L-stable) are preferred when stiff modes must be suppressed quickly and cleanly.

**Why "collapses slower" does not mean "worse."** It is tempting to read the diagram above and conclude Backward Euler simply resolves the system faster and is therefore the better choice — that reading misses what the stiff mode actually represents. A component that should physically vanish almost instantly compared to `dt` is, by construction, not the part of the solution anyone is trying to resolve accurately — it is numerical/physical noise that a good method should get rid of, not faithfully track. The real question is what each method does to the *rest* of the solution — the slower dynamics actually being simulated — and there the comparison reverses: Backward Euler is only 1st-order accurate, Crank-Nicolson 2nd. The very mechanism that lets Backward Euler crush a stiff mode in one step — strong, one-sided numerical damping — is applied indiscriminately to every mode, introducing artificial dissipation on the meaningful dynamics too, at first order. Crank-Nicolson's symmetric averaging cancels that leading-order error instead, so its error on the slow, physically relevant dynamics shrinks quadratically in `Δt` rather than linearly, at the cost of not damping garbage transients as tidily. In practice: reach for Backward Euler or BDF2 when the stiff components are numerical noise to be disposed of cleanly; reach for Crank-Nicolson when the accuracy of the slower dynamics matters more than how neatly the method erases transients that were going to vanish regardless.

### Divergence behaviour

Same as Backward Euler — nothing specific to Crank-Nicolson beyond [Newton iteration](Solving-machinery#newton-iteration)'s and the shared `check_finite` mechanism. Worth noting given the stability profile above: a slowly-decaying, sign-flipping mode is not itself a `NaN` — `check_finite` will not flag a bounded, oscillating-but-convergent trajectory that is nonetheless a poor representation of physics that should have decayed almost instantly; only genuine floating-point blow-up is caught.

### Cost

Identical per-iteration cost profile to Backward Euler (one linear solve per Newton iteration); `f` is evaluated once at $u^n$ up front (folded into $u^{*}$, outside the loop) and once per iteration thereafter — no additional cost from averaging, since the $u^n$-side evaluation never depends on the unknown being iterated.

### oxiflow abstraction layer

`CrankNicolsonSolver` — same builder surface as `BackwardEulerSolver`, documented once in [Solving machinery](Solving-machinery). `IntegratorKind::CrankNicolson`; `IntegratorSpec::CrankNicolson { newton, sparse }` — symmetric to `BackwardEuler` in every field.

---

<a name="bdf2"></a>
## BDF2

### Narrative

The one implicit integrator on this page that is not a theta-method instance: a genuine two-step method needing both `u^n` and `u^{n-1}`, which does not exist at the very first step. `BDF2Solver::step` handles this with the standard bootstrap for two-step methods — a single Backward Euler step (`θ=1`, via the plain, non-configurable `theta_method_step`, never the iterated `theta_method_step_newton`) produces `u^1` from `u^0` unconditionally; from the second step onward, the real BDF2 update runs. `SteppableSolver::history_depth() = 1` is what makes this possible — the shared `solve_fixed_step` driver (see [Explicit solvers](Explicit-solvers)) keeps exactly one past state around and hands it to `step()` via the `history` parameter.

### Formulation

$$\frac{3}{2}u^{n+1} - 2u^n + \frac{1}{2}u^{n-1} = \Delta t \cdot f(u^{n+1}, t^{n+1})$$

In the [Newton residual convention](Solving-machinery#newton-iteration): $\alpha = 3/2$, $c = \Delta t$, $u^{*} = \dfrac{4u^n - u^{n-1}}{3}$ — derived by dividing through by $3/2$ and folding every known term into $u^{*}$. Unlike Backward Euler/Crank-Nicolson, `bdf2_step_newton` is BDF2-specific and lives in its own module rather than the shared `theta_method_step_newton`: it has exactly one consumer, so nothing is gained by generalising it further — it still reuses the same `finite_difference_jacobian` and the same shared [`newton::solve`](Solving-machinery#newton-iteration) loop underneath.

### Flow

```mermaid
flowchart TD
    A["step() called"] --> B{"history.first()?"}
    B -->|"None (very first step)"| C["theta_method_step, θ=1\n(bootstrap, unconditional,\nnever iterated Newton)"]
    B -->|"Some(u^n-1)"| D["bdf2_step_newton\n(iterated Newton, this integrator's\nown residual shape)"]
```

![BDF2 multistep dependency and Backward-Euler bootstrap](bdf2-multistep.svg)

### Stability

A-stable **and** L-stable — same qualitative damping behaviour as Backward Euler (amplification $\to 0$ for very stiff modes) but 2nd-order accurate, unlike Backward Euler's 1st order. This combination (2nd order *and* L-stable) is exactly why BDF2 is often preferred over both Backward Euler (1st order) and Crank-Nicolson (only A-stable) on stiff problems where both accuracy and clean damping matter.

### Divergence behaviour

Same shared mechanism as every other solver (`check_finite`/`SolverDivergence`/`SimulationSnapshot`), plus [Newton iteration](Solving-machinery#newton-iteration)'s `NewtonNotConverged` on the real BDF2 update. The bootstrap step is a plain, non-iterated Backward Euler correction — it cannot itself raise `NewtonNotConverged` (it never checks convergence), only `check_finite`'s ordinary divergence guard applies to it.

### Cost

Same per-iteration cost as the other implicit solvers (one linear solve per Newton iteration on the real update); the bootstrap step costs exactly one linear solve, unconditionally, regardless of any Newton configuration — it is the plain single-correction path, not a Newton call with `max_iterations` forced to 1.

### oxiflow abstraction layer

`BDF2Solver` — `with_newton_convergence`/`with_jacobian_strategy`/`with_max_newton_iterations`, the same three builders as the theta-method solvers, but **no sparse builders**: a known, documented gap (DD-043) — `BackwardEulerSolver`/`CrankNicolsonSolver` gained sparse dispatch in v0.6.0, `BDF2Solver` never did, and nothing in DD-044 addressed it either. `IntegratorKind::BDF2`; `IntegratorSpec::BDF2 { newton }` — deliberately carries no `sparse` field, matching this gap exactly rather than silently offering a builder that would have no effect.

---

<a name="French"></a>
# Solveurs implicites

[🇬🇧 English](#English) | 🇫🇷 Français

Les trois variantes implicites d'`IntegratorKind`. Chacune réduit son pas à une équation non linéaire résolue via la machinerie partagée couverte séparément dans la [Machinerie de résolution](Solving-machinery) — la boucle de Newton et le dispatch linéaire dense/creux **ne sont pas répétés ici** ; chaque section ci-dessous n'énonce que ce qui est spécifique à cet intégrateur (sa propre formule, ses propres paramètres de forme de résidu, ses propres écarts) et renvoie à la Machinerie de résolution pour le reste.

## Documents

- [Backward Euler](#backward-euler-1)
- [Crank-Nicolson](#crank-nicolson-1)
- [BDF2](#bdf2-1)

---

## Que signifie "raide" ?

Chaque section de cette page finit par parler d'un problème "raide" ou d'un "mode raide" — autant le définir avant que ça ne prenne tout son sens. Un système est **raide** quand il contient des échelles de temps très séparées : certaines composantes évoluent (ou décroissent) bien plus vite que d'autres, au sein de la même simulation. Une simple équation linéaire $u' = \lambda u$ en est l'exemple le plus simple — "raide" signifie que $|\lambda|$ est grand par rapport à l'échelle de temps qu'on cherche réellement à résoudre.

Dans les domaines physiques ciblés par oxiflow, la raideur est la règle plutôt que l'exception : une cinétique d'adsorption/réaction locale qui s'équilibre presque instantanément, couplée à un transport convectif ou diffusif bien plus lent (chromatographie, réaction-diffusion — voir [Équations et domaines physiques](Physical-equations)) ; une couche limite qui s'ajuste en microsecondes à côté d'un écoulement global qui évolue sur des minutes ; tout système où un ajustement interne rapide, généralement sans intérêt propre, coexiste avec la dynamique lente qui est l'objet réel de la simulation.

**Pourquoi ça compte pour choisir un solveur.** La condition CFL des [Solveurs explicites](Explicit-solvers) est exactement un énoncé sur la composante la *plus rapide* : `dt` doit être assez petit pour la stabilité de cette composante, même si personne ne cherche à la résoudre avec précision — la dynamique lente qui compte est entraînée à un pas de temps entièrement dicté par la partie du système la moins intéressante. C'est exactement pour cette raison que les méthodes implicites existent : elles libèrent le choix de `dt` de la contrainte de stabilité du mode le plus rapide, pour qu'il puisse à la place être choisi en fonction de la précision requise sur la seule dynamique lente. Chaque "mode raide" mentionné plus bas est exactement une de ces composantes rapides, généralement sans intérêt — jamais la partie physiquement pertinente de la solution.

---

## La méthode theta généralisée

Backward Euler et Crank-Nicolson ne sont pas deux formules sans rapport — ce sont la même famille à un paramètre, évaluée en deux points différents :

$$u^{n+1} = u^n + \Delta t\left[\theta\, f(u^{n+1}, t^{n+1}) + (1-\theta)\, f(u^n, t^n)\right], \qquad \theta \in [0, 1]$$

$\theta$ est un curseur entre deux façons d'évaluer la dérivée sur le pas : $\theta = 0$ l'évalue entièrement au *début* (Euler explicite — aucune équation à résoudre) ; $\theta = 1$ l'évalue entièrement à la *fin* (Backward Euler — entièrement implicite) ; $\theta = 0.5$ moyenne les deux extrémités à parts égales (Crank-Nicolson — la règle du trapèze appliquée à $f$). C'est exactement pour cette raison que le code d'oxiflow partage une seule fonction, `theta_method_step_newton`, entre les deux cas implicites ci-dessous plutôt que d'écrire chacun depuis zéro : ils ne diffèrent que par la valeur de $\theta$ passée en paramètre, rien d'autre dans la mécanique ne change.

### A-stabilité et L-stabilité, pour les néophytes

Les deux termes décrivent le comportement d'une méthode sur le problème raide le plus simple possible, $u' = \lambda u$ avec $\text{Re}(\lambda) < 0$ — un mode qui *devrait* décroître dans le temps. Appliquer un pas donne $u^{n+1} = R(z)\,u^n$ pour un certain **facteur d'amplification** $R(z)$, où $z = \lambda\Delta t$ ; répéter le pas multiplie simplement par $R(z)$ à nouveau à chaque fois, donc le comportement à long terme de la solution numérique est entièrement gouverné par le fait que $|R(z)|$ soit au-dessus ou en dessous de $1$.

- Les méthodes **explicites** (Euler explicite, RK4) ont un $R(z)$ qui ne reste $\le 1$ en module que sur une région *bornée* de $z$ — c'est exactement la restriction CFL des [Solveurs explicites](Explicit-solvers) : choisir un `dt` trop grand par rapport à la vitesse de décroissance de la physique, et la solution numérique explose alors même que la vraie décroît.
- **A-stable** signifie $|R(z)| \le 1$ pour *tout* $z$ avec $\text{Re}(z) < 0$ — quel que soit `dt`, aussi grand soit-il, ou la vitesse de décroissance du mode physique, la solution numérique n'explose jamais. C'est ce que signifie concrètement "aucune restriction CFL" pour Backward Euler, Crank-Nicolson et BDF2 ci-dessous : la stabilité cesse d'être une raison de choisir un petit `dt` — la précision devient la seule raison restante.
- **L-stable** est strictement plus fort : non seulement borné, mais $R(z) \to 0$ quand $z \to -\infty$ — un mode extrêmement raide (un mode qui devrait physiquement s'annuler presque instantanément par rapport à `dt`) est lui aussi ramené à (quasiment) zéro par la méthode elle-même, en accord avec la physique. A-stable *sans* être L-stable signifie que la méthode reste bornée mais peut échouer à reproduire cette décroissance physique rapide — elle peut à la place osciller en signe à une amplitude proche de l'originale, ce qui est borné (pas instable) mais visiblement pas ce que fait la vraie solution.

Chaque schéma ci-dessous trace exactement ce scénario pour un mode unique très raide : ce que fait la vraie solution (elle s'effondre vers zéro presque immédiatement) face à ce que fait la trajectoire numérique de chaque méthode — le même style de comparaison que les propres schémas des [Solveurs explicites](Explicit-solvers), plutôt qu'un tracé abstrait de région de stabilité.

---

<a name="backward-euler-1"></a>
## Backward Euler

### Récit

La méthode implicite la plus simple : `f` évaluée à la *fin* du pas plutôt qu'au début, au prix de la résolution d'une équation non linéaire pour `u^{n+1}` — via l'[itération de Newton](Solving-machinery#itération-de-newton) — au lieu d'une extrapolation directe. `BackwardEulerSolver::new()` (zéro-configuration) n'est pas un cas particulier greffé sur la boucle de Newton : il *est* la boucle de Newton, appelée avec `max_newton_iterations = 1` et `stiff_jacobian_convergence()`, ce qui reproduit exactement le comportement historique pré-DD-044 à correction unique — voir l'[itération de Newton](Solving-machinery#itération-de-newton) pour la raison pour laquelle une correction unique est déjà exacte pour un `f` affine.

### Formulation

$$u^{n+1} = u^n + \Delta t \cdot f(u^{n+1}, t^{n+1})$$

Un simple habillage de la méthode theta partagée (`θ=1`) — dans la [convention de résidu de Newton](Solving-machinery#itération-de-newton), $\alpha = 1$, $c = \Delta t$, $u^{*} = u^n$ (le terme $(1-\theta)$ s'annule entièrement à `θ=1`).

### Déroulement

```mermaid
flowchart TD
    A["step() appelé"] --> B{"sparse_solver\nconfiguré ?"}
    B -->|non| C["theta_method_step_newton, θ=1\n(dense, Newton itéré)"]
    B -->|oui| D["theta_method_step_adaptive, θ=1\n(correction unique — voir Solving machinery)"]
```

*(Le détail complet des deux branches — la boucle de Newton, le dispatch creux à coloration CPR, et l'écart où la branche creuse contourne entièrement Newton — vit dans la [Machinerie de résolution](Solving-machinery) ; ce diagramme ne fait que situer le point d'entrée propre à Backward Euler, `θ=1`.)*

![Région de A-stabilité de Backward Euler vs. le disque borné d'Euler explicite](backward-euler-stability.svg)

### Stabilité

Inconditionnellement A-stable pour `f` affine en `u` — aucune restriction de type CFL sur `dt`, contrairement aux solveurs explicites. Également **L-stable** : le facteur d'amplification $R(z) = 1/(1-z)$ (avec $z = \lambda\Delta t$) tend vers $0$ quand $z \to -\infty$, si bien que les modes les plus raides sont les plus fortement amortis — exactement la propriété qui permet à un problème raide qui exploserait sous `ForwardEulerSolver` de rester borné ici, quel que soit `dt`. Le prix de cet amortissement agressif : seulement **précis au 1er ordre** (erreur globale en $O(\Delta t)$) — voir la section stabilité de [Crank-Nicolson](#crank-nicolson-1) pour comprendre pourquoi ça compte plus qu'il n'y paraît.

### Comportement de divergence

Rien de spécifique au-delà de ce que couvre déjà l'[itération de Newton](Solving-machinery#itération-de-newton) (`OxiflowError::NewtonNotConverged` quand le chemin dense/itéré épuise son budget) et du mécanisme partagé `check_finite`/`SolverDivergence`/`SimulationSnapshot` commun à tous les solveurs de ce wiki.

### Coût

Une résolution linéaire par itération de Newton (voir la [Machinerie de résolution](Solving-machinery#dispatch-linéaire-densecreux) pour le détail du coût dense/creux lui-même) ; à la configuration par défaut (`max_newton_iterations = 1`), exactement une résolution par pas — le même coût par pas que l'implémentation pré-DD-044, par construction.

### Couche d'abstraction oxiflow

`BackwardEulerSolver` — les mêmes builders que documentés en détail dans la [Machinerie de résolution](Solving-machinery) (`with_newton_convergence`, `with_jacobian_strategy`, `with_max_newton_iterations`, et, sous `sparse`, `with_sparse_solver`/`with_sparse_threshold`/`with_jacobian_bandwidth`), appliqués avec `θ=1` figé. `IntegratorKind::BackwardEuler` est son étiquette ; `IntegratorSpec::BackwardEuler { newton, sparse }` est son pendant de construction sérialisable (voir [Solveurs explicites](Explicit-solvers) pour la distinction étiquette/construction, introduite là-bas).

---

<a name="crank-nicolson-1"></a>
## Crank-Nicolson

### Récit

Structure identique à Backward Euler en tout point sauf un nombre : `θ=0.5` au lieu de `θ=1`. Moyenner `f` aux deux extrémités du pas plutôt que de ne l'évaluer qu'à la fin achète un ordre de précision complet, au prix d'un comportement de stabilité qualitativement différent sur les problèmes très raides (voir ci-dessous) — le choix entre les deux est exactement ce compromis, pas une amélioration stricte dans un sens ou l'autre.

### Formulation

$$u^{n+1} = u^n + \frac{\Delta t}{2}\left[f(u^n, t^n) + f(u^{n+1}, t^{n+1})\right]$$

Dans la [convention de résidu de Newton](Solving-machinery#itération-de-newton) : $\alpha = 1$, $c = \tfrac{\Delta t}{2}$, $u^{*} = u^n + \tfrac{\Delta t}{2}f(u^n)$ — le terme $(1-\theta)$ ne s'annule plus à `θ=0.5`, contrairement à Backward Euler.

### Déroulement

Structure de dispatch identique à Backward Euler — voir le diagramme de cette section, avec `θ=0.5` substitué partout. L'écart "la branche creuse contourne Newton" documenté dans la [Machinerie de résolution](Solving-machinery#dispatch-linéaire-densecreux) s'applique ici à l'identique.

![Crank-Nicolson : converge par une oscillation amortie qui change de signe](crank-nicolson-stability.svg)

### Stabilité

A-stable — même région que Backward Euler — mais **pas L-stable** : le facteur d'amplification $R(z) = \dfrac{1+z/2}{1-z/2}$ est négatif et son module s'approche (sans jamais l'atteindre) de $1$ quand $z \to -\infty$, plutôt que de s'approcher de $0$ comme celui de Backward Euler. Pour tout `dt` réel et fini, la méthode converge tout de même — $|R(z)| < 1$ strictement, donc le schéma ci-dessus se rapproche bel et bien en spirale de la vraie ligne de base — mais un mode très raide le fait en changeant de signe à chaque pas, ne décroissant que lentement, en contraste marqué avec Backward Euler qui s'effondre sur la ligne de base en un seul pas. C'est pourquoi Crank-Nicolson est préféré quand la précision au 2ᵉ ordre compte plus que d'amortir agressivement chaque mode — et pourquoi Backward Euler ou BDF2 (tous deux L-stables) sont préférés quand les modes raides doivent être supprimés rapidement et proprement.

**Pourquoi "s'effondre plus lentement" ne veut pas dire "moins bon".** Il est tentant de lire le schéma ci-dessus et de conclure que Backward Euler résout simplement le système plus vite et serait donc le meilleur choix — cette lecture passe à côté de ce que représente réellement le mode raide. Une composante censée s'annuler physiquement presque instantanément par rapport à `dt` n'est, par construction, pas la partie de la solution qu'on cherche à résoudre avec précision — c'est du bruit numérique/physique dont une bonne méthode doit se débarrasser, pas quelque chose à suivre fidèlement. La vraie question est ce que chaque méthode fait au *reste* de la solution — la dynamique plus lente réellement simulée — et là, la comparaison s'inverse : Backward Euler n'est précis qu'au 1er ordre, Crank-Nicolson au 2ᵉ. Le mécanisme même qui permet à Backward Euler d'écraser un mode raide en un seul pas — un amortissement numérique fort et asymétrique — s'applique sans distinction à tous les modes, introduisant une dissipation numérique artificielle sur la dynamique pertinente elle aussi, au premier ordre. Le moyennage symétrique de Crank-Nicolson annule au contraire ce terme d'erreur dominant, si bien que son erreur sur la dynamique lente et physiquement pertinente décroît quadratiquement en `Δt` plutôt que linéairement, au prix de ne pas amortir aussi proprement les transitoires parasites. En pratique : privilégier Backward Euler ou BDF2 quand les composantes raides sont du bruit numérique à éliminer proprement ; privilégier Crank-Nicolson quand la précision de la dynamique lente compte plus que la propreté avec laquelle la méthode efface des transitoires qui allaient de toute façon s'annuler.

### Comportement de divergence

Identique à Backward Euler — rien de spécifique à Crank-Nicolson au-delà de l'[itération de Newton](Solving-machinery#itération-de-newton) et du mécanisme partagé `check_finite`. À noter compte tenu du profil de stabilité ci-dessus : un mode qui décroît lentement en changeant de signe n'est pas en soi un `NaN` — `check_finite` ne signalera pas une trajectoire bornée, oscillante mais convergente, qui reste néanmoins une mauvaise représentation d'une physique censée s'être effondrée presque instantanément ; seule une véritable explosion en virgule flottante est détectée.

### Coût

Profil de coût par itération identique à Backward Euler (une résolution linéaire par itération de Newton) ; `f` est évaluée une fois en $u^n$ en amont (intégrée dans $u^{*}$, hors de la boucle) puis une fois par itération ensuite — aucun coût supplémentaire dû au moyennage, puisque l'évaluation côté $u^n$ ne dépend jamais de l'inconnue itérée.

### Couche d'abstraction oxiflow

`CrankNicolsonSolver` — même surface de builders que `BackwardEulerSolver`, documentée une seule fois dans la [Machinerie de résolution](Solving-machinery). `IntegratorKind::CrankNicolson` ; `IntegratorSpec::CrankNicolson { newton, sparse }` — symétrique à `BackwardEuler` sur chaque champ.

---

<a name="bdf2-1"></a>
## BDF2

### Récit

Le seul intégrateur implicite de cette page qui ne soit pas une instance de méthode theta : une véritable méthode à deux pas nécessitant à la fois `u^n` et `u^{n-1}`, qui n'existe pas au tout premier pas. `BDF2Solver::step` gère ce cas avec l'amorçage standard des méthodes à deux pas — un simple pas de Backward Euler (`θ=1`, via `theta_method_step` brut, non configurable, jamais le `theta_method_step_newton` itéré) produit `u^1` à partir de `u^0` sans condition ; à partir du deuxième pas, la véritable mise à jour BDF2 s'exécute. `SteppableSolver::history_depth() = 1` est ce qui rend cela possible — le pilote partagé `solve_fixed_step` (voir [Solveurs explicites](Explicit-solvers)) conserve exactement un état passé et le transmet à `step()` via le paramètre `history`.

### Formulation

$$\frac{3}{2}u^{n+1} - 2u^n + \frac{1}{2}u^{n-1} = \Delta t \cdot f(u^{n+1}, t^{n+1})$$

Dans la [convention de résidu de Newton](Solving-machinery#itération-de-newton) : $\alpha = 3/2$, $c = \Delta t$, $u^{*} = \dfrac{4u^n - u^{n-1}}{3}$ — obtenu en divisant par $3/2$ et en regroupant chaque terme connu dans $u^{*}$. Contrairement à Backward Euler/Crank-Nicolson, `bdf2_step_newton` est spécifique à BDF2 et vit dans son propre module plutôt que dans le `theta_method_step_newton` partagé : il n'a qu'un seul consommateur, donc rien n'est gagné à le généraliser davantage — il réutilise tout de même le même `finite_difference_jacobian` et la même boucle partagée [`newton::solve`](Solving-machinery#itération-de-newton) en dessous.

### Déroulement

```mermaid
flowchart TD
    A["step() appelé"] --> B{"history.first() ?"}
    B -->|"None (tout premier pas)"| C["theta_method_step, θ=1\n(amorçage, sans condition,\njamais Newton itéré)"]
    B -->|"Some(u^n-1)"| D["bdf2_step_newton\n(Newton itéré, forme de résidu\npropre à cet intégrateur)"]
```

![Dépendance multi-pas de BDF2 et amorçage par Backward Euler](bdf2-multistep.svg)

### Stabilité

A-stable **et** L-stable — même comportement d'amortissement qualitatif que Backward Euler (amplification $\to 0$ pour les modes très raides) mais précis au 2ᵉ ordre, contrairement à Backward Euler (1er ordre). Cette combinaison (2ᵉ ordre *et* L-stable) est exactement pourquoi BDF2 est souvent préféré à la fois à Backward Euler (1er ordre) et à Crank-Nicolson (seulement A-stable) sur les problèmes raides où précision et amortissement propre comptent tous les deux.

### Comportement de divergence

Même mécanisme partagé que tout autre solveur (`check_finite`/`SolverDivergence`/`SimulationSnapshot`), plus le `NewtonNotConverged` de l'[itération de Newton](Solving-machinery#itération-de-newton) sur la véritable mise à jour BDF2. Le pas d'amorçage est une simple correction Backward Euler non itérée — il ne peut lui-même jamais lever `NewtonNotConverged` (il ne vérifie jamais la convergence), seul le garde-fou de divergence ordinaire de `check_finite` s'y applique.

### Coût

Même coût par itération que les autres solveurs implicites (une résolution linéaire par itération de Newton sur la mise à jour réelle) ; le pas d'amorçage coûte exactement une résolution linéaire, sans condition, indépendamment de toute configuration Newton — c'est le chemin brut à correction unique, pas un appel Newton avec `max_iterations` forcé à 1.

### Couche d'abstraction oxiflow

`BDF2Solver` — `with_newton_convergence`/`with_jacobian_strategy`/`with_max_newton_iterations`, les trois mêmes builders que les solveurs de méthode theta, mais **aucun builder creux** : un écart réel et documenté (DD-043) — `BackwardEulerSolver`/`CrankNicolsonSolver` ont reçu le dispatch creux en v0.6.0, `BDF2Solver` jamais, et rien dans DD-044 n'y a remédié non plus. `IntegratorKind::BDF2` ; `IntegratorSpec::BDF2 { newton }` — ne porte délibérément aucun champ `sparse`, correspondant exactement à cet écart plutôt que d'offrir silencieusement un builder qui n'aurait aucun effet.
