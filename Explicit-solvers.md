<a name="English"></a>
# Explicit solvers

🇬🇧 English | [🇫🇷 Français](#French)

This page covers the three explicit `IntegratorKind` variants — no linear or nonlinear system is ever solved; each step is a direct evaluation of `compute_physics()` at one or more points. Orthogonal to [Implicit solvers](Implicit-solvers) (which do solve a system, via [Solving machinery](Solving-machinery)) and to [Temporal integration](Temporal-integration) (composition across steps).

## Documents

- [Forward Euler](#forward-euler)
- [Runge-Kutta 4](#runge-kutta-4)
- [DoPri45 — adaptive embedded pair](#dopri45--adaptive-embedded-pair)

---

<a name="forward-euler"></a>
## Forward Euler

### Narrative

The simplest possible integrator: one evaluation of `f = compute_physics(u, ctx)` per step, extrapolated linearly. It was oxiflow's very first solver (v0.1.0), predating `DiscreteOperator`/`FluxDivergenceOperator` (INV-2, v0.5.0) entirely — yet it needed no change whatsoever when spatial operators arrived: `ForwardEulerSolver::step` calls `compute_physics()` through the ordinary `PhysicalModel` trait, and `DiscretizedModel<Op>` (wrapping an FV/WENO scheme, see [Spatial integrators](Spatial-integrators)) *is* a `PhysicalModel`. This is the WHAT/HOW separation paying for itself directly: an integrator written before spatial operators existed runs FV/WENO fields today without modification.

### Formulation

$$u^{n+1} = u^n + \Delta t \cdot f(u^n, \text{ctx}^n)$$

with $f = \text{compute\_physics}(u, \text{ctx})$, evaluated on `u` *after* boundary conditions have been applied for that step.

### Flow

```mermaid
flowchart LR
    A["calculators\n(topological order)"] --> B["apply(u, ctx)\nboundary conditions"]
    B --> C["compute_physics(u, ctx)\n= f"]
    C --> D["u ← u + Δt·f"]
```

![Forward Euler tangent-line step](euler-step.svg)

### Stability

Explicit methods require the CFL condition $\text{CFL} = v\,\Delta t/\Delta x \le 1$ for stability — **not enforced automatically**; the caller chooses `dt`. Local truncation error is $O(\Delta t^2)$ per step, global error $O(\Delta t)$ — the lowest order among oxiflow's integrators, the trade-off for needing only one `f` evaluation per step.

### Divergence behaviour

`ForwardEulerSolver` performs no adaptive control of its own — it runs through the shared `solve_fixed_step` driver, which calls `check_finite` on the state after every step. A non-finite value (typically the symptom of an unstable `dt` violating CFL) raises `OxiflowError::SolverDivergence`, triggers `Solver::on_divergence()` with a `SimulationSnapshot` capturing the partial trajectory up to that point, and stops the run — never a silent `NaN` propagating through the rest of the simulation.

### Cost

One `f` evaluation per step — the cheapest of every integrator on this page. The trade-off is entirely in step count: reaching a given accuracy on a smooth problem typically needs many more, smaller steps than RK4 would, since the error per step is only $O(\Delta t^2)$.

### oxiflow abstraction layer

`ForwardEulerSolver` (unit struct) implements both `Solver` (via the shared `solve_fixed_step`) and `SteppableSolver::step` (single-domain, `history_depth() = 0` — no past states needed). `euler_step` is a private helper computing `u + dt·f` on `ContextValue::ScalarField`. `IntegratorKind::Euler` is its label; it has no `IntegratorSpec` variant — nothing beyond the label needs configuring.

---

<a name="runge-kutta-4"></a>
## Runge-Kutta 4

### Narrative

Classical fourth-order explicit Runge-Kutta: four stage evaluations of `f` per step instead of Euler's one, combined into a weighted average that cancels error terms up to third order. Like Euler, it predates `DiscreteOperator`/`FluxDivergenceOperator` and needs no change to run against a `DiscretizedModel<Op>` today — same WHAT/HOW payoff. The one subtlety RK4 introduces that Euler does not: boundary conditions must be re-applied at *each* of the four stages, not once per outer step — a Dirichlet value enforced only at the start would otherwise drift across the intermediate, transient states $u + \tfrac{\Delta t}{2}k_1$, etc.

### Formulation

$$
\begin{aligned}
k_1 &= f(t,\ u) \\
k_2 &= f\!\left(t + \tfrac{\Delta t}{2},\ u + \tfrac{\Delta t}{2} k_1\right) \\
k_3 &= f\!\left(t + \tfrac{\Delta t}{2},\ u + \tfrac{\Delta t}{2} k_2\right) \\
k_4 &= f\!\left(t + \Delta t,\ u + \Delta t\, k_3\right)
\end{aligned}
\qquad
u^{n+1} = u^n + \frac{\Delta t}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right)
$$

`t` passed to `ComputeContext` varies per stage (`t`, `t+Δt/2`, `t+Δt/2`, `t+Δt`); `dt` itself stays the *outer* step size at every stage — it identifies the configured step, not a per-stage delta.

### Flow

```mermaid
flowchart TD
    A["k1 = f(t, u)\nBCs applied to u"] --> B["u2 = u + Δt/2·k1\nBCs applied to u2"]
    B --> C["k2 = f(t+Δt/2, u2)"]
    C --> D["u3 = u + Δt/2·k2\nBCs applied to u3"]
    D --> E["k3 = f(t+Δt/2, u3)"]
    E --> F["u4 = u + Δt·k3\nBCs applied to u4"]
    F --> G["k4 = f(t+Δt, u4)"]
    G --> H["u ← u + Δt/6·(k1+2k2+2k3+k4)"]
```

![RK4 four-stage slope evaluation](rk4-stages.svg)

### Stability

A larger stability region along the imaginary axis than Forward Euler, but still explicit: the same CFL bound $v\,\Delta t/\Delta x \le 1$ still applies and is still the caller's responsibility, not automatically enforced. Local truncation error $O(\Delta t^5)$, global error $O(\Delta t^4)$.

### Divergence behaviour

Identical mechanism to Forward Euler — `solve_fixed_step` calls `check_finite` after the combined step; a non-finite result raises `OxiflowError::SolverDivergence` with a `SimulationSnapshot` of the partial run, uniformly across every fixed-step solver on this wiki.

### Cost

Four `f` evaluations per step (plus four boundary-condition applications) — four times Euler's per-step cost, traded for two extra orders of accuracy. For a smooth, non-stiff problem, RK4 typically needs far fewer steps overall than Euler to reach the same tolerance, more than recovering the per-step overhead.

### oxiflow abstraction layer

`RK4Solver` (unit struct), same `Solver`/`SteppableSolver` split as Euler. `combine` (private helper, `u + scale·k`) and `rk4_combine` (private, the weighted sum) are the two building blocks; neither is exposed. `IntegratorKind::RK4` is its label, no `IntegratorSpec` variant.

---

<a name="dopri45--adaptive-embedded-pair"></a>
## DoPri45 — adaptive embedded pair

### Narrative

A 7-stage embedded Runge-Kutta pair (Dormand-Prince, 1980): a 5th-order solution is *propagated* (local extrapolation) while a 4th-order solution — never computed explicitly, only its *difference* from the 5th-order one — supplies a cheap, built-in error estimate at no extra evaluations beyond the 7 stages themselves. That estimate drives a step-size controller choosing its own `dt` between calls, unlike every other solver on this wiki. This is also why DoPri45 implements `Solver` only, not `SteppableSolver`: `MultiDomainOrchestrator`'s v1 scope synchronises `dt` across domains (DD-031), which is in direct tension with a method whose entire purpose is choosing its own `dt` — not a gap orthogonal to that limitation, the same one.

**Verification status.** The Butcher tableau coefficients were verified by hand (row sums $\sum_j a_{ij} = c_i$, $\sum b_i = 1$, $\sum b_i^* = 1$) in an environment with no working compiler — these consistency checks catch most transcription errors but do not guarantee every individual coefficient is correct. Cross-check against a published source (Hairer/Nørsett/Wanner, or Dormand & Prince 1980) before relying on this in production.

### Formulation

The FSAL (First Same As Last) property means stage 7's evaluation point *is* the 5th-order solution — no separate weighted sum needed. Step acceptance and the next `dt` come from `StepSizeController` (DD-036), shared machinery agnostic to Runge-Kutta specifics — it takes one abstract error norm in, returns accept/reject and a new `dt`. Per-component error is scaled and combined as an RMS norm (Hairer/Nørsett/Wanner convention):

$$\text{err} = \sqrt{\frac{1}{n}\sum_{i=1}^{n}\left(\frac{y_{5,i} - y^{*}_{4,i}}{\text{atol} + \text{rtol}\,|y_{5,i}|}\right)^2}$$

accepted when $\text{err} \le 1$. The next `dt` is a PI (proportional-integral) controller (Gustafsson) — depends on both the current and the previous error norm, damping oscillation better than plain proportional control:

$$\Delta t_{\text{next}} = \Delta t \cdot \text{clamp}\!\left(0.9 \cdot \text{err}^{-\beta_1}\cdot\text{err}_{\text{prev}}^{\beta_2},\ 0.2,\ 5.0\right), \qquad \beta_1 = \frac{0.7}{\text{order}},\ \beta_2 = \frac{0.4}{\text{order}}$$

falling back to plain proportional control ($\Delta t \cdot 0.9\cdot\text{err}^{-1/\text{order}}$) on the very first call, before a previous error exists. The result is clamped to $[\Delta t_{\min}, \Delta t_{\max}]$.

### Flow

```mermaid
flowchart TD
    A["attempt step with local_dt"] --> B["7-stage DoPri tableau\n→ y5, error estimate"]
    B --> C["error_norm (RMS, atol/rtol)"]
    C --> D{"accept?\n(err ≤ 1)"}
    D -->|yes| E["u ← y5, t ← t+local_dt\ncheck_finite"]
    E --> F["dt ← controller.next_dt"]
    D -->|no| G["rejected_steps += 1\nsuggested ← controller.next_dt"]
    G --> H{"rejections ≥ MAX\nor suggested ≤ dt_min?"}
    H -->|yes| I["OxiflowError::SolverDivergence\n+ SimulationSnapshot"]
    H -->|no| A
```

![Adaptive step size shrinking with curvature](dopri45-adaptive.svg)

### Stability

Order 5 (propagated), embedded order-4 estimate — both explicit, so the same CFL-type stability bound applies in principle, but the controller's own error tolerance (`rtol`/`atol`) is what actually drives step-size choice in practice: it shrinks `dt` automatically wherever the solution curves sharply (where truncation error grows) and grows it wherever the solution is nearly linear, without the caller ever specifying a fixed `dt`.

### Divergence behaviour

Two distinct paths, both ending in `OxiflowError::SolverDivergence` with a `SimulationSnapshot` of the partial trajectory: (1) the same `check_finite` guard as every other solver, applied after each *accepted* step; (2) a dedicated rejection-exhaustion guard — if a step is rejected `MAX_REJECTIONS_PER_STEP` times in a row, or the controller's suggested next `dt` would fall at or below `dt_min`, the run stops rather than shrinking `dt` toward zero forever chasing an unreachable tolerance.

### Cost

Seven `f` evaluations per *attempted* step (accepted or rejected) — more than RK4's four, but the adaptive `dt` typically more than compensates on problems with uneven stiffness: large steps where the solution is smooth, small steps only where curvature demands them, rather than a single fixed `dt` sized for the worst local behaviour everywhere. Rejected steps are pure overhead — seven evaluations spent, then discarded — so a poorly chosen `dt_init` or overly tight tolerance shows up directly as a high `rejected_steps` count in `SimulationResult::metadata`.

### oxiflow abstraction layer

`DoPri45Solver` implements `Solver` only. `dopri45_stages` (private) runs the 7-stage tableau; `StepSizeController` (`solver::methods::step_control`) is the public, integrator-agnostic controller — its `error_norm`/`accept`/`next_dt` are the only public surface, deliberately unaware of Runge-Kutta or Butcher tableaux, so a future adaptive implicit solver could reuse it with a different error source (the usual truncation-error norm on Newton convergence, or a forced rejection on Newton failure — see [Solving machinery](Solving-machinery)). `IntegratorKind::DoPri45` is its label. Accepted/rejected counts surface in `SimulationResult::metadata` under `"solver.accepted_steps"`/`"solver.rejected_steps"`.

---

<a name="French"></a>
# Solveurs explicites

[🇬🇧 English](#English) | 🇫🇷 Français

Cette page couvre les trois variantes explicites d'`IntegratorKind` — aucun système linéaire ou non linéaire n'est jamais résolu ; chaque pas est une évaluation directe de `compute_physics()` en un ou plusieurs points. Orthogonale aux [Solveurs implicites](Implicit-solvers) (qui résolvent un système, via la [Machinerie de résolution](Solving-machinery)) et à l'[Intégration temporelle](Temporal-integration) (composition entre pas).

## Documents

- [Euler explicite](#euler-explicite)
- [Runge-Kutta 4](#runge-kutta-4-1)
- [DoPri45 — paire emboîtée adaptative](#dopri45--paire-emboîtée-adaptative)

---

<a name="euler-explicite"></a>
## Euler explicite

### Récit

L'intégrateur le plus simple possible : une seule évaluation de `f = compute_physics(u, ctx)` par pas, extrapolée linéairement. C'était le tout premier solveur d'oxiflow (v0.1.0), antérieur à `DiscreteOperator`/`FluxDivergenceOperator` (INV-2, v0.5.0) — et pourtant il n'a nécessité aucune modification à l'arrivée des opérateurs spatiaux : `ForwardEulerSolver::step` appelle `compute_physics()` via le trait `PhysicalModel` ordinaire, et `DiscretizedModel<Op>` (qui enveloppe un schéma FV/WENO, voir [Intégrateurs spatiaux](Spatial-integrators)) *est* un `PhysicalModel`. C'est la séparation WHAT/HOW qui se rentabilise directement : un intégrateur écrit avant même que les opérateurs spatiaux existent fait tourner des champs FV/WENO aujourd'hui sans modification.

### Formulation

$$u^{n+1} = u^n + \Delta t \cdot f(u^n, \text{ctx}^n)$$

avec $f = \text{compute\_physics}(u, \text{ctx})$, évaluée sur `u` *après* application des conditions aux limites pour ce pas.

### Déroulement

```mermaid
flowchart LR
    A["calculateurs\n(ordre topologique)"] --> B["apply(u, ctx)\nconditions aux limites"]
    B --> C["compute_physics(u, ctx)\n= f"]
    C --> D["u ← u + Δt·f"]
```

![Pas d'Euler explicite par tangente](euler-step.svg)

### Stabilité

Les méthodes explicites exigent la condition CFL $\text{CFL} = v\,\Delta t/\Delta x \le 1$ pour la stabilité — **non imposée automatiquement** ; l'appelant choisit `dt`. L'erreur de troncature locale est en $O(\Delta t^2)$ par pas, l'erreur globale en $O(\Delta t)$ — le plus faible ordre parmi les intégrateurs d'oxiflow, contrepartie de n'avoir besoin que d'une seule évaluation de `f` par pas.

### Comportement de divergence

`ForwardEulerSolver` n'a aucun contrôle adaptatif propre — il passe par le pilote partagé `solve_fixed_step`, qui appelle `check_finite` sur l'état après chaque pas. Une valeur non finie (typiquement le symptôme d'un `dt` instable violant la CFL) lève `OxiflowError::SolverDivergence`, déclenche `Solver::on_divergence()` avec un `SimulationSnapshot` capturant la trajectoire partielle jusqu'à ce point, et arrête l'exécution — jamais un `NaN` silencieux se propageant dans le reste de la simulation.

### Coût

Une évaluation de `f` par pas — le moins coûteux de tous les intégrateurs de cette page. Le compromis se joue entièrement sur le nombre de pas : atteindre une précision donnée sur un problème régulier exige typiquement beaucoup plus de pas, plus petits, que RK4, puisque l'erreur par pas n'est qu'en $O(\Delta t^2)$.

### Couche d'abstraction oxiflow

`ForwardEulerSolver` (struct unité) implémente à la fois `Solver` (via `solve_fixed_step` partagé) et `SteppableSolver::step` (mono-domaine, `history_depth() = 0` — aucun état passé nécessaire). `euler_step` est un helper privé calculant `u + dt·f` sur `ContextValue::ScalarField`. `IntegratorKind::Euler` est son étiquette ; aucune variante `IntegratorSpec` — rien au-delà de l'étiquette n'a besoin de configuration.

---

<a name="runge-kutta-4-1"></a>
## Runge-Kutta 4

### Récit

Runge-Kutta explicite classique d'ordre quatre : quatre évaluations de `f` par pas au lieu d'une seule pour Euler, combinées en une moyenne pondérée qui annule les termes d'erreur jusqu'à l'ordre trois. Comme Euler, il est antérieur à `DiscreteOperator`/`FluxDivergenceOperator` et ne nécessite aucune modification pour tourner sur un `DiscretizedModel<Op>` aujourd'hui — même bénéfice WHAT/HOW. La seule subtilité que RK4 introduit et qu'Euler n'a pas : les conditions aux limites doivent être réappliquées à *chacun* des quatre étages, pas une seule fois par pas externe — une valeur de Dirichlet imposée seulement au début dériverait sinon sur les états transitoires intermédiaires $u + \tfrac{\Delta t}{2}k_1$, etc.

### Formulation

$$
\begin{aligned}
k_1 &= f(t,\ u) \\
k_2 &= f\!\left(t + \tfrac{\Delta t}{2},\ u + \tfrac{\Delta t}{2} k_1\right) \\
k_3 &= f\!\left(t + \tfrac{\Delta t}{2},\ u + \tfrac{\Delta t}{2} k_2\right) \\
k_4 &= f\!\left(t + \Delta t,\ u + \Delta t\, k_3\right)
\end{aligned}
\qquad
u^{n+1} = u^n + \frac{\Delta t}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right)
$$

Le `t` transmis à `ComputeContext` varie selon l'étage (`t`, `t+Δt/2`, `t+Δt/2`, `t+Δt`) ; `dt` lui-même reste le pas *externe* configuré à chaque étage — il identifie le pas configuré, pas un delta propre à l'étage.

### Déroulement

```mermaid
flowchart TD
    A["k1 = f(t, u)\nCL appliquées sur u"] --> B["u2 = u + Δt/2·k1\nCL appliquées sur u2"]
    B --> C["k2 = f(t+Δt/2, u2)"]
    C --> D["u3 = u + Δt/2·k2\nCL appliquées sur u3"]
    D --> E["k3 = f(t+Δt/2, u3)"]
    E --> F["u4 = u + Δt·k3\nCL appliquées sur u4"]
    F --> G["k4 = f(t+Δt, u4)"]
    G --> H["u ← u + Δt/6·(k1+2k2+2k3+k4)"]
```

![Évaluation des quatre étages de pente RK4](rk4-stages.svg)

### Stabilité

Une région de stabilité plus large qu'Euler explicite le long de l'axe imaginaire, mais toujours explicite : la même borne CFL $v\,\Delta t/\Delta x \le 1$ s'applique toujours et reste de la responsabilité de l'appelant, non imposée automatiquement. Erreur de troncature locale en $O(\Delta t^5)$, erreur globale en $O(\Delta t^4)$.

### Comportement de divergence

Mécanisme identique à Euler explicite — `solve_fixed_step` appelle `check_finite` après le pas combiné ; un résultat non fini lève `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle, uniformément sur chaque solveur à pas fixe de ce wiki.

### Coût

Quatre évaluations de `f` par pas (plus quatre applications de conditions aux limites) — quatre fois le coût par pas d'Euler, échangé contre deux ordres de précision supplémentaires. Sur un problème régulier et non raide, RK4 nécessite typiquement bien moins de pas au total qu'Euler pour atteindre la même tolérance, largement de quoi compenser le surcoût par pas.

### Couche d'abstraction oxiflow

`RK4Solver` (struct unité), même répartition `Solver`/`SteppableSolver` qu'Euler. `combine` (helper privé, `u + scale·k`) et `rk4_combine` (privé, la somme pondérée) sont les deux briques ; aucune n'est exposée. `IntegratorKind::RK4` est son étiquette, aucune variante `IntegratorSpec`.

---

<a name="dopri45--paire-emboîtée-adaptative"></a>
## DoPri45 — paire emboîtée adaptative

### Récit

Une paire de Runge-Kutta emboîtée à 7 étages (Dormand-Prince, 1980) : une solution d'ordre 5 est *propagée* (extrapolation locale) tandis qu'une solution d'ordre 4 — jamais calculée explicitement, seule sa *différence* avec celle d'ordre 5 est utilisée — fournit une estimation d'erreur intégrée à coût quasi nul, sans évaluation supplémentaire au-delà des 7 étages eux-mêmes. Cette estimation pilote un contrôleur de pas qui choisit son propre `dt` d'un appel à l'autre, contrairement à tout autre solveur de ce wiki. C'est aussi pourquoi DoPri45 implémente `Solver` seul, pas `SteppableSolver` : le périmètre v1 de `MultiDomainOrchestrator` synchronise `dt` entre domaines (DD-031), ce qui est en tension directe avec une méthode dont la raison d'être est justement de choisir son propre `dt` — pas un écart orthogonal à cette limitation, le même écart.

**État de vérification.** Les coefficients du tableau de Butcher ont été vérifiés à la main (sommes de ligne $\sum_j a_{ij} = c_i$, $\sum b_i = 1$, $\sum b_i^* = 1$) dans un environnement sans compilateur fonctionnel — ces vérifications de cohérence détectent la plupart des erreurs de transcription mais ne garantissent pas que chaque coefficient individuel est correct. À recouper avec une source publiée (Hairer/Nørsett/Wanner, ou Dormand & Prince 1980) avant de s'y fier en production.

### Formulation

La propriété FSAL (First Same As Last) signifie que le point d'évaluation du 7ᵉ étage *est* la solution d'ordre 5 — aucune somme pondérée séparée n'est nécessaire. L'acceptation du pas et le `dt` suivant proviennent de `StepSizeController` (DD-036), une machinerie partagée agnostique aux spécificités de Runge-Kutta — elle prend une norme d'erreur abstraite en entrée, retourne accept/reject et un nouveau `dt`. L'erreur par composante est mise à l'échelle et combinée en une norme RMS (convention Hairer/Nørsett/Wanner) :

$$\text{err} = \sqrt{\frac{1}{n}\sum_{i=1}^{n}\left(\frac{y_{5,i} - y^{*}_{4,i}}{\text{atol} + \text{rtol}\,|y_{5,i}|}\right)^2}$$

acceptée quand $\text{err} \le 1$. Le `dt` suivant provient d'un contrôleur PI (proportionnel-intégral) (Gustafsson) — dépend à la fois de l'erreur courante et de la précédente, amortissant mieux l'oscillation qu'un contrôle purement proportionnel :

$$\Delta t_{\text{suivant}} = \Delta t \cdot \text{clamp}\!\left(0.9 \cdot \text{err}^{-\beta_1}\cdot\text{err}_{\text{préc}}^{\beta_2},\ 0.2,\ 5.0\right), \qquad \beta_1 = \frac{0.7}{\text{ordre}},\ \beta_2 = \frac{0.4}{\text{ordre}}$$

repliant sur un contrôle purement proportionnel ($\Delta t \cdot 0.9\cdot\text{err}^{-1/\text{ordre}}$) au tout premier appel, avant qu'une erreur précédente n'existe. Le résultat est borné à $[\Delta t_{\min}, \Delta t_{\max}]$.

### Déroulement

```mermaid
flowchart TD
    A["tentative de pas avec local_dt"] --> B["tableau DoPri à 7 étages\n→ y5, estimation d'erreur"]
    B --> C["error_norm (RMS, atol/rtol)"]
    C --> D{"accepté ?\n(err ≤ 1)"}
    D -->|oui| E["u ← y5, t ← t+local_dt\ncheck_finite"]
    E --> F["dt ← controller.next_dt"]
    D -->|non| G["rejected_steps += 1\nsuggested ← controller.next_dt"]
    G --> H{"rejets ≥ MAX\nou suggested ≤ dt_min ?"}
    H -->|oui| I["OxiflowError::SolverDivergence\n+ SimulationSnapshot"]
    H -->|non| A
```

![Pas de temps adaptatif qui rétrécit avec la courbure](dopri45-adaptive.svg)

### Stabilité

Ordre 5 (propagé), estimation d'ordre 4 emboîtée — les deux explicites, donc la même borne de stabilité de type CFL s'applique en principe, mais c'est la tolérance d'erreur propre au contrôleur (`rtol`/`atol`) qui pilote réellement le choix du pas en pratique : il rétrécit `dt` automatiquement là où la solution se courbe fortement (où l'erreur de troncature croît) et l'agrandit là où elle est quasi linéaire, sans que l'appelant n'ait jamais à spécifier un `dt` fixe.

### Comportement de divergence

Deux chemins distincts, tous deux se terminant en `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle : (1) le même garde-fou `check_finite` que tout autre solveur, appliqué après chaque pas *accepté* ; (2) un garde-fou dédié à l'épuisement des rejets — si un pas est rejeté `MAX_REJECTIONS_PER_STEP` fois de suite, ou si le `dt` suivant suggéré par le contrôleur tomberait à `dt_min` ou en dessous, l'exécution s'arrête plutôt que de faire tendre `dt` vers zéro indéfiniment en poursuivant une tolérance inatteignable.

### Coût

Sept évaluations de `f` par pas *tenté* (accepté ou rejeté) — plus que les quatre de RK4, mais le `dt` adaptatif compense typiquement largement sur des problèmes à raideur inégale : grands pas là où la solution est régulière, petits pas seulement là où la courbure l'exige, plutôt qu'un unique `dt` fixe dimensionné pour le pire comportement local partout. Les pas rejetés sont un pur surcoût — sept évaluations dépensées puis jetées — si bien qu'un `dt_init` mal choisi ou une tolérance trop serrée se traduit directement par un nombre élevé de `rejected_steps` dans `SimulationResult::metadata`.

### Couche d'abstraction oxiflow

`DoPri45Solver` n'implémente que `Solver`. `dopri45_stages` (privé) exécute le tableau à 7 étages ; `StepSizeController` (`solver::methods::step_control`) est le contrôleur public, agnostique à l'intégrateur — `error_norm`/`accept`/`next_dt` sont sa seule surface publique, délibérément ignorante de Runge-Kutta ou des tableaux de Butcher, afin qu'un futur solveur implicite adaptatif puisse le réutiliser avec une autre source d'erreur (la norme d'erreur de troncature habituelle en cas de convergence de Newton, ou un rejet forcé en cas d'échec de Newton — voir la [Machinerie de résolution](Solving-machinery)). `IntegratorKind::DoPri45` est son étiquette. Les comptages accepté/rejeté apparaissent dans `SimulationResult::metadata` sous `"solver.accepted_steps"`/`"solver.rejected_steps"`.
