<a name="English"></a>
# Numerical integrators & solvers — overview

🇬🇧 English | [🇫🇷 Français](#French)

This page is the entry point of the numerical-methods pages. It explains how oxiflow turns a partial differential equation into something a computer can advance in time, names the three choices every simulation makes along the way, and points to the page that covers each one.

- [The subject: from a PDE to a system of ODEs](#the-subject-from-a-pde-to-a-system-of-odes)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Pairing the choices](#pairing-the-choices)
- [Where to go next](#where-to-go-next)

---

## The subject: from a PDE to a system of ODEs

Every problem oxiflow handles has the canonical form

```math
\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)
```

where $u(\mathbf{x}, t)$ is a field defined at every point of space and every instant. A computer cannot store a function of a continuous variable, so the field has to be replaced by a finite set of numbers, in space and in time.

oxiflow does this in two separate stages, a classical approach known as the **method of lines**:

1. **Space first.** The field is represented by its values $`u_i(t)`$ at a finite set of points (nodes or cells) of a mesh. The spatial derivatives in $\nabla \cdot F$ are replaced by combinations of neighbouring values. What remains is a system of ordinary differential equations (ODEs) in time only, one equation per unknown: the *semi-discrete* system.
2. **Time second.** That system is advanced from one instant to the next by a time integrator, exactly as one would integrate any system of ODEs.

The name comes from the picture: once space is discretised, each node carries its own curve $`u_i(t)`$, a vertical *line* in the space-time plane, and the time integrator follows all the lines together.

The alternative, discretising space and time together (space-time finite elements, for instance), is not used by oxiflow. Separating the two stages is what lets any spatial scheme be combined with any time integrator, and it is the numerical side of the WHAT/HOW separation described in [Architecture](Architecture#English).

![Where the integrator and the solver actually act, between two instants](control-volume-two-instants.svg)

## Mathematical formulation

**Semi-discretisation.** With $N$ unknowns gathered in a vector $`\mathbf{u}(t) = (u_1, \dots, u_N)^\top`$, the spatial scheme produces a function $\mathbf{f}$ such that

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad f_i(\mathbf{u}, t) = S_i(\mathbf{u}, t) - (\nabla \cdot F)_i(\mathbf{u})
```

where $`(\nabla \cdot F)_i`$ is the discrete approximation of the flux divergence at unknown $i$, built from a few neighbours of $i$ (the *stencil*). Boundary conditions close the stencils at the edges of the domain: they fix or constrain the values at boundary nodes before $\mathbf{f}$ is evaluated. A node whose value a condition imposes is held fixed, $`du_i/dt = 0`$.

**Initial value problem.** Together with an initial state $`\mathbf{u}(t_0) = \mathbf{u}_0`$, this is an initial value problem (a Cauchy problem). A time integrator replaces $\mathbf{u}(t)$ by a sequence $\mathbf{u}^n \approx \mathbf{u}(t^n)$, with $t^{n+1} = t^n + \Delta t$, computed one step at a time.

**Explicit and implicit steps.** An *explicit* step computes $\mathbf{u}^{n+1}$ directly from known states, for example Forward Euler:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

$\mathbf{f}$ is a rate of change (units of $u$ per unit of time), so the product $\Delta t \cdot \mathbf{f}$ is an increment with the units of $u$: the step adds to $\mathbf{u}^n$ the slope at the start of the step multiplied by the step length.

An *implicit* step evaluates $\mathbf{f}$ at the unknown state, for example Backward Euler:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

The unknown $\mathbf{u}^{n+1}$ now appears on both sides. Moving everything to one side gives the equation each step has to solve, written as a *residual* that must vanish:

```math
\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{u}^{n+1} - \mathbf{u}^n - \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) = \mathbf{0}
```

How hard that is depends on the shape of $\mathbf{f}$:

- **$\mathbf{f}$ affine in $\mathbf{u}$** (first order: $\mathbf{f}(\mathbf{u}, t) = A \cdot \mathbf{u} + \mathbf{b}(t)$, with a constant matrix $A$, as for linear diffusion). The residual is then affine too, a straight line in one dimension, and its root is found in one go by a single linear solve:

```math
(I - \Delta t \cdot A) \cdot \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{b}(t^{n+1})
```

- **$\mathbf{f}$ nonlinear** (adsorption isotherms, reaction terms, Burgers' advection…). The residual is a curve, and no single linear solve lands on its root. The simplest remedy is Newton's method, which builds a sequence of estimates $`\mathbf{u}_0, \mathbf{u}_1, \mathbf{u}_2, \dots`$ converging to $\mathbf{u}^{n+1}$:

1. **Start** from a known state, the previous one: $`\mathbf{u}_0 = \mathbf{u}^n`$.
2. **Linearise.** Near the current estimate $`\mathbf{u}_k`$, replace $\mathbf{f}$ by its tangent, its first-order expansion with the Jacobian matrix $J = \partial \mathbf{f} / \partial \mathbf{u}$:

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
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert \le \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert \quad \Longrightarrow \quad \mathbf{u}^{n+1} = \mathbf{u}_{k+1}
```

   Otherwise the loop goes back to step 2 from the new estimate, as long as the iteration budget allows; past it, the step fails rather than return an inaccurate state.

Each correction is only approximate because the tangent is not the curve, but near the root the error is roughly squared at every iteration, so a few iterations usually suffice. The affine case is the special case where the tangent is the function itself: the first correction lands exactly on $\mathbf{u}^{n+1}$.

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

oxiflow does not ask the model whether $\mathbf{f}$ is affine: it always runs the Newton loop, and on an affine $\mathbf{f}$ the first correction already satisfies the stopping criterion. Its default budget is a single iteration, enough for an affine $\mathbf{f}$; a nonlinear model needs a larger budget, set with `with_max_newton_iterations`, otherwise the step stops with `NewtonNotConverged` instead of returning an unconverged state. [Solving machinery](Solving-machinery#English) details the loop, its stopping criteria and the linear solve.

**Two sources of error.** The computed solution differs from the exact one by a spatial error, of order $\Delta x^p$ for a scheme of order $p$, and a temporal error, of order $\Delta t^q$ for an integrator of order $q$. The larger of the two dominates. Stability is a separate requirement: an explicit step is only stable for $\Delta t$ below a limit set by the fastest dynamics of $\mathbf{f}$ (the Courant–Friedrichs–Lewy condition for transport, a $\Delta x^2$ limit for diffusion), while the implicit integrators of oxiflow are stable for any $\Delta t$ on decaying problems. [Temporal integration](Temporal-integration#English) develops both notions.

## How oxiflow organises it

Each term of the formulation has one owner in the crate:

| Mathematical object | oxiflow |
|---|---|
| Mesh, nodes, $\Delta x$ | `Mesh` (`UniformGrid1D` today), never exposed as `dx`/`nx` in the public API (INV-1) |
| State $\mathbf{u}$ | `ContextValue::ScalarField` (one value per node) or `ContextValue::VectorField` (several components per node) |
| $`(\nabla \cdot F)_i`$ in flux form | a `FluxDivergenceOperator` (finite volumes, WENO, limiters), wrapped as a model by `DiscretizedModel` |
| Derivatives used inside a model | a `DiscreteOperator` (finite differences), reached through a `ContextCalculator` such as `FDGradientCalculator` or `FDLaplacianCalculator` |
| $`S_i`$ and the rest of $\mathbf{f}$ | `PhysicalModel::compute_physics`, which returns $d\mathbf{u}/dt$; several contributions add up through `CompositeModel` |
| Boundary conditions | `BoundaryCondition` implementations attached to the `Domain` |
| Time integrator | a `Solver` (and `SteppableSolver` for single steps): explicit, implicit or composed |
| Newton and linear systems | internal to the implicit solvers, configured through their builders |

The diagram below follows one evaluation of $\mathbf{f}$ and one time step through these pieces.

```mermaid
flowchart TD
    A["PDE in canonical form\n∂u/∂t + ∇·F = S"] --> B["Spatial discretisation\nMesh + spatial scheme"]
    B --> C["Semi-discrete system\ndu/dt = f(u, t)"]
    C --> D["Evaluate f at a state u\n1. context calculators\n2. boundary conditions\n3. PhysicalModel::compute_physics\n4. constrained nodes held fixed"]
    D --> E{"Time integrator"}
    E -->|explicit| F["u_next from known states\nForward Euler, RK4, DoPri45"]
    E -->|implicit| G["Algebraic system for u_next\nBackward Euler, Crank–Nicolson, BDF2"]
    E -->|composed| H["Sub-integrators in sequence\nStrang splitting"]
    G --> I["Newton iterations"]
    I --> J["Linear solve\ndense or banded"]
    J --> K["u_next"]
    F --> K
    H --> K
    K --> L["check_finite, save, next step"]
```

The order in step D is the contractual execution order of every solver: the calculators that boundary conditions depend on run first, the conditions are applied to the state, the remaining calculators run, then the model computes $d\mathbf{u}/dt$, and the nodes a condition imposes get a zero derivative so that no integrator or Newton iteration moves them.

## How oxiflow solves it

A simulation is three independent choices, each made on the HOW side, without touching the physical model:

```mermaid
flowchart LR
    M["PhysicalModel\n(WHAT)"] --> S1
    S1["1. Spatial scheme\nfinite differences, finite volumes,\nWENO, limiters, adaptive blend"] --> S2
    S2["2. Time integrator\nexplicit, implicit, composed"] --> S3
    S3["3. If implicit: resolution\nNewton settings, dense or banded\nlinear system"]
```

1. **How to discretise space** — [Spatial integrators](Spatial-integrators#English). Finite differences (first and second order), finite volumes (first and second order), third- and fifth-order weighted essentially non-oscillatory schemes (WENO3, WENO5), flux limiters, and an adaptive blend of WENO and limiters.
2. **How to advance in time** — [Temporal integration](Temporal-integration#English) for the common theory and for composition, then [Explicit solvers](Explicit-solvers#English) (Forward Euler, fourth-order Runge–Kutta RK4, adaptive Dormand–Prince DoPri45) and [Implicit solvers](Implicit-solvers#English) (Backward Euler, Crank–Nicolson, second-order backward differentiation formula BDF2).
3. **How to solve an implicit step** — [Solving machinery](Solving-machinery#English): Newton's method, its stopping criteria and budget, and the dense or banded linear system.

Nothing in the code forbids any combination: every trait is independent of the others, so any pairing compiles and runs.

## Pairing the choices

Two numerical-analysis principles, not architectural rules, make some pairings more sensible than others:

- **Explicit integrators are chosen for accuracy, so their spatial partner should match their order.** The overall error is set by the lower of the two orders: pairing first-order Forward Euler with fifth-order WENO spends the spatial scheme's accuracy on a temporal error that already dominates. Higher-order explicit integrators (RK4, DoPri45) reach further across the spatial schemes for that reason.
- **Implicit integrators are chosen for stability, so that reasoning does not apply to them.** Backward Euler, Crank–Nicolson and BDF2 exist to hold a large time step on a stiff problem. Once stability is secured there is no accuracy argument for one spatial scheme over another, so all three pair with any of them, including the adaptive WENO/limiter blend, which is the case (strong transport and a sharp front) where implicit stability is needed most.

![How far each integrator reaches across spatial schemes](solver-reach-3d.svg)

## Where to go next

- [Temporal integration](Temporal-integration#English) — order, stability, stiffness, composition of integrators
- [Explicit solvers](Explicit-solvers#English)
- [Implicit solvers](Implicit-solvers#English)
- [Solving machinery](Solving-machinery#English)
- [Spatial integrators](Spatial-integrators#English)
- [Dispatch abaques](Dispatch-abaques#English) — when the sequential/parallel thresholds of the spatial and implicit computations pay off

---

<a name="French"></a>
# Intégration et solveurs numériques — vue d'ensemble

[🇬🇧 English](#English) | 🇫🇷 Français

Cette page est la porte d'entrée des pages sur les méthodes numériques. Elle explique comment oxiflow transforme une équation aux dérivées partielles en un problème qu'un ordinateur peut faire avancer dans le temps, nomme les trois choix que fait toute simulation en chemin, et renvoie à la page qui traite chacun d'eux.

- [Le sujet : d'une EDP à un système d'EDO](#le-sujet--dune-edp-à-un-système-dedo)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Assortir les choix](#assortir-les-choix)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : d'une EDP à un système d'EDO

Tout problème traité par oxiflow a la forme canonique

```math
\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)
```

où $u(\mathbf{x}, t)$ est un champ défini en tout point de l'espace et à tout instant. Un ordinateur ne peut pas stocker une fonction d'une variable continue : il faut remplacer le champ par un nombre fini de valeurs, en espace et en temps.

oxiflow procède en deux étapes séparées, une approche classique appelée **méthode des lignes** :

1. **L'espace d'abord.** Le champ est représenté par ses valeurs $`u_i(t)`$ en un nombre fini de points (nœuds ou cellules) d'un maillage. Les dérivées spatiales de $\nabla \cdot F$ sont remplacées par des combinaisons de valeurs voisines. Il reste un système d'équations différentielles ordinaires (EDO) en temps seulement, une équation par inconnue : le système *semi-discret*.
2. **Le temps ensuite.** Ce système avance d'un instant au suivant grâce à un intégrateur temporel, exactement comme on intègre n'importe quel système d'EDO.

Le nom vient de l'image : une fois l'espace discrétisé, chaque nœud porte sa propre courbe $`u_i(t)`$, une *ligne* verticale dans le plan espace-temps, et l'intégrateur temporel suit toutes les lignes ensemble.

L'autre voie, discrétiser l'espace et le temps ensemble (éléments finis espace-temps, par exemple), n'est pas utilisée par oxiflow. Séparer les deux étapes permet d'associer n'importe quel schéma spatial à n'importe quel intégrateur temporel : c'est le versant numérique de la séparation QUOI/COMMENT décrite dans [Architecture](Architecture#French).

![Où agissent l'intégrateur et le solveur, entre deux instants](control-volume-two-instants.svg)

## Formulation mathématique

**Semi-discrétisation.** Avec $N$ inconnues rassemblées dans un vecteur $`\mathbf{u}(t) = (u_1, \dots, u_N)^\top`$, le schéma spatial produit une fonction $\mathbf{f}$ telle que

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad f_i(\mathbf{u}, t) = S_i(\mathbf{u}, t) - (\nabla \cdot F)_i(\mathbf{u})
```

où $`(\nabla \cdot F)_i`$ est l'approximation discrète de la divergence du flux en l'inconnue $i$, construite à partir de quelques voisins de $i$ (le *stencil*). Les conditions aux limites ferment les stencils aux bords du domaine : elles fixent ou contraignent les valeurs aux nœuds de bord avant l'évaluation de $\mathbf{f}$. Un nœud dont une condition impose la valeur reste fixe, $`du_i/dt = 0`$.

**Problème de Cauchy.** Avec un état initial $`\mathbf{u}(t_0) = \mathbf{u}_0`$, on obtient un problème à valeur initiale (problème de Cauchy). Un intégrateur temporel remplace $\mathbf{u}(t)$ par une suite $\mathbf{u}^n \approx \mathbf{u}(t^n)$, avec $t^{n+1} = t^n + \Delta t$, calculée pas à pas.

**Pas explicite et pas implicite.** Un pas *explicite* calcule $\mathbf{u}^{n+1}$ directement à partir d'états connus, par exemple Euler explicite :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

$\mathbf{f}$ est une vitesse de variation (unités de $u$ par unité de temps) : le produit $\Delta t \cdot \mathbf{f}$ est donc un accroissement qui a les unités de $u$. Le pas ajoute à $\mathbf{u}^n$ la pente au début du pas multipliée par la durée du pas.

Un pas *implicite* évalue $\mathbf{f}$ en l'état inconnu, par exemple Euler implicite :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

L'inconnue $\mathbf{u}^{n+1}$ apparaît alors des deux côtés. En passant tout du même côté, on obtient l'équation que chaque pas doit résoudre, écrite comme un *résidu* qui doit s'annuler :

```math
\mathbf{R}(\mathbf{u}^{n+1}) = \mathbf{u}^{n+1} - \mathbf{u}^n - \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1}) = \mathbf{0}
```

La difficulté dépend de la forme de $\mathbf{f}$ :

- **$\mathbf{f}$ affine en $\mathbf{u}$** (ordre un : $\mathbf{f}(\mathbf{u}, t) = A \cdot \mathbf{u} + \mathbf{b}(t)$, avec une matrice $A$ constante, comme pour la diffusion linéaire). Le résidu est alors affine lui aussi, une droite en dimension un, et sa racine s'obtient d'un coup par une seule résolution linéaire :

```math
(I - \Delta t \cdot A) \cdot \mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{b}(t^{n+1})
```

- **$\mathbf{f}$ non linéaire** (isothermes d'adsorption, termes de réaction, advection de Burgers…). Le résidu est une courbe, et aucune résolution linéaire unique ne tombe sur sa racine. Le remède le plus simple est la méthode de Newton, qui construit une suite d'estimations $`\mathbf{u}_0, \mathbf{u}_1, \mathbf{u}_2, \dots`$ qui converge vers $\mathbf{u}^{n+1}$ :

1. **Partir** d'un état connu, le précédent : $`\mathbf{u}_0 = \mathbf{u}^n`$.
2. **Linéariser.** Près de l'estimation courante $`\mathbf{u}_k`$, remplacer $\mathbf{f}$ par sa tangente, son développement au premier ordre avec la matrice jacobienne $J = \partial \mathbf{f} / \partial \mathbf{u}$ :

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
\lVert \mathbf{R}(\mathbf{u}_{k+1}) \rVert \le \text{tol}_{abs} + \text{tol}_{rel} \cdot \lVert \mathbf{u}_{k+1} \rVert \quad \Longrightarrow \quad \mathbf{u}^{n+1} = \mathbf{u}_{k+1}
```

   Sinon, la boucle reprend à l'étape 2 depuis la nouvelle estimation, tant que le budget d'itérations le permet ; au-delà, le pas échoue plutôt que de rendre un état inexact.

Chaque correction n'est qu'approchée, parce que la tangente n'est pas la courbe ; mais près de la racine l'erreur est à peu près élevée au carré à chaque itération, et quelques itérations suffisent en général. Le cas affine est le cas particulier où la tangente est la fonction elle-même : la première correction tombe exactement sur $\mathbf{u}^{n+1}$.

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

oxiflow ne demande pas au modèle si $\mathbf{f}$ est affine : il exécute toujours la boucle de Newton, et sur un $\mathbf{f}$ affine la première correction satisfait déjà le critère d'arrêt. Son budget par défaut est d'une seule itération, ce qui suffit pour un $\mathbf{f}$ affine ; un modèle non linéaire demande un budget plus grand, réglé par `with_max_newton_iterations`, faute de quoi le pas s'arrête sur `NewtonNotConverged` au lieu de rendre un état non convergé. [Machinerie de résolution](Solving-machinery#French) détaille la boucle, ses critères d'arrêt et la résolution linéaire.

**Deux sources d'erreur.** La solution calculée s'écarte de la solution exacte d'une erreur spatiale, d'ordre $\Delta x^p$ pour un schéma d'ordre $p$, et d'une erreur temporelle, d'ordre $\Delta t^q$ pour un intégrateur d'ordre $q$. La plus grande des deux domine. La stabilité est une exigence distincte : un pas explicite n'est stable que pour un $\Delta t$ inférieur à une limite fixée par la dynamique la plus rapide de $\mathbf{f}$ (condition de Courant–Friedrichs–Lewy pour le transport, limite en $\Delta x^2$ pour la diffusion), alors que les intégrateurs implicites d'oxiflow sont stables pour tout $\Delta t$ sur les problèmes qui décroissent. [Intégration temporelle](Temporal-integration#French) développe ces deux notions.

## Comment oxiflow l'organise

Chaque terme de la formulation a un propriétaire dans le crate :

| Objet mathématique | oxiflow |
|---|---|
| Maillage, nœuds, $\Delta x$ | `Mesh` (`UniformGrid1D` aujourd'hui), jamais exposé sous forme de `dx`/`nx` dans l'API publique (INV-1) |
| État $\mathbf{u}$ | `ContextValue::ScalarField` (une valeur par nœud) ou `ContextValue::VectorField` (plusieurs composantes par nœud) |
| $`(\nabla \cdot F)_i`$ sous forme de flux | un `FluxDivergenceOperator` (volumes finis, WENO, limiteurs), présenté comme un modèle par `DiscretizedModel` |
| Dérivées utilisées dans un modèle | un `DiscreteOperator` (différences finies), atteint par un `ContextCalculator` comme `FDGradientCalculator` ou `FDLaplacianCalculator` |
| $`S_i`$ et le reste de $\mathbf{f}$ | `PhysicalModel::compute_physics`, qui renvoie $d\mathbf{u}/dt$ ; plusieurs contributions s'additionnent par `CompositeModel` |
| Conditions aux limites | des implémentations de `BoundaryCondition` attachées au `Domain` |
| Intégrateur temporel | un `Solver` (et `SteppableSolver` pour un pas isolé) : explicite, implicite ou composé |
| Newton et systèmes linéaires | internes aux solveurs implicites, réglés par leurs builders |

Le schéma ci-dessous suit une évaluation de $\mathbf{f}$ et un pas de temps à travers ces éléments.

```mermaid
flowchart TD
    A["EDP sous forme canonique\n∂u/∂t + ∇·F = S"] --> B["Discrétisation spatiale\nMesh + schéma spatial"]
    B --> C["Système semi-discret\ndu/dt = f(u, t)"]
    C --> D["Évaluer f en un état u\n1. calculateurs de contexte\n2. conditions aux limites\n3. PhysicalModel::compute_physics\n4. nœuds contraints maintenus fixes"]
    D --> E{"Intégrateur temporel"}
    E -->|explicite| F["u suivant à partir d'états connus\nEuler explicite, RK4, DoPri45"]
    E -->|implicite| G["Système algébrique en u suivant\nEuler implicite, Crank–Nicolson, BDF2"]
    E -->|composé| H["Sous-intégrateurs en séquence\nséparation de Strang"]
    G --> I["Itérations de Newton"]
    I --> J["Résolution linéaire\ndense ou bande"]
    J --> K["u suivant"]
    F --> K
    H --> K
    K --> L["check_finite, sauvegarde, pas suivant"]
```

L'ordre de l'étape D est l'ordre d'exécution contractuel de tous les solveurs : les calculateurs dont dépendent les conditions aux limites s'exécutent d'abord, les conditions sont appliquées à l'état, les autres calculateurs s'exécutent, puis le modèle calcule $d\mathbf{u}/dt$, et les nœuds qu'une condition impose reçoivent une dérivée nulle pour qu'aucun intégrateur ni aucune itération de Newton ne les déplace.

## Comment oxiflow le résout

Une simulation repose sur trois choix indépendants, tous faits côté COMMENT, sans toucher au modèle physique :

```mermaid
flowchart LR
    M["PhysicalModel\n(QUOI)"] --> S1
    S1["1. Schéma spatial\ndifférences finies, volumes finis,\nWENO, limiteurs, mélange adaptatif"] --> S2
    S2["2. Intégrateur temporel\nexplicite, implicite, composé"] --> S3
    S3["3. Si implicite : résolution\nréglages de Newton, système linéaire\ndense ou bande"]
```

1. **Comment discrétiser l'espace** — [Intégrateurs spatiaux](Spatial-integrators#French). Différences finies (premier et second ordre), volumes finis (premier et second ordre), schémas pondérés essentiellement non oscillants d'ordre trois et cinq (WENO3, WENO5), limiteurs de flux, et un mélange adaptatif de WENO et de limiteurs.
2. **Comment avancer dans le temps** — [Intégration temporelle](Temporal-integration#French) pour la théorie commune et la composition, puis [Solveurs explicites](Explicit-solvers#French) (Euler explicite, Runge–Kutta d'ordre quatre RK4, Dormand–Prince adaptatif DoPri45) et [Solveurs implicites](Implicit-solvers#French) (Euler implicite, Crank–Nicolson, formule de différentiation rétrograde d'ordre deux BDF2).
3. **Comment résoudre un pas implicite** — [Machinerie de résolution](Solving-machinery#French) : la méthode de Newton, ses critères d'arrêt et son budget, et le système linéaire dense ou bande.

Rien dans le code n'interdit une combinaison : chaque trait est indépendant des autres, toute association compile et s'exécute.

## Assortir les choix

Deux principes d'analyse numérique, et non des règles d'architecture, rendent certaines associations plus sensées que d'autres :

- **Les intégrateurs explicites se choisissent pour leur précision : leur partenaire spatial doit avoir un ordre comparable.** L'erreur globale est fixée par le plus faible des deux ordres : associer Euler explicite (ordre un) à WENO d'ordre cinq dépense la précision du schéma spatial sur une erreur temporelle qui domine déjà. Les intégrateurs explicites d'ordre élevé (RK4, DoPri45) couvrent davantage de schémas spatiaux pour cette raison.
- **Les intégrateurs implicites se choisissent pour leur stabilité : ce raisonnement ne s'applique pas à eux.** Euler implicite, Crank–Nicolson et BDF2 existent pour tenir un grand pas de temps sur un problème raide. Une fois la stabilité acquise, aucun argument de précision ne fait préférer un schéma spatial à un autre : les trois s'associent à n'importe lequel, y compris au mélange adaptatif WENO/limiteur, qui est justement le cas (transport fort et front raide) où la stabilité implicite compte le plus.

![Portée de chaque intégrateur parmi les schémas spatiaux](solver-reach-3d.svg)

## Pour aller plus loin

- [Intégration temporelle](Temporal-integration#French) — ordre, stabilité, raideur, composition des intégrateurs
- [Solveurs explicites](Explicit-solvers#French)
- [Solveurs implicites](Implicit-solvers#French)
- [Machinerie de résolution](Solving-machinery#French)
- [Intégrateurs spatiaux](Spatial-integrators#French)
- [Abaques de dispatch](Dispatch-abaques#French) — quand les seuils séquentiel/parallèle des calculs spatiaux et implicites deviennent rentables
