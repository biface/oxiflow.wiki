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

**Semi-discretisation.** With $N$ unknowns gathered in a vector $`\mathbf{u}(t) = (u_1, \dots, u_N)^\top`$ (the exponent $\top$, read *transpose*, turns the row in which the list is written into a column: by convention, a vector that a matrix multiplies is a column), the spatial scheme produces a function $\mathbf{f}$ such that

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad f_i(\mathbf{u}, t) = S_i(\mathbf{u}, t) - (\nabla \cdot F)_i(\mathbf{u})
```

where $`(\nabla \cdot F)_i`$ is the discrete approximation of the flux divergence at unknown $i$, built from a few neighbours of $i$ (the *stencil*). Boundary conditions close the stencils at the edges of the domain: they fix or constrain the values at boundary nodes before $\mathbf{f}$ is evaluated. A node whose value a condition imposes is held fixed, $`du_i/dt = 0`$.

**Initial value problem.** Together with an initial state $`\mathbf{u}(t_0) = \mathbf{u}_0`$, this is an initial value problem (a Cauchy problem). A time integrator replaces $\mathbf{u}(t)$ by a sequence $\mathbf{u}^n \approx \mathbf{u}(t^n)$, with $t^{n+1} = t^n + \Delta t$, computed one step at a time.

**Approximating the time derivative.** Over one step, the derivative is replaced by the difference quotient between two successive states:

```math
\frac{d\mathbf{u}}{dt} \approx \frac{\Delta \mathbf{u}}{\Delta t} = \frac{\mathbf{u}^{n+1} - \mathbf{u}^n}{\Delta t}
```

so that the system becomes $`\Delta \mathbf{u} / \Delta t = \mathbf{f}(\mathbf{u}, t)`$. One question remains open: at which state, and at which instant, is $\mathbf{f}$ evaluated over the step? The two simplest answers give the two families of integrators.

**Explicit and implicit steps.** An *explicit* step evaluates $\mathbf{f}$ at the known state $\mathbf{u}^n$ and computes $\mathbf{u}^{n+1}$ directly, for example Forward Euler:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

$\mathbf{f}$ is a rate of change (units of $u$ per unit of time), so the product $\Delta t \cdot \mathbf{f}$ is an increment with the units of $u$: the step adds to $\mathbf{u}^n$ the slope at the start of the step multiplied by the step length.

An *implicit* step evaluates $\mathbf{f}$ at the unknown state $\mathbf{u}^{n+1}$, for example Backward Euler:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

The unknown $\mathbf{u}^{n+1}$ now appears on both sides: each step requires solving a system of $N$ algebraic equations, nonlinear as soon as $\mathbf{f}$ is. Implicit methods pay that price for their stability on stiff problems. [Implicit solvers](Implicit-solvers#English) explains how the step is written as a residual to cancel and solved by Newton's method; [Solving machinery](Solving-machinery#English) details how oxiflow carries out that resolution.

**Accuracy.** The computed solution differs from the exact one by a spatial error, of order $\Delta x^p$ for a scheme of order $p$, and a temporal error, of order $\Delta t^q$ for an integrator of order $q$. The larger of the two dominates.

**Stability.** Accuracy says how large the error of one step is; stability says what happens to errors over many steps. Every step starts from a state that is already slightly wrong (rounding, earlier steps). A method is **stable** if it does not amplify those errors from one step to the next; an unstable method amplifies them a little at every step, and after enough steps they swamp the solution, which ends up oscillating and exploding even though the exact solution is perfectly calm.

The simplest example shows the mechanism. Take a quantity that decays, $u' = -\lambda \cdot u$ with $\lambda > 0$, whose exact solution goes smoothly to zero. One Forward Euler step multiplies the solution by a fixed factor:

```math
u^{n+1} = u^n - \Delta t \cdot \lambda \cdot u^n = (1 - \lambda \cdot \Delta t) \cdot u^n
```

As long as $\lambda \cdot \Delta t < 2$, that factor is smaller than 1 in magnitude and the numerical solution decays like the exact one. Beyond, it is larger than 1: the solution changes sign and grows at every step. The step size is limited by the speed of the decay, whatever the accuracy wanted. One Backward Euler step instead gives

```math
u^{n+1} = u^n - \Delta t \cdot \lambda \cdot u^{n+1} \quad \Longrightarrow \quad u^{n+1} = \frac{u^n}{1 + \lambda \cdot \Delta t}
```

and the factor $`1 / (1 + \lambda \cdot \Delta t)`$ is smaller than 1 for every $\Delta t$: the implicit step is stable whatever the step size. This is, in two lines, the difference between explicit and implicit integrators: an explicit step is stable only below a $\Delta t$ set by the fastest dynamics of $\mathbf{f}$ (the Courant–Friedrichs–Lewy condition for transport, a $\Delta x^2$ limit for diffusion), while the implicit integrators of oxiflow stay stable for any $\Delta t$ on problems that decay. [Temporal integration](Temporal-integration#English) develops both notions — order, stability regions, stiffness.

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
- **Implicit integrators are chosen for stability, so that reasoning does not apply to them.** Backward Euler, Crank–Nicolson and BDF2 exist to hold a large time step on a stiff problem. Once stability is secured there is no accuracy argument for one spatial scheme over another, so all three pair with any of them, including the adaptive WENO/limiter blend, which is the case (strong transport and a sharp front) where implicit stability is needed most. They run above a Courant number of 1 with every flux scheme: the advective limit is checked by the explicit integrators only ([DA-073](https://github.com/biface/oxiflow/issues/229)). The nonlinear schemes (WENO, limiters, the adaptive blend) then need a Newton budget above the default of one iteration with a frozen Jacobian ([DD-044](https://github.com/biface/oxiflow/issues/109)): full Newton and a few more iterations, set on the solver with `with_jacobian_strategy(JacobianStrategy::FullNewton)` and `with_max_newton_iterations` ([Solving machinery](Solving-machinery#when-newton-does-not-converge)).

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

**Semi-discrétisation.** Avec $N$ inconnues rassemblées dans un vecteur $`\mathbf{u}(t) = (u_1, \dots, u_N)^\top`$ (l'exposant $\top$, lu *transposée*, change la ligne dans laquelle la liste est écrite en une colonne : par convention, un vecteur qu'une matrice multiplie est une colonne), le schéma spatial produit une fonction $\mathbf{f}$ telle que

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t), \qquad f_i(\mathbf{u}, t) = S_i(\mathbf{u}, t) - (\nabla \cdot F)_i(\mathbf{u})
```

où $`(\nabla \cdot F)_i`$ est l'approximation discrète de la divergence du flux en l'inconnue $i$, construite à partir de quelques voisins de $i$ (le *stencil*). Les conditions aux limites ferment les stencils aux bords du domaine : elles fixent ou contraignent les valeurs aux nœuds de bord avant l'évaluation de $\mathbf{f}$. Un nœud dont une condition impose la valeur reste fixe, $`du_i/dt = 0`$.

**Problème de Cauchy.** Avec un état initial $`\mathbf{u}(t_0) = \mathbf{u}_0`$, on obtient un problème à valeur initiale (problème de Cauchy). Un intégrateur temporel remplace $\mathbf{u}(t)$ par une suite $\mathbf{u}^n \approx \mathbf{u}(t^n)$, avec $t^{n+1} = t^n + \Delta t$, calculée pas à pas.

**Approcher la dérivée en temps.** Sur un pas, la dérivée est remplacée par le quotient des différences entre deux états successifs :

```math
\frac{d\mathbf{u}}{dt} \approx \frac{\Delta \mathbf{u}}{\Delta t} = \frac{\mathbf{u}^{n+1} - \mathbf{u}^n}{\Delta t}
```

si bien que le système devient $`\Delta \mathbf{u} / \Delta t = \mathbf{f}(\mathbf{u}, t)`$. Une question reste ouverte : en quel état, et à quel instant, évaluer $\mathbf{f}$ sur le pas ? Les deux réponses les plus simples donnent les deux familles d'intégrateurs.

**Pas explicite et pas implicite.** Un pas *explicite* évalue $\mathbf{f}$ en l'état connu $\mathbf{u}^n$ et calcule $\mathbf{u}^{n+1}$ directement, par exemple Euler explicite :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

$\mathbf{f}$ est une vitesse de variation (unités de $u$ par unité de temps) : le produit $\Delta t \cdot \mathbf{f}$ est donc un accroissement qui a les unités de $u$. Le pas ajoute à $\mathbf{u}^n$ la pente au début du pas multipliée par la durée du pas.

Un pas *implicite* évalue $\mathbf{f}$ en l'état inconnu $\mathbf{u}^{n+1}$, par exemple Euler implicite :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^{n+1}, t^{n+1})
```

L'inconnue $\mathbf{u}^{n+1}$ apparaît alors des deux côtés : chaque pas demande de résoudre un système de $N$ équations algébriques, non linéaire dès que $\mathbf{f}$ l'est. Les méthodes implicites paient ce prix pour leur stabilité sur les problèmes raides. [Solveurs implicites](Implicit-solvers#French) explique comment le pas s'écrit comme un résidu à annuler et se résout par la méthode de Newton ; [Machinerie de résolution](Solving-machinery#French) détaille comment oxiflow mène cette résolution.

**Précision.** La solution calculée s'écarte de la solution exacte d'une erreur spatiale, d'ordre $\Delta x^p$ pour un schéma d'ordre $p$, et d'une erreur temporelle, d'ordre $\Delta t^q$ pour un intégrateur d'ordre $q$. La plus grande des deux domine.

**Stabilité.** La précision dit quelle est l'erreur d'un pas ; la stabilité dit ce que deviennent les erreurs au fil des pas. Chaque pas part d'un état déjà légèrement faux (arrondis, pas précédents). Une méthode est **stable** si elle n'amplifie pas ces erreurs d'un pas au suivant ; une méthode instable les amplifie un peu à chaque pas, et au bout d'un nombre suffisant de pas elles submergent la solution, qui finit par osciller et exploser alors que la solution exacte est parfaitement calme.

L'exemple le plus simple montre le mécanisme. Prenons une grandeur qui décroît, $u' = -\lambda \cdot u$ avec $\lambda > 0$, dont la solution exacte tend doucement vers zéro. Un pas d'Euler explicite multiplie la solution par un facteur fixe :

```math
u^{n+1} = u^n - \Delta t \cdot \lambda \cdot u^n = (1 - \lambda \cdot \Delta t) \cdot u^n
```

Tant que $\lambda \cdot \Delta t < 2$, ce facteur est inférieur à 1 en module et la solution numérique décroît comme la solution exacte. Au-delà, il est supérieur à 1 : la solution change de signe et grandit à chaque pas. Le pas est limité par la vitesse de la décroissance, quelle que soit la précision voulue. Un pas d'Euler implicite donne au contraire

```math
u^{n+1} = u^n - \Delta t \cdot \lambda \cdot u^{n+1} \quad \Longrightarrow \quad u^{n+1} = \frac{u^n}{1 + \lambda \cdot \Delta t}
```

et le facteur $`1 / (1 + \lambda \cdot \Delta t)`$ est inférieur à 1 pour tout $\Delta t$ : le pas implicite est stable quel que soit le pas. C'est, en deux lignes, la différence entre intégrateurs explicites et implicites : un pas explicite n'est stable que sous un $\Delta t$ fixé par la dynamique la plus rapide de $\mathbf{f}$ (condition de Courant–Friedrichs–Lewy pour le transport, limite en $\Delta x^2$ pour la diffusion), alors que les intégrateurs implicites d'oxiflow restent stables pour tout $\Delta t$ sur les problèmes qui décroissent. [Intégration temporelle](Temporal-integration#French) développe ces notions — ordre, régions de stabilité, raideur.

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
- **Les intégrateurs implicites se choisissent pour leur stabilité : ce raisonnement ne s'applique pas à eux.** Euler implicite, Crank–Nicolson et BDF2 existent pour tenir un grand pas de temps sur un problème raide. Une fois la stabilité acquise, aucun argument de précision ne fait préférer un schéma spatial à un autre : les trois s'associent à n'importe lequel, y compris au mélange adaptatif WENO/limiteur, qui est justement le cas (transport fort et front raide) où la stabilité implicite compte le plus. Ils fonctionnent au-delà d'un nombre de Courant de 1 avec tous les schémas de flux : la limite advective n'est contrôlée que par les intégrateurs explicites ([DA-073](https://github.com/biface/oxiflow/issues/229)). Les schémas non linéaires (WENO, limiteurs, mélange adaptatif) demandent alors un budget de Newton supérieur au défaut d'une itération à jacobien figé ([DD-044](https://github.com/biface/oxiflow/issues/109)) : Newton complet et quelques itérations de plus, réglés sur le solveur par `with_jacobian_strategy(JacobianStrategy::FullNewton)` et `with_max_newton_iterations` ([Machinerie de résolution](Solving-machinery#quand-newton-ne-converge-pas)).

![Portée de chaque intégrateur parmi les schémas spatiaux](solver-reach-3d.svg)

## Pour aller plus loin

- [Intégration temporelle](Temporal-integration#French) — ordre, stabilité, raideur, composition des intégrateurs
- [Solveurs explicites](Explicit-solvers#French)
- [Solveurs implicites](Implicit-solvers#French)
- [Machinerie de résolution](Solving-machinery#French)
- [Intégrateurs spatiaux](Spatial-integrators#French)
- [Abaques de dispatch](Dispatch-abaques#French) — quand les seuils séquentiel/parallèle des calculs spatiaux et implicites deviennent rentables
