<a name="English"></a>
# Boundary conditions

🇬🇧 English | [🇫🇷 Français](#French)

An equation on a bounded domain says nothing about what happens at its edges; boundary conditions supply that. This page starts with the theory (why a problem needs them, how many, of which kind, and the ways a discrete scheme can impose them), then describes how oxiflow represents, places and applies them.

- [The subject: closing a problem at its edges](#the-subject-closing-a-problem-at-its-edges)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: closing a problem at its edges

### Why a problem needs boundary conditions

Take heat diffusion in a bar, $`\partial u / \partial t = D \cdot \partial^2 u / \partial x^2`$. Any linear profile $u = a + b \cdot x$ is a steady solution, whatever $a$ and $b$: the equation alone cannot tell which one the bar settles into. Fixing the temperature at both ends picks exactly one. A **boundary condition** is that extra information, given on the edge of the domain, which together with the equation and an initial state makes the solution unique.

### How many, and where

The number of conditions follows from the equation, not from the domain:

- **Diffusion** is second order in space: it needs one condition at each end.
- **Pure advection**, $`\partial u / \partial t + v \cdot \partial u / \partial x = 0`$ with $v \gt 0$, is first order: its solution is the initial profile carried at speed $v$, $`u(x, t) = u_0(x - v \cdot t)`$. The value at the inlet must be given; the value at the outlet is already decided by what arrives from inside. Imposing it as well over-determines the problem.
- **Advection–diffusion** is second order again and needs a condition at both ends, but when transport dominates, the outlet condition must not fight the incoming profile. An outlet value that differs from what the flow brings creates a boundary layer of thickness about $D / v$: with $D = 10^{-6}$ m²/s and $v = 10^{-3}$ m/s, a millimetre-thick region where the solution bends sharply to meet a value it would not reach on its own. A zero-gradient condition avoids it, which is why the outlet condition of a chromatography column is of that kind.

## Mathematical formulation

### The four kinds of condition

Writing $\mathbf{n}$ for the outward normal of the boundary and $g$ for given data:

| Kind | Condition | Physical example |
|---|---|---|
| Dirichlet | $u = g$ | a temperature held by a thermostat, a drained boundary at zero excess pressure |
| Neumann | $\nabla u \cdot \mathbf{n} = g$ | a heat flux through a wall; $g = 0$ for an insulated or impermeable wall |
| Robin | $\alpha \cdot u + \beta \cdot \nabla u \cdot \mathbf{n} = g$ | convective exchange with a surrounding fluid, the inlet of a packed column |
| Periodic | $u$ and its flux equal at two opposite edges | a ring, or a cell repeated indefinitely |

Robin includes the other two: $\beta = 0$ gives Dirichlet, $\alpha = 0$ gives Neumann.

### The Danckwerts conditions

The inlet of a packed column (chromatography, fixed-bed reactor, dispersion in a soil) is the standard example of a Robin condition. The flux of solute in the column is advective plus dispersive, $`F = v \cdot u - D \cdot \partial u / \partial x`$; in the feed line just upstream there is no dispersion, and the flux is $`v \cdot u_{feed}`$. Mass is conserved across the inlet section, so the two fluxes are equal (Danckwerts, 1953):

```math
v \cdot u(0, t) - D \cdot \frac{\partial u}{\partial x}(0, t) = v \cdot u_{feed}(t)
```

At the outlet, the solution is not forced to any value; the dispersive flux is taken as zero:

```math
\frac{\partial u}{\partial x}(L, t) = 0
```

The inlet value is therefore not the feed concentration: dispersion carries some solute back upstream, and the inlet node sits slightly below the feed while a front enters.

### Imposing a condition on a discrete scheme

A discrete scheme has to turn each condition into arithmetic on its unknowns. There are four broad ways:

- **Strong imposition on the boundary nodes.** The condition sets the value of the nodes on the boundary, directly (Dirichlet) or from their interior neighbours (a one-sided difference for Neumann or Robin). It is the simplest to write on a structured grid, and it is what oxiflow does.
- **Ghost cells.** The scheme extends the domain by a few fictitious cells whose values are chosen so that the condition holds at the boundary face; the interior stencil then runs unchanged up to the edge. This suits finite volumes and wide stencils, and oxiflow uses it for the face fluxes ([Spatial integrators](Spatial-integrators#closing-the-stencil-at-the-edges)).
- **Elimination.** The boundary values are expressed from the condition and substituted in the equations of the interior nodes; the system then only has interior unknowns. It is exact and compact, but every model then has to know which of its nodes are on the boundary.
- **Weak imposition.** The condition enters an integral (weak) form of the equation: in finite elements a Neumann condition appears naturally as a boundary integral, and a Dirichlet condition is enforced either on the nodes or weakly through a penalty term or Nitsche's method. Weak imposition does not need a neighbour along the normal, which an unstructured mesh does not provide; it belongs with the finite-element milestones (unstructured meshes at v0.11.0 [J11], assembly at v0.12.0 [J12]).

### A constrained node is algebraic

In the method of lines every node $i$ follows a differential equation, $`du_i / dt = f_i(\mathbf{u})`$, and the time integrator advances all of them together. A node whose value a condition fixes is different. Take a bar discretised on five nodes, with node 0 held at 100 °C by a thermostat. Node 0 no longer has an equation of evolution: its value is simply given, $`u_0 = 100`$. An equation that gives a value directly, with no time derivative, is called **algebraic**; a system that mixes differential and algebraic equations is called a *differential-algebraic* system.

The difficulty is practical. The model computes a derivative for every node, node 0 included, and that derivative means nothing there: if the integrator used it, node 0 would drift away from 100 °C during the step. Four treatments keep it in place:

| Treatment | What it does | Price |
|---|---|---|
| Elimination | Node 0 is removed from the unknowns; wherever the equation of node 1 uses $`u_0`$, the value 100 is written instead. Four unknowns remain. | The model has to know which nodes are on the boundary and drop them. |
| Change of unknown (lifting) | A known profile $\hat{u}$ is chosen that already equals 100 at node 0 (for instance 100 everywhere), and the integrator works on the difference $`w = u - \hat{u}`$, which is 0 at node 0 and stays 0. | The equation is rewritten for $w$, with an extra known term coming from $\hat{u}$. |
| Penalty | The derivative of node 0 is replaced by $`(100 - u_0)/\varepsilon`$, which pulls the node back towards 100 within a time of order $\varepsilon$. | The value is only approached, and a small $\varepsilon$ makes the system stiff ([Temporal integration](Temporal-integration#English)). |
| Holding | Node 0 stays in the state, its derivative is set to zero so that it does not move, and the condition writes 100 into it every time the state is evaluated. | The solver has to know which nodes are held. |

oxiflow holds. The model keeps computing every node without knowing where its boundary is, every integrator works unchanged, and for an implicit method the row of node 0 in the Jacobian becomes a row of the identity matrix, so Newton's iterations leave it alone as well.

### Applying a condition: solve it, do not iterate it

A Robin condition such as Danckwerts' links the boundary node to its neighbour, and the way that link is computed matters. Discretised with the one-sided difference between node 0 and node 1, a distance $\Delta x$ apart, the inlet condition reads

```math
v \cdot u_0 - D \cdot \frac{u_1 - u_0}{\Delta x} = v \cdot u_{feed}
```

Write $\kappa = D / (v \cdot \Delta x)$, the ratio of dispersion to advection over one cell. There are two ways to obtain $`u_0`$ from this equation:

- **Rearranging without solving**: $`u_0 = u_{feed} + \kappa \cdot (u_1 - u_0)`$, with the current value of $`u_0`$ on the right. Each evaluation of the state then computes a new $`u_0`$ from the previous one. If the previous one was off by $e$, the new one is off by $-\kappa \cdot e$: the error changes sign and is multiplied by $\kappa$ each time. With $D = 10^{-6}$ m²/s, $v = 10^{-3}$ m/s and $\Delta x = 0.5$ mm, $\kappa = 2$; an error of $10^{-3}$ becomes $-2 \cdot 10^{-3}$, then $4 \cdot 10^{-3}$, and exceeds 1 after ten evaluations.
- **Solving** the equation for $`u_0`$, which is linear in it:

```math
u_0 = \frac{u_{feed} + \kappa \cdot u_1}{1 + \kappa}
```

The second form depends on the neighbour alone, so there is nothing to iterate and nothing to diverge. A check with $`u_{feed} = 1`$, $`u_1 = 0.5`$ and $\kappa = 2$: $`u_0 = 2/3`$, and the left-hand side of the condition gives $v \cdot (2/3 - 2 \cdot (0.5 - 2/3)) = v \cdot (2/3 + 1/3) = v$, the feed flux. oxiflow used the first form until v0.10.0, when it switched to the second ([DD-070](https://github.com/biface/oxiflow/issues/200)).

## How oxiflow organises it

### The `BoundaryCondition` trait

A boundary condition is a type implementing `BoundaryCondition`, a supertrait of `RequiresContext` ([DA-008](https://github.com/biface/oxiflow/issues/8)): like a model, it declares the context variables it needs, such as a feed concentration. A domain holds its conditions as a list, `Domain::with_boundary_conditions`.

| Method | Role |
|---|---|
| `boundary_type()` | the kind of the condition, `BoundaryType::Dirichlet`, `Neumann`, `Robin` or `Periodic`; required |
| `location()` | its physical role, `BoundaryLocation::Inlet`, `Outlet`, `Wall`… ; optional |
| `apply(state, ctx, mesh)` | sets the values of the nodes it constrains |
| `constrained_nodes(mesh)` | the nodes `apply` sets, which the solver then holds |
| `ghost_value(depth, interior, dx, ctx)` | a value outside the domain for `FluxBoundary::GhostCell`; `None` by default |

`BoundaryType` classifies the conditions that exist; it does not create them. The crate provides four conditions:

| Condition | `BoundaryType` | Sets | Through |
|---|---|---|---|
| `Dirichlet` | `Dirichlet` | every node of its region to $g(t)$, constant or a function of time | `apply`, declared nodes |
| `DanckwertsInlet` | `Robin` | each node of its region from its interior neighbour, by the formula above | `apply`, declared nodes |
| `DanckwertsOutlet` | `Neumann` | each node of its region to the value of its interior neighbour (zero gradient, first order) | `apply`, declared nodes |
| `InjectionInlet` | `Dirichlet` | nothing in the state; supplies the inlet concentration of a `TemporalInjection` profile as a ghost value | `ghost_value` |

There is no generic Neumann condition (a prescribed flux) nor a generic Robin condition (a convective exchange); a model that needs one writes it by implementing the trait, as the two Danckwerts conditions do. A periodic domain is not a condition either: it is a property of the flux scheme, `FluxBoundary::Periodic`.

### Regions rather than node indices

**The problem.** Until v0.10.0 the Danckwerts conditions assumed the inlet at node 0, the outlet at node $n - 1$, and their neighbours at nodes 1 and $n - 2$; to protect that assumption, they refused any mesh that was not 1D. That contradicted an invariant of oxiflow, INV-1: no public interface uses a raw node index as a spatial reference, everything spatial goes through `Mesh`. It also had no future. The same need was coming from several directions at once: the faces of nD structured grids ([DD-051](https://github.com/biface/oxiflow/issues/152)), the tagged boundaries of unstructured meshes read from Gmsh ([DD-050](https://github.com/biface/oxiflow/issues/151)), a public Dirichlet condition, and the reference examples. A condition had to be able to say *where* it acts without saying *which indices*.

**The options considered** ([DA-071](https://github.com/biface/oxiflow/issues/203)):

| Option | Advantage | Why it was not kept |
|---|---|---|
| A type for the two ends of a 1D mesh, defined in `boundary` | smallest change | the boundary module would define geometry; based on indices, against INV-1; a second mechanism needed as soon as nD faces arrive |
| Designate a boundary node by its coordinate | no new type | needs a tolerance; a coordinate does not describe an nD face |
| A `Face` type used directly in the signatures | simpler today | adding the tagged boundaries of unstructured meshes would break every signature |
| **Regions as a service of the mesh** | one mechanism for every mesh; geometry stays in `mesh` | the chosen option |

**The choice.** A condition names a `BoundaryRegion`, and the mesh, which alone knows its geometry, resolves it. Today the region is `BoundaryRegion::Face { axis, side }`, with `FaceSide::Lower` or `Upper`. The type is non-exhaustive, so the tagged groups of unstructured meshes will be a new variant rather than a change of signature. The mesh answers two questions:

- `boundary_nodes(region)`: the nodes of the region, all a Dirichlet condition needs;
- `boundary_neighbours(region)`: each node with its first interior neighbour along the normal and their distance (`BoundaryNode`), what a one-sided difference such as Danckwerts' needs.

`Face` is already general for structured grids of any dimension. On a 1D grid of $n$ nodes, the lower face of axis 0 is node 0, with neighbour 1. On a 2D grid of 4 by 3 nodes, the same lower face of axis 0 is the column of three nodes at $x = 0$, each with its neighbour at the next $x$. A Danckwerts condition sets every node of its region from that node's own neighbour, so its code is the same on both grids; only the mesh's answer changes.

The default implementation of `Mesh` covers the two faces of a 1D mesh whose nodes are ordered along the axis, the assumption Danckwerts used to make, now written once, in `mesh`. Any other region is refused with `PreconditionFailed` until the mesh concerned implements it. On every existing 1D mesh, the conditions set the same nodes from the same neighbours as before: the results are identical bit for bit. The price of the choice is that `boundary_neighbours` has no meaning on an unstructured mesh, whose nodes have no neighbour along a normal; a Robin condition will be imposed weakly there.

## How oxiflow solves it

### Order within one evaluation

Every evaluation of $d\mathbf{u}/dt$ follows the same order ([DD-070](https://github.com/biface/oxiflow/issues/200)):

1. the calculators that provide the variables the conditions require (the feed concentration, the time);
2. the conditions, applied in the order they were declared, to the state;
3. the other calculators, which therefore see the constrained state (a gradient, a Laplacian);
4. `compute_physics`;
5. the derivative set to zero at every node a condition declares.

The variables of step 1 are computed on the state before the conditions are applied, so a condition should only require variables that do not depend on the state.

```mermaid
flowchart TD
    S["state u at time t"] --> C1["calculators required by the conditions\nfeed, time"]
    C1 --> BC["boundary conditions\napply, in declaration order"]
    BC --> C2["other calculators\nsee the constrained state"]
    C2 --> P["compute_physics"]
    P --> H["derivative set to zero\nat the declared nodes"]
    H --> D["du/dt"]
```

A multi-stage method runs this sequence at each stage, on the stage's own state, so the conditions hold at every stage. An implicit method runs it for each residual and for each column of the finite-difference Jacobian; the held nodes give identity rows, and Newton leaves them where the condition puts them.

### Before and after a step

The solver drivers also apply every condition to the initial state, and to the state at the end of each step, at the exact time of the saved state. A held node does not move during a step, so without that last application a time-dependent value $g(t)$ would stay at its value at the start of the step. Every saved state therefore satisfies the conditions, including a value that depends on time or on a neighbouring node.

```mermaid
flowchart LR
    I["initial state"] --> A0["conditions applied at t0"]
    A0 --> ST["step from t to t + Δt\nconditions applied at each evaluation"]
    ST --> A1["conditions applied at t + Δt"]
    A1 --> SV["state saved"]
    SV --> ST
```

A condition that sets nodes without declaring them still works, but its nodes move within the step: the error estimate of an adaptive method and the residual of a Newton iteration then include that movement. The four conditions of the crate that set nodes all declare them.

### The two ways of closing a boundary

A condition reaches the scheme either through the state or through the face fluxes:

- **Through `apply`**, on the nodes of a `ScalarField` state. This is how `Dirichlet` and the Danckwerts conditions act. The finite-difference calculators then see the constrained values, and the boundary node itself is held.
- **Through `ghost_value`**, for a flux scheme built with `FluxBoundary::GhostCell` ([DD-042](https://github.com/biface/oxiflow/issues/100)). The condition supplies the values beyond the edge that the face-flux stencil needs, layer by layer; the boundary node itself keeps evolving through the transport equation. `InjectionInlet` works this way: its `apply` does nothing, and its ghost value is the inlet concentration of a `TemporalInjection` profile at the current time (`Rectangle`, `Gaussian`, `Trapezoid`, `SustainedStep`, `ExponentialDecay`). A condition without a ghost value under `GhostCell` makes the scheme fail with `PreconditionFailed`.

A Dirac injection, a finite amount of solute entering in no time, has no profile: an infinite concentration over zero time cannot be evaluated at the boundary. oxiflow treats it as an initial condition instead, with all the injected amount already in the first cell at $t = 0$ (`dirac_initial_state`).

**Vector fields.** `apply` receives a single field: a domain whose state is a `VectorField` and that has conditions attached fails with `TypeMismatch` at the first evaluation. Such a domain closes its boundaries at the operator level, through ghost values, as the multi-species chromatography and multi-field lahar examples do. Conditions applied component by component belong to the finite-element path ([DA-049](https://github.com/biface/oxiflow/issues/150), v0.11.0 [J11]).

### Building conditions from configuration

`BoundaryConditionSpec` describes the four conditions as data, and `TimeFunctionSpec` the value of a Dirichlet condition: `Constant`, `Profile` (a `TemporalInjection`) or `Tabulated` (time–value pairs, interpolated between them and held at the end values outside their range, at least two points with strictly ascending times, checked when the domain is built). The Danckwerts conditions read their own fields, with the region defaulting to the inlet or outlet end. With the `serde` feature, the conditions of a domain read from its configuration ([#108](https://github.com/biface/oxiflow/issues/108)):

```yaml
boundary_conditions:
  - DanckwertsInlet: { dispersion: 1.0e-6, velocity: 1.0e-3, feed_variable: { External: { name: feed } } }
  - DanckwertsOutlet: {}
```

```yaml
boundary_conditions:
  - Dirichlet: { region: { Face: { axis: 0, side: Lower } }, value: { Constant: 1.0 } }
  - Dirichlet: { region: { Face: { axis: 0, side: Upper } }, value: { Constant: 0.0 } }
```

### Errors

| Situation | Error |
|---|---|
| region the mesh does not define (another axis, a mesh that is not 1D, nodes out of order) | `PreconditionFailed` |
| Danckwerts condition with $1 + \kappa = 0$ | `PreconditionFailed` |
| declared node outside the state | `PreconditionFailed`, at the first evaluation |
| conditions attached to a `VectorField` state | `TypeMismatch`, at the first evaluation |
| condition without `ghost_value` under `FluxBoundary::GhostCell` | `PreconditionFailed`, from the flux scheme |
| tabulated value with fewer than two points or times not ascending | `ExternalData`, when the domain is built |

## Limits

- **Declaration order.** Conditions apply in the order they were declared. Two conditions that set distinct nodes and read none of each other's do not depend on it; two that share nodes do. `priority()` and `depends_on()` exist on the trait but are not used for boundary conditions.
- **Scalar fields only** for `apply`, as above.
- **First-order outlet.** `DanckwertsOutlet` copies the interior neighbour, a first-order zero gradient.
- **No generic Neumann or Robin condition**, as above.
- **Strong imposition only.** Weak imposition comes with the finite-element milestones.

## Where to go next

- [Spatial integrators](Spatial-integrators#English) — `FluxBoundary` and the closure of the face fluxes
- [Implicit solvers](Implicit-solvers#English) — the residual and the Jacobian on which held nodes act
- [Architecture](Architecture#English) — `Domain` and the WHAT/HOW separation

---

<a name="French"></a>
# Conditions aux limites

[🇬🇧 English](#English) | 🇫🇷 Français

Une équation posée sur un domaine borné ne dit rien de ce qui se passe à ses bords ; les conditions aux limites l'apportent. Cette page commence par la théorie (pourquoi un problème en a besoin, combien, de quelle nature, et comment un schéma discret peut les imposer), puis décrit comment oxiflow les représente, les situe et les applique.

- [Le sujet : fermer un problème à ses bords](#le-sujet--fermer-un-problème-à-ses-bords)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : fermer un problème à ses bords

### Pourquoi un problème a besoin de conditions aux limites

Prenons la diffusion de la chaleur dans une barre, $`\partial u / \partial t = D \cdot \partial^2 u / \partial x^2`$. Tout profil linéaire $u = a + b \cdot x$ est une solution stationnaire, quels que soient $a$ et $b$ : l'équation seule ne dit pas vers lequel la barre tend. Fixer la température aux deux extrémités en choisit un seul. Une **condition aux limites** est cette information supplémentaire, donnée au bord du domaine, qui avec l'équation et un état initial rend la solution unique.

### Combien, et où

Le nombre de conditions découle de l'équation, pas du domaine :

- **La diffusion** est d'ordre 2 en espace : il faut une condition à chaque extrémité.
- **L'advection pure**, $`\partial u / \partial t + v \cdot \partial u / \partial x = 0`$ avec $v \gt 0$, est d'ordre 1 : sa solution est le profil initial transporté à la vitesse $v$, $`u(x, t) = u_0(x - v \cdot t)`$. La valeur à l'entrée doit être donnée ; celle de la sortie est déjà décidée par ce qui arrive de l'intérieur. L'imposer en plus surdétermine le problème.
- **L'advection–diffusion** est de nouveau d'ordre 2 et demande une condition aux deux extrémités ; mais quand le transport domine, la condition de sortie ne doit pas contrarier le profil qui arrive. Une valeur de sortie différente de ce qu'apporte l'écoulement crée une couche limite d'épaisseur voisine de $D / v$ : avec $D = 10^{-6}$ m²/s et $v = 10^{-3}$ m/s, une zone d'un millimètre où la solution se courbe brutalement pour rejoindre une valeur qu'elle n'atteindrait pas d'elle-même. Une condition de gradient nul l'évite ; c'est pourquoi la condition de sortie d'une colonne de chromatographie est de ce type.

## Formulation mathématique

### Les quatre types de condition

En notant $\mathbf{n}$ la normale sortante du bord et $g$ une donnée :

| Type | Condition | Exemple physique |
|---|---|---|
| Dirichlet | $u = g$ | une température tenue par un thermostat, un bord drainé à surpression nulle |
| Neumann | $\nabla u \cdot \mathbf{n} = g$ | un flux de chaleur à travers une paroi ; $g = 0$ pour une paroi isolée ou imperméable |
| Robin | $\alpha \cdot u + \beta \cdot \nabla u \cdot \mathbf{n} = g$ | un échange convectif avec un fluide extérieur, l'entrée d'une colonne garnie |
| Périodique | $u$ et son flux égaux sur deux bords opposés | un anneau, ou une cellule répétée indéfiniment |

Robin contient les deux autres : $\beta = 0$ donne Dirichlet, $\alpha = 0$ donne Neumann.

### Les conditions de Danckwerts

L'entrée d'une colonne garnie (chromatographie, réacteur à lit fixe, dispersion dans un sol) est l'exemple type d'une condition de Robin. Le flux de soluté dans la colonne est advectif plus dispersif, $`F = v \cdot u - D \cdot \partial u / \partial x`$ ; dans la ligne d'alimentation juste en amont, il n'y a pas de dispersion et le flux vaut $`v \cdot u_{feed}`$. La masse se conserve à travers la section d'entrée, donc les deux flux sont égaux (Danckwerts, 1953) :

```math
v \cdot u(0, t) - D \cdot \frac{\partial u}{\partial x}(0, t) = v \cdot u_{feed}(t)
```

À la sortie, la solution n'est forcée vers aucune valeur ; on prend le flux dispersif nul :

```math
\frac{\partial u}{\partial x}(L, t) = 0
```

La valeur d'entrée n'est donc pas la concentration d'alimentation : la dispersion renvoie un peu de soluté vers l'amont, et le nœud d'entrée reste légèrement sous l'alimentation pendant qu'un front entre.

### Imposer une condition à un schéma discret

Un schéma discret doit traduire chaque condition en opérations sur ses inconnues. Il existe quatre grandes façons de le faire :

- **Imposition forte sur les nœuds de bord.** La condition fixe la valeur des nœuds du bord, directement (Dirichlet) ou à partir de leurs voisins intérieurs (une différence décentrée pour Neumann ou Robin). C'est la plus simple à écrire sur une grille structurée, et c'est ce que fait oxiflow.
- **Cellules fantômes.** Le schéma prolonge le domaine de quelques cellules fictives dont les valeurs sont choisies pour que la condition soit vérifiée à la face du bord ; le stencil intérieur s'applique alors tel quel jusqu'au bord. Cela convient aux volumes finis et aux stencils larges, et oxiflow l'utilise pour les flux aux faces ([Intégrateurs spatiaux](Spatial-integrators#fermer-le-stencil-aux-bords)).
- **Élimination.** Les valeurs de bord sont exprimées à partir de la condition et substituées dans les équations des nœuds intérieurs ; le système ne compte plus que des inconnues intérieures. C'est exact et compact, mais chaque modèle doit alors savoir lesquels de ses nœuds sont au bord.
- **Imposition faible.** La condition entre dans une forme intégrale (faible) de l'équation : en éléments finis, une condition de Neumann apparaît naturellement comme une intégrale de bord, et une condition de Dirichlet s'impose soit sur les nœuds, soit faiblement par un terme de pénalisation ou par la méthode de Nitsche. L'imposition faible n'a pas besoin d'un voisin le long de la normale, que ne fournit pas un maillage non structuré ; elle relève des jalons éléments finis (maillages non structurés en v0.11.0 [J11], assemblage en v0.12.0 [J12]).

### Un nœud contraint est algébrique

Dans la méthode des lignes, chaque nœud $i$ suit une équation différentielle, $`du_i / dt = f_i(\mathbf{u})`$, et l'intégrateur temporel les fait tous avancer ensemble. Un nœud dont une condition fixe la valeur est différent. Prenons une barre discrétisée sur cinq nœuds, le nœud 0 étant tenu à 100 °C par un thermostat. Le nœud 0 n'a plus d'équation d'évolution : sa valeur est simplement donnée, $`u_0 = 100`$. Une équation qui donne directement une valeur, sans dérivée en temps, est dite **algébrique** ; un système qui mêle équations différentielles et équations algébriques est dit *algébro-différentiel*.

La difficulté est pratique. Le modèle calcule une dérivée pour chaque nœud, nœud 0 compris, et cette dérivée n'a là aucun sens : si l'intégrateur l'utilisait, le nœud 0 s'éloignerait de 100 °C pendant le pas. Quatre traitements le maintiennent en place :

| Traitement | Ce qu'il fait | Prix |
|---|---|---|
| Élimination | Le nœud 0 est retiré des inconnues ; partout où l'équation du nœud 1 utilise $`u_0`$, on écrit la valeur 100. Il reste quatre inconnues. | Le modèle doit savoir quels nœuds sont au bord et les retirer. |
| Changement d'inconnue (relèvement) | On choisit un profil connu $\hat{u}$ qui vaut déjà 100 au nœud 0 (par exemple 100 partout), et l'intégrateur travaille sur l'écart $`w = u - \hat{u}`$, qui vaut 0 au nœud 0 et y reste. | L'équation est réécrite pour $w$, avec un terme connu supplémentaire venant de $\hat{u}$. |
| Pénalisation | La dérivée du nœud 0 est remplacée par $`(100 - u_0)/\varepsilon`$, qui ramène le nœud vers 100 en un temps de l'ordre de $\varepsilon$. | La valeur n'est qu'approchée, et un petit $\varepsilon$ rend le système raide ([Intégration temporelle](Temporal-integration#French)). |
| Maintien | Le nœud 0 reste dans l'état, sa dérivée est mise à zéro pour qu'il ne bouge pas, et la condition y écrit 100 à chaque évaluation de l'état. | Le solveur doit savoir quels nœuds sont tenus. |

oxiflow maintient. Le modèle continue de calculer tous les nœuds sans savoir où est son bord, chaque intégrateur fonctionne sans changement, et pour une méthode implicite la ligne du nœud 0 dans le jacobien devient une ligne de la matrice identité : les itérations de Newton le laissent donc aussi en place.

### Appliquer une condition : la résoudre, pas l'itérer

Une condition de Robin comme celle de Danckwerts lie le nœud de bord à son voisin, et la façon de calculer ce lien compte. Discrétisée par la différence décentrée entre le nœud 0 et le nœud 1, distants de $\Delta x$, la condition d'entrée s'écrit

```math
v \cdot u_0 - D \cdot \frac{u_1 - u_0}{\Delta x} = v \cdot u_{feed}
```

Notons $\kappa = D / (v \cdot \Delta x)$, le rapport de la dispersion à l'advection sur une cellule. Il y a deux façons d'obtenir $`u_0`$ de cette équation :

- **La réarranger sans la résoudre** : $`u_0 = u_{feed} + \kappa \cdot (u_1 - u_0)`$, avec à droite la valeur courante de $`u_0`$. Chaque évaluation de l'état calcule alors un nouveau $`u_0`$ à partir du précédent. Si le précédent était faux de $e$, le nouveau l'est de $-\kappa \cdot e$ : l'erreur change de signe et est multipliée par $\kappa$ à chaque fois. Avec $D = 10^{-6}$ m²/s, $v = 10^{-3}$ m/s et $\Delta x = 0{,}5$ mm, $\kappa = 2$ ; une erreur de $10^{-3}$ devient $-2 \cdot 10^{-3}$, puis $4 \cdot 10^{-3}$, et dépasse 1 après dix évaluations.
- **La résoudre** en $`u_0`$, puisqu'elle est linéaire en cette inconnue :

```math
u_0 = \frac{u_{feed} + \kappa \cdot u_1}{1 + \kappa}
```

La seconde forme ne dépend que du voisin : il n'y a rien à itérer, donc rien qui puisse diverger. Vérification avec $`u_{feed} = 1`$, $`u_1 = 0{,}5`$ et $\kappa = 2$ : $`u_0 = 2/3`$, et le membre de gauche de la condition donne $v \cdot (2/3 - 2 \cdot (0{,}5 - 2/3)) = v \cdot (2/3 + 1/3) = v$, le flux d'alimentation. oxiflow a utilisé la première forme jusqu'à v0.10.0, où il est passé à la seconde ([DD-070](https://github.com/biface/oxiflow/issues/200)).

## Comment oxiflow l'organise

### Le trait `BoundaryCondition`

Une condition aux limites est un type qui implémente `BoundaryCondition`, supertrait de `RequiresContext` ([DA-008](https://github.com/biface/oxiflow/issues/8)) : comme un modèle, elle déclare les variables de contexte dont elle a besoin, par exemple une concentration d'alimentation. Un domaine tient ses conditions dans une liste, `Domain::with_boundary_conditions`.

| Méthode | Rôle |
|---|---|
| `boundary_type()` | le type de la condition, `BoundaryType::Dirichlet`, `Neumann`, `Robin` ou `Periodic` ; obligatoire |
| `location()` | son rôle physique, `BoundaryLocation::Inlet`, `Outlet`, `Wall`… ; facultatif |
| `apply(state, ctx, mesh)` | fixe la valeur des nœuds qu'elle contraint |
| `constrained_nodes(mesh)` | les nœuds que fixe `apply`, que le solveur tient ensuite |
| `ghost_value(depth, interior, dx, ctx)` | une valeur hors du domaine pour `FluxBoundary::GhostCell` ; `None` par défaut |

`BoundaryType` classe les conditions qui existent ; il ne les crée pas. Le crate fournit quatre conditions :

| Condition | `BoundaryType` | Fixe | Par |
|---|---|---|---|
| `Dirichlet` | `Dirichlet` | chaque nœud de sa région à $g(t)$, constante ou fonction du temps | `apply`, nœuds déclarés |
| `DanckwertsInlet` | `Robin` | chaque nœud de sa région à partir de son voisin intérieur, par la formule ci-dessus | `apply`, nœuds déclarés |
| `DanckwertsOutlet` | `Neumann` | chaque nœud de sa région à la valeur de son voisin intérieur (gradient nul, ordre 1) | `apply`, nœuds déclarés |
| `InjectionInlet` | `Dirichlet` | rien dans l'état ; fournit la concentration d'entrée d'un profil `TemporalInjection` comme valeur fantôme | `ghost_value` |

Il n'existe pas de condition de Neumann générique (un flux imposé) ni de condition de Robin générique (un échange convectif) ; un modèle qui en a besoin l'écrit en implémentant le trait, comme le font les deux conditions de Danckwerts. Un domaine périodique n'est pas non plus une condition : c'est une propriété du schéma de flux, `FluxBoundary::Periodic`.

### Des régions plutôt que des indices de nœuds

**Le problème.** Jusqu'à v0.10.0, les conditions de Danckwerts supposaient l'entrée au nœud 0, la sortie au nœud $n - 1$, et leurs voisins aux nœuds 1 et $n - 2$ ; pour protéger cette hypothèse, elles refusaient tout maillage non 1D. Cela contredisait un invariant d'oxiflow, INV-1 : aucune interface publique n'utilise un indice de nœud brut comme référence spatiale, tout ce qui est spatial passe par `Mesh`. Et cela n'avait pas d'avenir. Le même besoin arrivait de plusieurs côtés à la fois : les faces des grilles structurées nD ([DD-051](https://github.com/biface/oxiflow/issues/152)), les frontières étiquetées des maillages non structurés lus depuis Gmsh ([DD-050](https://github.com/biface/oxiflow/issues/151)), une condition de Dirichlet publique, et les exemples de référence. Une condition devait pouvoir dire *où* elle agit sans dire *quels indices*.

**Les options étudiées** ([DA-071](https://github.com/biface/oxiflow/issues/203)) :

| Option | Avantage | Pourquoi elle n'a pas été retenue |
|---|---|---|
| Un type pour les deux bouts d'un maillage 1D, défini dans `boundary` | le plus petit changement | le module des conditions définirait la géométrie ; fondé sur des indices, contre INV-1 ; un second mécanisme dès l'arrivée des faces nD |
| Désigner un nœud de bord par sa coordonnée | aucun type nouveau | demande une tolérance ; une coordonnée ne décrit pas une face nD |
| Un type `Face` utilisé directement dans les signatures | plus simple aujourd'hui | ajouter les frontières étiquetées du non structuré casserait toutes les signatures |
| **Des régions, service du maillage** | un seul mécanisme pour tous les maillages ; la géométrie reste dans `mesh` | l'option retenue |

**Le choix.** Une condition nomme une `BoundaryRegion`, et le maillage, qui seul connaît sa géométrie, la résout. Aujourd'hui la région est `BoundaryRegion::Face { axis, side }`, avec `FaceSide::Lower` ou `Upper`. Le type est non exhaustif : les groupes étiquetés des maillages non structurés seront une nouvelle variante plutôt qu'un changement de signature. Le maillage répond à deux questions :

- `boundary_nodes(region)` : les nœuds de la région, tout ce dont a besoin une condition de Dirichlet ;
- `boundary_neighbours(region)` : chaque nœud avec son premier voisin intérieur le long de la normale et leur distance (`BoundaryNode`), ce dont a besoin une différence décentrée comme celle de Danckwerts.

`Face` est déjà général pour les grilles structurées de toute dimension. Sur une grille 1D de $n$ nœuds, la face inférieure de l'axe 0 est le nœud 0, de voisin 1. Sur une grille 2D de 4 nœuds sur 3, la même face inférieure de l'axe 0 est la colonne des trois nœuds en $x = 0$, chacun avec son voisin au $x$ suivant. Une condition de Danckwerts fixe chaque nœud de sa région à partir du voisin de ce nœud ; son code est donc le même sur les deux grilles, seule la réponse du maillage change.

L'implémentation par défaut de `Mesh` couvre les deux faces d'un maillage 1D dont les nœuds sont ordonnés selon l'axe, l'hypothèse que faisait Danckwerts, désormais écrite une seule fois, dans `mesh`. Toute autre région est refusée avec `PreconditionFailed` tant que le maillage concerné ne l'implémente pas. Sur tous les maillages 1D existants, les conditions fixent les mêmes nœuds à partir des mêmes voisins qu'avant : les résultats sont identiques bit à bit. Le prix de ce choix est que `boundary_neighbours` n'a pas de sens sur un maillage non structuré, dont les nœuds n'ont pas de voisin le long d'une normale ; une condition de Robin y sera imposée sous forme faible.

## Comment oxiflow le résout

### L'ordre au sein d'une évaluation

Chaque évaluation de $d\mathbf{u}/dt$ suit le même ordre ([DD-070](https://github.com/biface/oxiflow/issues/200)) :

1. les calculateurs qui fournissent les variables requises par les conditions (la concentration d'alimentation, le temps) ;
2. les conditions, appliquées à l'état dans l'ordre de leur déclaration ;
3. les autres calculateurs, qui voient donc l'état contraint (un gradient, un laplacien) ;
4. `compute_physics` ;
5. la dérivée mise à zéro à chaque nœud déclaré par une condition.

Les variables de l'étape 1 sont calculées sur l'état avant l'application des conditions ; une condition ne devrait donc requérir que des variables qui ne dépendent pas de l'état.

```mermaid
flowchart TD
    S["état u au temps t"] --> C1["calculateurs requis par les conditions\nalimentation, temps"]
    C1 --> BC["conditions aux limites\napply, dans l'ordre de déclaration"]
    BC --> C2["autres calculateurs\nvoient l'état contraint"]
    C2 --> P["compute_physics"]
    P --> H["dérivée mise à zéro\naux nœuds déclarés"]
    H --> D["du/dt"]
```

Une méthode à plusieurs étages exécute cette séquence à chaque étage, sur l'état propre de l'étage ; les conditions sont donc vérifiées à chaque étage. Une méthode implicite l'exécute pour chaque résidu et pour chaque colonne du jacobien par différences finies ; les nœuds tenus donnent des lignes de l'identité, et Newton les laisse là où la condition les place.

### Avant et après un pas

Les pilotes du solveur appliquent aussi chaque condition à l'état initial, et à l'état de fin de chaque pas, au temps exact de l'état sauvegardé. Un nœud tenu ne bouge pas pendant un pas ; sans cette dernière application, une valeur dépendant du temps $g(t)$ resterait à sa valeur du début du pas. Chaque état sauvegardé vérifie donc les conditions, y compris une valeur qui dépend du temps ou d'un nœud voisin.

```mermaid
flowchart LR
    I["état initial"] --> A0["conditions appliquées à t0"]
    A0 --> ST["pas de t à t + Δt\nconditions appliquées à chaque évaluation"]
    ST --> A1["conditions appliquées à t + Δt"]
    A1 --> SV["état sauvegardé"]
    SV --> ST
```

Une condition qui fixe des nœuds sans les déclarer fonctionne encore, mais ses nœuds bougent pendant le pas : l'estimation d'erreur d'une méthode adaptative et le résidu d'une itération de Newton incluent alors ce mouvement. Les conditions du crate qui fixent des nœuds les déclarent toutes.

### Les deux façons de fermer un bord

Une condition atteint le schéma soit par l'état, soit par les flux aux faces :

- **Par `apply`**, sur les nœuds d'un état `ScalarField`. C'est ainsi qu'agissent `Dirichlet` et les conditions de Danckwerts. Les calculateurs de différences finies voient alors les valeurs contraintes, et le nœud de bord lui-même est tenu.
- **Par `ghost_value`**, pour un schéma de flux construit avec `FluxBoundary::GhostCell` ([DD-042](https://github.com/biface/oxiflow/issues/100)). La condition fournit, couche par couche, les valeurs au-delà du bord dont a besoin le stencil des flux aux faces ; le nœud de bord continue d'évoluer selon l'équation de transport. `InjectionInlet` fonctionne ainsi : son `apply` ne fait rien, et sa valeur fantôme est la concentration d'entrée d'un profil `TemporalInjection` au temps courant (`Rectangle`, `Gaussian`, `Trapezoid`, `SustainedStep`, `ExponentialDecay`). Sous `GhostCell`, une condition sans valeur fantôme fait échouer le schéma avec `PreconditionFailed`.

Une injection de Dirac, une quantité finie de soluté entrant en un temps nul, n'a pas de profil : une concentration infinie sur une durée nulle ne s'évalue pas au bord. oxiflow la traite plutôt comme une condition initiale, toute la quantité injectée se trouvant déjà dans la première cellule à $t = 0$ (`dirac_initial_state`).

**Champs vectoriels.** `apply` reçoit un seul champ : un domaine dont l'état est un `VectorField` et qui porte des conditions échoue avec `TypeMismatch` à la première évaluation. Un tel domaine ferme ses bords au niveau de l'opérateur, par des valeurs fantômes, comme le font les exemples de chromatographie multi-espèces et de lahar multi-champs. Les conditions appliquées composante par composante relèvent de la voie éléments finis ([DA-049](https://github.com/biface/oxiflow/issues/150), v0.11.0 [J11]).

### Construire les conditions par configuration

`BoundaryConditionSpec` décrit les quatre conditions comme des données, et `TimeFunctionSpec` la valeur d'une condition de Dirichlet : `Constant`, `Profile` (un `TemporalInjection`) ou `Tabulated` (des couples temps–valeur, interpolés entre eux et prolongés par les valeurs extrêmes hors de leur plage, au moins deux points à temps strictement croissants, vérifiés à la construction du domaine). Les conditions de Danckwerts lisent leurs propres champs, la région ayant pour défaut l'extrémité d'entrée ou de sortie. Avec la feature `serde`, les conditions d'un domaine se lisent dans sa configuration ([#108](https://github.com/biface/oxiflow/issues/108)) :

```yaml
boundary_conditions:
  - DanckwertsInlet: { dispersion: 1.0e-6, velocity: 1.0e-3, feed_variable: { External: { name: feed } } }
  - DanckwertsOutlet: {}
```

```yaml
boundary_conditions:
  - Dirichlet: { region: { Face: { axis: 0, side: Lower } }, value: { Constant: 1.0 } }
  - Dirichlet: { region: { Face: { axis: 0, side: Upper } }, value: { Constant: 0.0 } }
```

### Erreurs

| Situation | Erreur |
|---|---|
| région que le maillage ne définit pas (autre axe, maillage non 1D, nœuds hors d'ordre) | `PreconditionFailed` |
| condition de Danckwerts avec $1 + \kappa = 0$ | `PreconditionFailed` |
| nœud déclaré hors de l'état | `PreconditionFailed`, à la première évaluation |
| conditions attachées à un état `VectorField` | `TypeMismatch`, à la première évaluation |
| condition sans `ghost_value` sous `FluxBoundary::GhostCell` | `PreconditionFailed`, du schéma de flux |
| valeur tabulée de moins de deux points ou à temps non croissants | `ExternalData`, à la construction du domaine |

## Limites

- **Ordre de déclaration.** Les conditions s'appliquent dans l'ordre où elles ont été déclarées. Deux conditions qui fixent des nœuds distincts et ne lisent aucun nœud de l'autre n'en dépendent pas ; deux conditions qui partagent des nœuds en dépendent. `priority()` et `depends_on()` existent sur le trait mais ne servent pas pour les conditions aux limites.
- **Champs scalaires seulement** pour `apply`, comme ci-dessus.
- **Sortie d'ordre 1.** `DanckwertsOutlet` recopie le voisin intérieur, un gradient nul d'ordre 1.
- **Pas de condition de Neumann ni de Robin générique**, comme ci-dessus.
- **Imposition forte seulement.** L'imposition faible arrive avec les jalons éléments finis.

## Pour aller plus loin

- [Intégrateurs spatiaux](Spatial-integrators#French) — `FluxBoundary` et la fermeture des flux aux faces
- [Solveurs implicites](Implicit-solvers#French) — le résidu et le jacobien sur lesquels agissent les nœuds tenus
- [Architecture](Architecture#French) — `Domain` et la séparation QUOI/COMMENT
