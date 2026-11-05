<a name="English"></a>
# Multi-domain runs and coupling

🇬🇧 English | [🇫🇷 Français](#French)

Some problems are made of several physical regions, each with its own equations and its own mesh: a channel that feeds a lake, a column that discharges into a reservoir, two media in contact. This page explains how oxiflow runs such problems. It starts with the theory of coupling separate domains (the choice between one global system and separate systems that exchange information, and the error that exchange brings), says why oxiflow makes its choices and what the other options are, then describes the types involved and how to write a coupling. The time loop of a coupled run is summarised in [Temporal integration](Temporal-integration#composing-domains-multi-domain-coupling); this page is the reference for the rest.

- [The subject: several domains, one run](#the-subject-several-domains-one-run)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: several domains, one run

In the [lahar–lake example](Example-lahar-lake-wave#English), a mudflow runs down a channel and enters a lake. The channel is described by the shallow-water equations of a dense flow, with sediment exchange with the bed; the lake by those of clear water. The two have different unknowns, different meshes, and would be integrated differently: they are two **domains**. What links them is an **interface**, the place where the channel's outflow becomes the lake's inflow, and a **coupling**, the rule that turns the state on one side into a contribution on the other.

Three questions define how such a run is organised:

1. **One system or several.** Are the domains assembled into one global system, or does each keep its own and exchange information with the others?
2. **When the exchange happens.** Inside the step, at its end, or in several passes until the two sides agree?
3. **Which step.** Do all domains advance with the same time step, or each with its own?

---

## Mathematical formulation

### Separate domains, exchanged states

Write $`\mathbf{u}_D`$ for the state of domain $D$ and $`\mathbf{f}_D`$ for its semi-discrete right-hand side. Each domain, taken alone, is a system

```math
\frac{d\mathbf{u}_D}{dt} = \mathbf{f}_D(\mathbf{u}_D, t)
```

and the coupling adds what crosses the interfaces. A **monolithic** method writes all the domains and the couplings as one system and integrates it as a whole: the exchange is exact within the step, but every domain must use the same integrator, and the global system gathers unknowns of very different natures. A **partitioned** method keeps one system per domain and exchanges states between them. oxiflow uses a partitioned method in two phases per step. First, each domain advances over the step from the state at the start of the step, the others being frozen there:

```math
\mathbf{u}_D^{*} = \Phi_D(\mathbf{u}_D^n, t^n, \Delta t) \quad \text{for every domain } D
```

where $`\Phi_D`$ is the update rule of the integrator chosen for $D$ and $`\mathbf{u}_D^{*}`$ the result before coupling. Then the couplings $`C_1, \dots, C_K`$ are applied one after the other, in their order of declaration, to the set of all states:

```math
\mathbf{u}^{n+1} = C_K \circ \dots \circ C_1 (\mathbf{u}^{*})
```

Each coupling reads the state of its source domain and writes that of its target domain. Advancing every domain from the same start state, independently of the others, is a **Jacobi** sweep: the domains can be computed in any order, or at the same time.

### What the exchange costs

Separating the evolution of the domains from the coupling is an operator splitting, like the one described in [Temporal integration](Temporal-integration#English). Unless the two parts commute, the separation itself brings an error of **first order** in $\Delta t$, whatever the order of each domain's integrator: a fourth-order Runge–Kutta in each domain does not make the coupled run fourth order. The exchange is also explicit: a coupling that transfers a large fraction of a domain's content in one step can make the coupled run unstable even when each domain alone is stable, which bounds $\Delta t$ by the coupling as well as by the domains.

### The other options

- **Gauss–Seidel**: domains advance one after the other, each seeing the new state of those already advanced. The exchange is more accurate and often more stable, but the domains can no longer run in parallel, and the result depends on their order.
- **Iterated coupling**: within a step, the domain updates and the couplings are repeated until the interface values stop changing. It approaches the monolithic answer at the cost of several passes per step.
- **Multirate, or sub-cycling**: each domain advances with its own step, the fast one taking several small steps per large step of the slow one; the interface values are interpolated in time between the exchanges.
- **Monolithic**: as above, one system for everything.

None of them is implemented; they will be added to oxiflow if a development needs them. Per-domain steps in particular are deferred until a concrete case requires them ([DA-031](https://github.com/biface/oxiflow/issues/82)).

**Why oxiflow chooses the Jacobi partition with a common step.** It lets each domain keep the integrator that suits its physics (an explicit scheme for a fast flow, an implicit one for slow diffusion), it makes the domains independent within a step, so they can be computed in parallel, and it keeps every exchange in one place, the coupling operators, as the [architecture invariant INV-3](Architecture#architecture-invariants) requires ([DA-011](https://github.com/biface/oxiflow/issues/11)).

---

## How oxiflow organises it

| Type | Role |
|---|---|
| `Domain` | one region: an identifier, a `PhysicalModel`, a `Mesh`, boundary conditions |
| `DomainId` | the identifier of a domain, a name compared by value, unique within a scenario |
| `Scenario::multi(domains)` | a scenario with several domains; `with_coupling` adds a coupling |
| `Interface` | the source domain, read by a coupling, and the target domain, written by it, with an optional label |
| `CouplingOperator` | the trait of a coupling: `apply(states, ctx, interface)` returns the updated set of states; `interface()` names its interface; it declares its context needs through `RequiresContext` |
| `CouplingContext` | the context a coupling receives: one `ComputeContext` per side of its interface, `source()` and `target()`, with the time and the step they share, `time()` and `time_step()` ([DA-011](https://github.com/biface/oxiflow/issues/11) amendment 1) |
| `PhysicalQuantity` | what a field is: `Concentration { component }`, `Temperature`, `Pressure`, `Velocity { component }`, `Custom { name, component }` ([DD-010](https://github.com/biface/oxiflow/issues/10)) |
| `MultiDomainState` | every domain's state, keyed by the pair (`DomainId`, `PhysicalQuantity`); `get`, `set`, `iter`; serialisable with the `serde` feature |
| `MultiDomainOrchestrator` | the driver: one `SteppableSolver` and one `PhysicalQuantity` per domain (`with_domain`) |
| `OrchestratorConfig` | the time settings and the calculators, shared by all domains |
| `MultiDomainSimulationResult` | the saved `MultiDomainState`s, their times and the number of steps |

A `PhysicalQuantity` key carries both the kind of field and its component, so that a state never relies on an implicit column order: the concentration of species 1 in the column is `("column", Concentration { component: 1 })`. `PhysicalQuantity::concentration()` is the shorthand for component 0. In the orchestrator, a domain's whole state, a `ScalarField` or a `VectorField`, is stored under the one quantity given to `with_domain`.

```mermaid
flowchart LR
    S["Scenario::multi\n(Domain lahar, Domain lake)\n+ with_coupling"] --> O["MultiDomainOrchestrator\nwith_domain(lahar, ForwardEulerSolver, quantity)\nwith_domain(lake, RK4Solver, quantity)"]
    C["OrchestratorConfig\ntime + calculators"] --> O
    O --> R["MultiDomainSimulationResult\nstates: Vec of MultiDomainState"]
```

---

## How oxiflow solves it

### A step of the orchestrator

`MultiDomainOrchestrator::run(&scenario, &config)` first calls `Scenario::validate`, checks that every domain has a solver and a quantity, and builds one calculator chain from the requirements of every domain and every coupling. Then, at each step from $t$ to $t + \Delta t$:

1. **Phase 1, the domains.** Every domain takes one step with its own solver, reading only the state at $t$; each solver follows its own order (calculators, boundary conditions, physics). The computations are independent: with the `parallel` feature they run in parallel once the total number of nodes reaches the orchestrator's threshold (5,000 by default, `with_parallel_threshold` to change it; see [Dispatch abaques](Dispatch-abaques#orchestrator)). The results are then written back in sequence.
2. **Phase 2, the couplings.** Each coupling is applied in its order of declaration to the set of states, each one seeing the result of the previous one. Before each coupling, the orchestrator computes the variables the coupling requires on the current state of each side of its interface, that is after the couplings declared before it, and hands them over in a `CouplingContext` at the time $t + \Delta t$ with the step $\Delta t$ ([#231](https://github.com/biface/oxiflow/issues/231)).
3. **Guard.** Every domain's state is checked for NaN and infinities; a non-finite value stops the run with `SolverDivergence`.
4. **Save** every `save_every` steps.

### Writing a coupling

A coupling reads its source, computes what crosses the interface, and returns the set of states with only the target changed. This one transfers, at each step, a fraction $\lambda \cdot \Delta t$ of the source concentration to the target:

```rust
struct MassTransfer {
    lambda: f64,
    interface: Interface,
}

impl RequiresContext for MassTransfer {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![]
    }
}

impl CouplingOperator for MassTransfer {
    fn apply(&self, states: &MultiDomainState, ctx: &CouplingContext, interface: &Interface)
        -> Result<MultiDomainState, OxiflowError>
    {
        let quantity = PhysicalQuantity::concentration();
        let source = states.get(interface.source(), &quantity)
            .ok_or_else(|| OxiflowError::PreconditionFailed {
                context: "MassTransfer",
                message: format!("no concentration in '{}'", interface.source()),
            })?
            .as_scalar_field()?;
        let target = states.get(interface.target(), &quantity)
            .ok_or_else(|| OxiflowError::PreconditionFailed {
                context: "MassTransfer",
                message: format!("no concentration in '{}'", interface.target()),
            })?
            .as_scalar_field()?;
        let mut result = states.clone();
        result.set(
            interface.target().clone(),
            quantity,
            ContextValue::ScalarField(target + source.map(|c| self.lambda * c) * ctx.time_step()),
        );
        Ok(result)
    }

    fn interface(&self) -> &Interface {
        &self.interface
    }
}
```

The contract: `apply` never changes the entries of the source domain; it returns the whole set of states, which replaces the previous one. The two domains need not have the same number of nodes: the coupling decides which nodes face each other (here, node by node, so the example assumes equal sizes).

### Reading calculator values

A coupling that needs more than the states, a gradient for instance, declares it like a model does, and reads it on the side it concerns:

```rust
impl RequiresContext for SlopeExchange {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![ContextVariable::SpatialGradient { dimension: 0, component: None }]
    }
}

// in apply:
let source_slope = ctx.source().gradient(0)?; // computed on the source domain's state
let target_slope = ctx.target().gradient(0)?; // computed on the target domain's state
```

A calculator is evaluated on one domain's state, and a coupling reads two domains: each side therefore has its own context. Only the calculators that provide what the coupling requires run, with the calculators these depend on; a coupling that requires nothing gets two contexts without calculator values, at no cost. The calculators are those registered in `OrchestratorConfig` with `with_calculator`. To test a coupling on its own, `CouplingContext::new(t, dt)` builds an empty context, and `source_mut()` and `target_mut()` let the test insert the values the orchestrator would compute.

### Assembling the run

```rust
let scenario = Scenario::multi(vec![lahar, lake])?
    .with_coupling(Box::new(MassTransfer {
        lambda: 0.1,
        interface: Interface::new(DomainId::new("lahar"), DomainId::new("lake")),
    }));
let orchestrator = MultiDomainOrchestrator::new()
    .with_domain(DomainId::new("lahar"), Box::new(ForwardEulerSolver), PhysicalQuantity::concentration())
    .with_domain(DomainId::new("lake"), Box::new(RK4Solver), PhysicalQuantity::concentration());
let config = OrchestratorConfig::new(TimeConfiguration::new(600.0, StepControl::Fixed { dt: 0.1 }));
let result = orchestrator.run(&scenario, &config)?;
```

### Errors

| Situation | Error |
|---|---|
| scenario without domain, two domains with the same identifier, an interface that names a domain the scenario does not hold ([#230](https://github.com/biface/oxiflow/issues/230)), empty mesh, initial state of the wrong size | `InvalidDomain` |
| domain with no solver or no quantity registered in the orchestrator | `InvalidDomain` |
| step control other than `StepControl::Fixed`, `t_end` not after `t_start` | `InvalidDomain` |
| a requirement of a domain or a coupling with no calculator | `MissingCalculator` |
| non-finite value in a domain after the couplings | `SolverDivergence` |
| a coupling that fails (missing field, wrong type) | the coupling's error, returned as is |

---

## Limits

- **One common step, fixed.** Every domain advances with the same $\Delta t$, and only `StepControl::Fixed` is accepted ([DA-031](https://github.com/biface/oxiflow/issues/82)).
- **One calculator chain for all domains.** A calculator holds one mesh, so domains on different meshes cannot each have their own coefficient or derivative of the same name, and both sides of a coupling are computed with these shared calculators; per-domain calculators come with [#210](https://github.com/biface/oxiflow/issues/210), at [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11], and will feed each side of a coupling without a change to `CouplingOperator`.
- **No export of a multi-domain result.** `write_vtk` and the snapshot work on a single-domain result; a `MultiDomainState` is serialisable with the `serde` feature.

## Where to go next

- [Temporal integration](Temporal-integration#composing-domains-multi-domain-coupling) — the coupled time loop in short
- [Example: lahar–lake](Example-lahar-lake-wave#English) — two domains, two integrators, one coupling
- [Architecture](Architecture#scenario-md-sd) — `Scenario`, `SteppableSolver` and the invariant INV-3
- [Dispatch abaques](Dispatch-abaques#orchestrator) — when the parallel phase pays off
- [Context calculators](Context-calculators#English) — the chain shared by the domains

---

<a name="French"></a>
# Calculs multi-domaines et couplage

[🇬🇧 English](#English) | 🇫🇷 Français

Certains problèmes se composent de plusieurs régions physiques, chacune avec ses équations et son maillage : un chenal qui alimente un lac, une colonne qui se déverse dans un réservoir, deux milieux en contact. Cette page explique comment oxiflow calcule de tels problèmes. Elle part de la théorie du couplage de domaines séparés (le choix entre un système global unique et des systèmes séparés qui échangent de l'information, et l'erreur qu'apporte cet échange), dit pourquoi oxiflow fait ses choix et quelles sont les autres options, puis décrit les types en jeu et la façon d'écrire un couplage. La boucle en temps d'un calcul couplé est résumée dans [Intégration temporelle](Temporal-integration#composer-des-domaines--le-couplage-multi-domaines) ; cette page sert de référence pour le reste.

- [Le sujet : plusieurs domaines, un calcul](#le-sujet--plusieurs-domaines-un-calcul)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : plusieurs domaines, un calcul

Dans l'[exemple lahar–lac](Example-lahar-lake-wave#French), une coulée de boue descend un chenal et entre dans un lac. Le chenal est décrit par les équations en eaux peu profondes d'un écoulement dense, avec échange de sédiments avec le lit ; le lac par celles de l'eau claire. Les deux ont des inconnues différentes, des maillages différents, et s'intégreraient différemment : ce sont deux **domaines**. Ce qui les relie est une **interface**, l'endroit où la sortie du chenal devient l'entrée du lac, et un **couplage**, la règle qui transforme l'état d'un côté en contribution de l'autre.

Trois questions définissent l'organisation d'un tel calcul :

1. **Un système ou plusieurs.** Les domaines sont-ils assemblés en un système global, ou chacun garde-t-il le sien en échangeant de l'information avec les autres ?
2. **Quand se fait l'échange.** Pendant le pas, à sa fin, ou en plusieurs passes jusqu'à ce que les deux côtés s'accordent ?
3. **Quel pas.** Tous les domaines avancent-ils avec le même pas de temps, ou chacun avec le sien ?

---

## Formulation mathématique

### Domaines séparés, états échangés

Notons $`\mathbf{u}_D`$ l'état du domaine $D$ et $`\mathbf{f}_D`$ son second membre semi-discret. Chaque domaine, pris seul, est un système

```math
\frac{d\mathbf{u}_D}{dt} = \mathbf{f}_D(\mathbf{u}_D, t)
```

et le couplage ajoute ce qui traverse les interfaces. Une méthode **monolithique** écrit tous les domaines et les couplages comme un seul système et l'intègre d'un bloc : l'échange est exact dans le pas, mais tous les domaines doivent utiliser le même intégrateur, et le système global rassemble des inconnues de natures très différentes. Une méthode **partitionnée** garde un système par domaine et échange des états entre eux. oxiflow utilise une méthode partitionnée en deux phases par pas. D'abord, chaque domaine avance sur le pas à partir de l'état de début de pas, les autres y restant figés :

```math
\mathbf{u}_D^{*} = \Phi_D(\mathbf{u}_D^n, t^n, \Delta t) \quad \text{pour chaque domaine } D
```

où $`\Phi_D`$ est la règle de mise à jour de l'intégrateur choisi pour $D$ et $`\mathbf{u}_D^{*}`$ le résultat avant couplage. Puis les couplages $`C_1, \dots, C_K`$ sont appliqués l'un après l'autre, dans leur ordre de déclaration, à l'ensemble des états :

```math
\mathbf{u}^{n+1} = C_K \circ \dots \circ C_1 (\mathbf{u}^{*})
```

Chaque couplage lit l'état de son domaine source et écrit celui de son domaine cible. Faire avancer chaque domaine depuis le même état de départ, indépendamment des autres, est un balayage de **Jacobi** : les domaines peuvent se calculer dans n'importe quel ordre, ou en même temps.

### Ce que coûte l'échange

Séparer l'évolution des domaines du couplage est une séparation d'opérateurs, comme celle décrite dans [Intégration temporelle](Temporal-integration#French). Sauf si les deux parties commutent, la séparation apporte à elle seule une erreur d'**ordre un** en $\Delta t$, quel que soit l'ordre de l'intégrateur de chaque domaine : un Runge–Kutta d'ordre quatre dans chaque domaine ne rend pas le calcul couplé d'ordre quatre. L'échange est aussi explicite : un couplage qui transfère en un pas une grande fraction du contenu d'un domaine peut rendre le calcul couplé instable même quand chaque domaine seul est stable, ce qui borne $\Delta t$ par le couplage autant que par les domaines.

### Les autres options

- **Gauss–Seidel** : les domaines avancent l'un après l'autre, chacun voyant le nouvel état de ceux déjà avancés. L'échange est plus précis et souvent plus stable, mais les domaines ne peuvent plus se calculer en parallèle, et le résultat dépend de leur ordre.
- **Couplage itéré** : dans un pas, les mises à jour des domaines et les couplages sont répétés jusqu'à ce que les valeurs d'interface ne changent plus. On approche la réponse monolithique au prix de plusieurs passes par pas.
- **Multirate, ou sous-cyclage** : chaque domaine avance avec son propre pas, le rapide faisant plusieurs petits pas par grand pas du lent ; les valeurs d'interface sont interpolées en temps entre les échanges.
- **Monolithique** : comme ci-dessus, un seul système pour tout.

Aucune n'est implémentée ; elles seront ajoutées à oxiflow si un développement en a besoin. Les pas par domaine en particulier sont reportés jusqu'à ce qu'un cas concret les exige ([DA-031](https://github.com/biface/oxiflow/issues/82)).

**Pourquoi oxiflow choisit la partition de Jacobi avec un pas commun.** Elle laisse chaque domaine garder l'intégrateur qui convient à sa physique (un schéma explicite pour un écoulement rapide, un implicite pour une diffusion lente), elle rend les domaines indépendants dans un pas, donc calculables en parallèle, et elle garde tout échange en un seul endroit, les opérateurs de couplage, comme l'exige l'[invariant d'architecture INV-3](Architecture#invariants-architecture) ([DA-011](https://github.com/biface/oxiflow/issues/11)).

---

## Comment oxiflow l'organise

| Type | Rôle |
|---|---|
| `Domain` | une région : un identifiant, un `PhysicalModel`, un `Mesh`, des conditions aux limites |
| `DomainId` | l'identifiant d'un domaine, un nom comparé par valeur, unique dans un scénario |
| `Scenario::multi(domains)` | un scénario à plusieurs domaines ; `with_coupling` ajoute un couplage |
| `Interface` | le domaine source, lu par un couplage, et le domaine cible, écrit par lui, avec une étiquette facultative |
| `CouplingOperator` | le trait d'un couplage : `apply(states, ctx, interface)` renvoie l'ensemble des états mis à jour ; `interface()` nomme son interface ; il déclare ses besoins de contexte par `RequiresContext` |
| `CouplingContext` | le contexte que reçoit un couplage : un `ComputeContext` par côté de son interface, `source()` et `target()`, avec l'instant et le pas qu'ils partagent, `time()` et `time_step()` ([DA-011](https://github.com/biface/oxiflow/issues/11) amendement 1) |
| `PhysicalQuantity` | ce qu'est un champ : `Concentration { component }`, `Temperature`, `Pressure`, `Velocity { component }`, `Custom { name, component }` ([DD-010](https://github.com/biface/oxiflow/issues/10)) |
| `MultiDomainState` | l'état de chaque domaine, indexé par le couple (`DomainId`, `PhysicalQuantity`) ; `get`, `set`, `iter` ; sérialisable avec la feature `serde` |
| `MultiDomainOrchestrator` | le pilote : un `SteppableSolver` et une `PhysicalQuantity` par domaine (`with_domain`) |
| `OrchestratorConfig` | les réglages en temps et les calculateurs, communs à tous les domaines |
| `MultiDomainSimulationResult` | les `MultiDomainState` sauvegardés, leurs instants et le nombre de pas |

Une clé `PhysicalQuantity` porte à la fois la nature du champ et sa composante, si bien qu'un état ne repose jamais sur un ordre de colonnes implicite : la concentration de l'espèce 1 dans la colonne est `("column", Concentration { component: 1 })`. `PhysicalQuantity::concentration()` est le raccourci pour la composante 0. Dans l'orchestrateur, tout l'état d'un domaine, un `ScalarField` ou un `VectorField`, est rangé sous la grandeur unique donnée à `with_domain`.

```mermaid
flowchart LR
    S["Scenario::multi\n(Domain lahar, Domain lake)\n+ with_coupling"] --> O["MultiDomainOrchestrator\nwith_domain(lahar, ForwardEulerSolver, quantity)\nwith_domain(lake, RK4Solver, quantity)"]
    C["OrchestratorConfig\ntemps + calculateurs"] --> O
    O --> R["MultiDomainSimulationResult\nstates : Vec de MultiDomainState"]
```

---

## Comment oxiflow le résout

### Un pas de l'orchestrateur

`MultiDomainOrchestrator::run(&scenario, &config)` appelle d'abord `Scenario::validate`, vérifie que chaque domaine a un solveur et une grandeur, et construit une seule chaîne de calculateurs à partir des besoins de tous les domaines et de tous les couplages. Puis, à chaque pas de $t$ à $t + \Delta t$ :

1. **Phase 1, les domaines.** Chaque domaine fait un pas avec son propre solveur, en ne lisant que l'état en $t$ ; chaque solveur suit son propre ordre (calculateurs, conditions aux limites, physique). Les calculs sont indépendants : avec la feature `parallel`, ils s'exécutent en parallèle dès que le nombre total de nœuds atteint le seuil de l'orchestrateur (5 000 par défaut, `with_parallel_threshold` pour le changer ; voir [Abaques de dispatch](Dispatch-abaques#orchestrator-1)). Les résultats sont ensuite écrits en séquence.
2. **Phase 2, les couplages.** Chaque couplage est appliqué dans son ordre de déclaration à l'ensemble des états, chacun voyant le résultat du précédent. Avant chaque couplage, l'orchestrateur calcule les variables que le couplage requiert sur l'état courant de chaque côté de son interface, donc après les couplages déclarés avant lui, et les lui remet dans un `CouplingContext` à l'instant $t + \Delta t$ avec le pas $\Delta t$ ([#231](https://github.com/biface/oxiflow/issues/231)).
3. **Garde.** L'état de chaque domaine est contrôlé contre les NaN et les infinis ; une valeur non finie arrête le calcul sur `SolverDivergence`.
4. **Sauvegarde** tous les `save_every` pas.

### Écrire un couplage

Un couplage lit sa source, calcule ce qui traverse l'interface, et renvoie l'ensemble des états où seule la cible a changé. Celui-ci transfère, à chaque pas, une fraction $\lambda \cdot \Delta t$ de la concentration source vers la cible :

```rust
struct MassTransfer {
    lambda: f64,
    interface: Interface,
}

impl RequiresContext for MassTransfer {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![]
    }
}

impl CouplingOperator for MassTransfer {
    fn apply(&self, states: &MultiDomainState, ctx: &CouplingContext, interface: &Interface)
        -> Result<MultiDomainState, OxiflowError>
    {
        let quantity = PhysicalQuantity::concentration();
        let source = states.get(interface.source(), &quantity)
            .ok_or_else(|| OxiflowError::PreconditionFailed {
                context: "MassTransfer",
                message: format!("no concentration in '{}'", interface.source()),
            })?
            .as_scalar_field()?;
        let target = states.get(interface.target(), &quantity)
            .ok_or_else(|| OxiflowError::PreconditionFailed {
                context: "MassTransfer",
                message: format!("no concentration in '{}'", interface.target()),
            })?
            .as_scalar_field()?;
        let mut result = states.clone();
        result.set(
            interface.target().clone(),
            quantity,
            ContextValue::ScalarField(target + source.map(|c| self.lambda * c) * ctx.time_step()),
        );
        Ok(result)
    }

    fn interface(&self) -> &Interface {
        &self.interface
    }
}
```

Le contrat : `apply` ne modifie jamais les entrées du domaine source ; il renvoie l'ensemble complet des états, qui remplace le précédent. Les deux domaines n'ont pas besoin du même nombre de nœuds : c'est le couplage qui décide quels nœuds se font face (ici nœud à nœud, l'exemple suppose donc des tailles égales).

### Lire des valeurs de calculateurs

Un couplage qui a besoin de plus que les états, un gradient par exemple, le déclare comme le fait un modèle, et le lit du côté qui le concerne :

```rust
impl RequiresContext for SlopeExchange {
    fn required_variables(&self) -> Vec<ContextVariable> {
        vec![ContextVariable::SpatialGradient { dimension: 0, component: None }]
    }
}

// dans apply :
let source_slope = ctx.source().gradient(0)?; // calculé sur l'état du domaine source
let target_slope = ctx.target().gradient(0)?; // calculé sur l'état du domaine cible
```

Un calculateur s'évalue sur l'état d'un domaine, et un couplage lit deux domaines : chaque côté a donc son propre contexte. Seuls s'exécutent les calculateurs qui fournissent ce que le couplage requiert, avec ceux dont ils dépendent ; un couplage qui ne requiert rien reçoit deux contextes sans valeur de calculateur, sans aucun coût. Les calculateurs sont ceux qu'enregistre `OrchestratorConfig` par `with_calculator`. Pour tester un couplage seul, `CouplingContext::new(t, dt)` construit un contexte vide, et `source_mut()` et `target_mut()` permettent au test d'y insérer les valeurs que calculerait l'orchestrateur.

### Assembler le calcul

```rust
let scenario = Scenario::multi(vec![lahar, lake])?
    .with_coupling(Box::new(MassTransfer {
        lambda: 0.1,
        interface: Interface::new(DomainId::new("lahar"), DomainId::new("lake")),
    }));
let orchestrator = MultiDomainOrchestrator::new()
    .with_domain(DomainId::new("lahar"), Box::new(ForwardEulerSolver), PhysicalQuantity::concentration())
    .with_domain(DomainId::new("lake"), Box::new(RK4Solver), PhysicalQuantity::concentration());
let config = OrchestratorConfig::new(TimeConfiguration::new(600.0, StepControl::Fixed { dt: 0.1 }));
let result = orchestrator.run(&scenario, &config)?;
```

### Erreurs

| Situation | Erreur |
|---|---|
| scénario sans domaine, deux domaines de même identifiant, une interface qui cite un domaine absent du scénario ([#230](https://github.com/biface/oxiflow/issues/230)), maillage vide, état initial de mauvaise taille | `InvalidDomain` |
| domaine sans solveur ou sans grandeur enregistrés dans l'orchestrateur | `InvalidDomain` |
| contrôle du pas autre que `StepControl::Fixed`, `t_end` pas après `t_start` | `InvalidDomain` |
| un besoin d'un domaine ou d'un couplage sans calculateur | `MissingCalculator` |
| valeur non finie dans un domaine après les couplages | `SolverDivergence` |
| un couplage qui échoue (champ absent, mauvais type) | l'erreur du couplage, renvoyée telle quelle |

---

## Limites

- **Un pas commun, fixe.** Tous les domaines avancent avec le même $\Delta t$, et seul `StepControl::Fixed` est accepté ([DA-031](https://github.com/biface/oxiflow/issues/82)).
- **Une seule chaîne de calculateurs pour tous les domaines.** Un calculateur porte un seul maillage, si bien que des domaines sur des maillages différents ne peuvent pas avoir chacun leur propre coefficient ou leur propre dérivée sous le même nom, et les deux côtés d'un couplage sont calculés avec ces calculateurs partagés ; les calculateurs par domaine viennent avec [#210](https://github.com/biface/oxiflow/issues/210), à [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11], et alimenteront chaque côté d'un couplage sans changement de `CouplingOperator`.
- **Pas d'export d'un résultat multi-domaines.** `write_vtk` et l'instantané travaillent sur un résultat mono-domaine ; un `MultiDomainState` est sérialisable avec la feature `serde`.

## Pour aller plus loin

- [Intégration temporelle](Temporal-integration#composer-des-domaines--le-couplage-multi-domaines) — la boucle en temps couplée en bref
- [Exemple : lahar–lac](Example-lahar-lake-wave#French) — deux domaines, deux intégrateurs, un couplage
- [Architecture](Architecture#scenario-md-sd-fr) — `Scenario`, `SteppableSolver` et l'invariant INV-3
- [Abaques de dispatch](Dispatch-abaques#orchestrator-1) — quand la phase parallèle devient rentable
- [Calculateurs de contexte](Context-calculators#French) — la chaîne partagée par les domaines
