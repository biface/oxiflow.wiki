<a name="English"></a>
# Persistence and configuration

🇬🇧 English | [🇫🇷 Français](#French)

A run produces states that someone wants to look at, keep, or continue later; a run is also described by a set of choices (mesh, model, boundary conditions, initial state, integrator) that one would rather write in a file than in code. This page covers the three tools oxiflow offers for this: the snapshot, which saves the physical state to resume a run or to analyse a divergence; the VTK export, which hands a state to a visualisation tool; and the specs, which describe a domain and an integrator as data. It starts with what each problem requires and the options there are, then describes how oxiflow organises and uses them.

- [The subject: keeping, resuming, describing](#the-subject-keeping-resuming-describing)
- [What each problem requires](#what-each-problem-requires)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: keeping, resuming, describing

Three needs come up as soon as a simulation leaves the test bench:

1. **Resuming.** A long run is stopped (end of an allocation, a machine to free) and continued later from where it stopped; or a run diverges, and the state just before the failure is worth keeping for analysis.
2. **Looking.** The final state, a profile along a column or a front in a channel, is examined in a visualisation tool rather than printed.
3. **Describing.** The same domain is run with a finer mesh, another scheme, another boundary value: the description should change, not the program.

All three turn part of a run into data that outlives it. The difficulty is the same each time: some parts of a run are numbers (a state, a time, a step count), others are behaviour (a physical model, a boundary condition written as a closure, a solver). Numbers have an obvious written form; behaviour does not.

---

## What each problem requires

### What a resumable state is

A **one-step** integrator computes the next state from the current state, the time and the step only:

```math
\mathbf{u}^{n+1} = \Phi(\mathbf{u}^n, t^n, \Delta t)
```

Here $`\mathbf{u}^n`$ is the state at step $n$, $`t^n`$ its time, $\Delta t$ the step and $\Phi$ the integrator's update rule. The pair $`(\mathbf{u}^n, t^n)`$ is therefore all that is needed to continue: a run resumed from it reproduces the same sequence of states. A **multistep** integrator such as BDF2 also uses $`\mathbf{u}^{n-1}`$; resumed without it, it takes its start-up step again and the resumed run departs from the uninterrupted one from there.

### Behaviour has no written form

A physical model, a boundary condition built from a closure, a solver: these are trait objects (`Box<dyn PhysicalModel>`) or functions. Their type gives their signature, not what they compute, so they cannot be written to a file and read back. Three answers exist:

- **save the numbers, rebuild the behaviour**: the file holds the state, the time and the settings; the caller rebuilds the scenario in code and gives the saved state back as the initial condition. This is what oxiflow does ([DT-025](https://github.com/biface/oxiflow/issues/66)): it needs nothing more than ordinary serialisation, and a saved state stays readable when the model's code changes;
- **register every type under a name** and save the names with their parameters, so that the whole scenario can be read back. This needs a registry of types, which is the plugin system planned for [v0.30.0](https://github.com/biface/oxiflow/milestone/20) [J30] ([DA-017](https://github.com/biface/oxiflow/issues/17));
- **save the whole process memory** (system-level checkpointing): it saves everything, but the file depends on the machine, the binary and its version.

### Formats

A state is written either in a **text** format, readable and comparable by eye, or in a **binary** format, compact and exact. JSON is text: it writes every finite `f64` so that it reads back identically, but it has no representation for NaN or infinity, which `serde_json` writes as `null` and cannot read back as numbers. A diverged state, which holds exactly such values, must therefore be written in binary. `bincode` stores the eight bytes of each `f64` as they are.

For visualisation, the de facto standard of scientific codes is **VTK**, read by ParaView and VisIt. Its XML form (`.vtu`, an unstructured grid) can hold binary data inline, encoded in base64, so every value, NaN included, survives the trip. Other options exist: the legacy text VTK format (simpler, larger, rounded), HDF5 with an XDMF description (efficient for large time series), or a `.pvd` collection that groups one `.vtu` per saved time. None of them is implemented; they will be added to oxiflow if a development needs them.

### Describing instead of programming

To describe a domain in a file, each component is named with the parameters of its constructor: a mesh by its type, its number of points and its bounds; a scheme by its type, its velocity and its diffusion. A function of time, which a boundary condition takes as a closure in code, is replaced by a description of the function: a constant, a parametric profile, or a table of values. The set of names is closed: only the components the crate provides can be described. The alternatives are an expression language read at run time, which [DD-072](https://github.com/biface/oxiflow/issues/215) plans for [v0.20.0](https://github.com/biface/oxiflow/milestone/19) [J20] to describe functions explicitly, or an embedded scripting language, which would bring a second language into the crate.

---

## How oxiflow organises it

| Need | Type or function | Feature | Source |
|---|---|---|---|
| save the physical state | `SimulationSnapshot` | — | [DT-025](https://github.com/biface/oxiflow/issues/66), [DD-029](https://github.com/biface/oxiflow/issues/77) |
| write and read it | `write_snapshot`, `read_snapshot`, `SnapshotFormat::{Json, Bincode}` | `serde` | [#71](https://github.com/biface/oxiflow/issues/71) |
| keep the state before a divergence | `Solver::on_divergence` | — | [DD-029](https://github.com/biface/oxiflow/issues/77) |
| resume from a state | `PrescribedInitialState`, `Scenario::with_t_start` | — | [Context calculators](Context-calculators#prescribed-initial-state) |
| save a whole result | `SimulationResult`, `MultiDomainState` (serialisable) | `serde` | [#67](https://github.com/biface/oxiflow/issues/67) |
| visualise the final state | `SimulationResult::write_vtk` | `vtk` | [DT-027](https://github.com/biface/oxiflow/issues/75), [#78](https://github.com/biface/oxiflow/issues/78), [#193](https://github.com/biface/oxiflow/issues/193) |
| read tabulated data | `ExternalTabulated::from_hdf5` | `hdf5` | [Context calculators](Context-calculators#externaltabulated) |
| describe a domain | `DomainSpec` with `MeshSpec`, `ModelSpec`, `BoundaryConditionSpec`, `InitialStateSpec` | `serde` to read a file | [#108](https://github.com/biface/oxiflow/issues/108) |
| describe an implicit integrator | `IntegratorSpec` | `sparse` | [#108](https://github.com/biface/oxiflow/issues/108) |
| describe the time settings | `TimeConfiguration`, `StepControl`, `IntegratorKind` (serialisable) | `serde` | [DT-025](https://github.com/biface/oxiflow/issues/66) |

The specs are the external form of WHAT and HOW objects, never a serialised object: a `DomainSpec` is consumed once to build a `Domain`, and a `Domain` itself stays non-serialisable. Calculators are not described by a spec: the chain of a run is built in code.

---

## How oxiflow solves it

### Snapshot and resume

`SimulationSnapshot` holds the state, the time `t`, the number of steps, the time configuration, the integrator label and, after a failure, the error message and the partial result. Every field is public: a caller that drives `SteppableSolver::step` in its own loop builds a snapshot whenever it wants to, so there is no `checkpoint()` method.

```rust
let snapshot = SimulationSnapshot {
    time_config: time,
    integrator: IntegratorKind::Euler,
    state: run.states.last().unwrap().clone(),
    t: run.t_final().unwrap(),
    n_steps: run.n_steps,
    error: None,
    partial: None,
};
write_snapshot(&snapshot, Path::new("run.bin"), SnapshotFormat::Bincode)?;

// later: rebuild the scenario, give the state back, restart from its time
let snapshot = read_snapshot(Path::new("run.bin"), SnapshotFormat::Bincode)?;
let model = PrescribedInitialState::new(Box::new(Decay), snapshot.state.clone());
let resumed = Scenario::single(Box::new(model), Box::new(UniformGrid1D::new(4, 0.0, 1.0)?))
    .with_t_start(snapshot.t);
```

What the resumed run reproduces (one-step integrators only, times equal to rounding) is detailed in [Temporal integration](Temporal-integration#resuming-a-run).

### Keeping a diverged state

When a step produces a NaN or an infinity (`SolverDivergence`), or when Newton's method exhausts its iterations (`NewtonNotConverged`), the solver calls `Solver::on_divergence` with a snapshot before returning the error; the snapshot's `error` field holds the message, which does not always describe a non-finite value. The default does nothing. To keep the state, one writes a small solver type that implements `Solver` through the provided fixed-step loop (`solve_fixed_step`), delegates `SteppableSolver::step` to a solver of the crate, and overrides `on_divergence`, typically to write the snapshot in `Bincode`, the only format that keeps non-finite values:

```rust
struct KeepingEuler;

impl Solver for KeepingEuler {
    fn solve(&self, scenario: &Scenario, config: &SolverConfiguration)
        -> Result<SimulationResult, OxiflowError>
    {
        self.solve_fixed_step(scenario, config)
    }
    fn on_divergence(&self, snapshot: &SimulationSnapshot) {
        let _ = write_snapshot(snapshot, Path::new("diverged.bin"), SnapshotFormat::Bincode);
    }
}

impl SteppableSolver for KeepingEuler {
    fn step(&self, domain: &Domain, chain: &[&dyn ContextCalculator], state: &mut ContextValue,
            history: &[ContextValue], t: f64, dt: f64) -> Result<ContextValue, OxiflowError>
    {
        ForwardEulerSolver.step(domain, chain, state, history, t, dt)
    }
}
```

### VTK export

With the `vtk` feature, `SimulationResult::write_vtk(mesh, path)` writes the **last** saved state to an XML unstructured grid (`.vtu`). The nodes come from the mesh, joined by line cells in node order. A `ScalarField` gives one array, `field`; a `VectorField` gives one array per component, `field_0` to `field_{d-1}`, so that each species or physical field gets its own colour map in ParaView ([#193](https://github.com/biface/oxiflow/issues/193)). The data are written in VTK's inline binary encoding, bit for bit, NaN and infinities included, which lets a diverged state be inspected. The file is written by the crate itself, with no third-party VTK dependency ([#191](https://github.com/biface/oxiflow/issues/191)).

### A domain described in a file

With the `serde` feature, a `DomainSpec` reads from any format `serde` supports (the crate's tests use JSON); in YAML:

```yaml
id: column
mesh:
  UniformGrid1D: { n_points: 200, x_start: 0.0, x_end: 0.25 }
model:
  Discretized:
    scheme:
      FVUpwind: { velocity: 1.0e-3, diffusion: 1.0e-6, boundary: Truncation }
boundary_conditions:
  - DanckwertsInlet: { dispersion: 1.0e-6, velocity: 1.0e-3, feed_variable: { External: { name: feed } } }
  - DanckwertsOutlet: {}
initial_state: { Uniform: 0.0 }   # optional, the model's own state otherwise
```

`Domain::try_from(spec)` builds the mesh once and shares it between the domain and the flux scheme, wraps the model in a `PrescribedInitialState` when an initial state is given, and checks the domain as `Scenario::validate` would. What the specs cover:

| Spec | Variants |
|---|---|
| `MeshSpec` | `UniformGrid1D { n_points, x_start, x_end }` — the constructor's parameters, not the mesh's fields |
| `ModelSpec` | `Discretized { scheme, name }`: a `DiscretizedModel` over a flux scheme |
| `FluxSchemeSpec` | `FVCentered`, `FVUpwind`, `WENO3`, `WENO5`, `Limited`, `Adaptive`, each with its velocity, diffusion and stencil closure (`FluxBoundarySpec::{Truncation, Periodic}`); see [Spatial integrators](Spatial-integrators#building-a-scheme-from-configuration) |
| `BoundaryConditionSpec` | `Dirichlet { region, value }`, `DanckwertsInlet`, `DanckwertsOutlet`, `InjectionInlet { profile }`; see [Boundary conditions](Boundary-conditions#English) |
| `TimeFunctionSpec` | `Constant`, `Profile` (an injection profile), `Tabulated { points, interpolation }` |
| `InitialStateSpec` | `Uniform`, `Values` (one per node), `Dirac { amount }` (on the first node) |

On the HOW side, `IntegratorSpec` (feature `sparse`) describes the three implicit integrators with their sparse and Newton settings, and converts into `BackwardEulerSolver`, `CrankNicolsonSolver` or `BDF2Solver`; it is shown in [Architecture](Architecture#dense-or-sparse-a-how-only-choice). `TimeConfiguration`, `StepControl` and `IntegratorKind` are serialisable as they are.

### Errors

| Situation | Error |
|---|---|
| snapshot file not writable or not readable, serialisation or deserialisation failure | `Persistence` |
| `write_vtk`: no saved state, mesh that is not 1D or empty, state that is not a field, size that differs from the mesh, file not writable | `Persistence` |
| `Domain::try_from`: invalid mesh parameters | `PreconditionFailed` |
| `Domain::try_from`: tabulated boundary value with fewer than two points or unordered times | `ExternalData` |
| `Domain::try_from`: initial state without one value per node | `InvalidDomain` |

---

## Limits

- **The final state only, in 1D.** `write_vtk` exports the last saved state of a single-domain result, on a 1D mesh; 2D and 3D meshes come with [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].
- **One domain per spec.** A `DomainSpec` describes one domain; a multi-domain scenario, its couplings and its calculators are assembled in code.
- **Crate components only.** `CompositeModel`, models defined outside the crate, closed-form functions of time, and the `GhostCell` closure (which holds the domain's boundary conditions by position) have no spec; explicit description of functions is [DD-072](https://github.com/biface/oxiflow/issues/215), at [v0.20.0](https://github.com/biface/oxiflow/milestone/19) [J20], and `GhostCell` is to be revisited by [DD-051](https://github.com/biface/oxiflow/issues/152).
- **No history in a snapshot.** BDF2 restarts on its start-up step.

## Where to go next

- [Context calculators](Context-calculators#prescribed-initial-state) — `PrescribedInitialState` and `ExternalTabulated::from_hdf5`
- [Temporal integration](Temporal-integration#resuming-a-run) — what a resumed run reproduces
- [Boundary conditions](Boundary-conditions#English) — the conditions behind `BoundaryConditionSpec`
- [Spatial integrators](Spatial-integrators#building-a-scheme-from-configuration) — `FluxSchemeSpec`
- [Architecture](Architecture#English) — the separation between WHAT and HOW that the specs follow

---

<a name="French"></a>
# Persistance et configuration

[🇬🇧 English](#English) | 🇫🇷 Français

Un calcul produit des états qu'on veut regarder, garder ou poursuivre plus tard ; un calcul est aussi décrit par un ensemble de choix (maillage, modèle, conditions aux limites, état initial, intégrateur) qu'on préfère écrire dans un fichier plutôt que dans le code. Cette page présente les trois outils qu'oxiflow offre pour cela : l'instantané, qui sauvegarde l'état physique pour reprendre un calcul ou analyser une divergence ; l'export VTK, qui remet un état à un outil de visualisation ; et les specs, qui décrivent un domaine et un intégrateur sous forme de données. Elle part de ce que chaque problème exige et des options possibles, puis décrit comment oxiflow les organise et les utilise.

- [Le sujet : garder, reprendre, décrire](#le-sujet--garder-reprendre-décrire)
- [Ce qu'exige chaque problème](#ce-quexige-chaque-problème)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : garder, reprendre, décrire

Trois besoins apparaissent dès qu'une simulation quitte le banc d'essai :

1. **Reprendre.** Un long calcul est arrêté (fin d'une allocation, machine à libérer) et poursuivi plus tard là où il s'est arrêté ; ou un calcul diverge, et l'état juste avant l'échec mérite d'être gardé pour l'analyse.
2. **Regarder.** L'état final, un profil le long d'une colonne ou un front dans un chenal, est examiné dans un outil de visualisation plutôt qu'imprimé.
3. **Décrire.** Le même domaine est calculé avec un maillage plus fin, un autre schéma, une autre valeur de bord : c'est la description qui doit changer, pas le programme.

Les trois transforment une partie d'un calcul en données qui lui survivent. La difficulté est chaque fois la même : certaines parties d'un calcul sont des nombres (un état, un instant, un nombre de pas), d'autres sont des comportements (un modèle physique, une condition aux limites écrite comme une closure, un solveur). Les nombres ont une forme écrite évidente ; les comportements n'en ont pas.

---

## Ce qu'exige chaque problème

### Ce qu'est un état qu'on peut reprendre

Un intégrateur **à un pas** calcule l'état suivant à partir de l'état courant, de l'instant et du pas seulement :

```math
\mathbf{u}^{n+1} = \Phi(\mathbf{u}^n, t^n, \Delta t)
```

Ici $`\mathbf{u}^n`$ est l'état au pas $n$, $`t^n`$ son instant, $\Delta t$ le pas et $\Phi$ la règle de mise à jour de l'intégrateur. Le couple $`(\mathbf{u}^n, t^n)`$ suffit donc pour continuer : un calcul repris à partir de lui reproduit la même suite d'états. Un intégrateur **multipas** comme BDF2 utilise aussi $`\mathbf{u}^{n-1}`$ ; repris sans lui, il refait son pas d'amorçage et le calcul repris s'écarte de là du calcul sans interruption.

### Un comportement n'a pas de forme écrite

Un modèle physique, une condition aux limites construite à partir d'une closure, un solveur : ce sont des trait objects (`Box<dyn PhysicalModel>`) ou des fonctions. Leur type donne leur signature, pas ce qu'ils calculent, si bien qu'on ne peut pas les écrire dans un fichier et les relire. Trois réponses existent :

- **sauvegarder les nombres, reconstruire les comportements** : le fichier contient l'état, l'instant et les réglages ; l'appelant reconstruit le scénario dans le code et redonne l'état sauvegardé comme condition initiale. C'est ce que fait oxiflow ([DT-025](https://github.com/biface/oxiflow/issues/66)) : il ne faut rien de plus qu'une sérialisation ordinaire, et un état sauvegardé reste lisible quand le code du modèle change ;
- **enregistrer chaque type sous un nom** et sauvegarder les noms avec leurs paramètres, pour pouvoir relire tout le scénario. Il faut pour cela un registre de types, c'est le système de plugins prévu pour [v0.30.0](https://github.com/biface/oxiflow/milestone/20) [J30] ([DA-017](https://github.com/biface/oxiflow/issues/17)) ;
- **sauvegarder toute la mémoire du processus** (checkpoint au niveau du système) : tout est sauvegardé, mais le fichier dépend de la machine, du binaire et de sa version.

### Formats

Un état s'écrit soit dans un format **texte**, lisible et comparable à l'œil, soit dans un format **binaire**, compact et exact. JSON est un format texte : il écrit chaque `f64` fini de façon à le relire à l'identique, mais il n'a aucune représentation pour NaN ou l'infini, que `serde_json` écrit `null` et ne peut pas relire comme des nombres. Un état divergé, qui contient justement de telles valeurs, doit donc s'écrire en binaire. `bincode` conserve tels quels les huit octets de chaque `f64`.

Pour la visualisation, le standard de fait des codes scientifiques est **VTK**, lu par ParaView et VisIt. Sa forme XML (`.vtu`, une grille non structurée) peut contenir des données binaires en ligne, encodées en base64, si bien que chaque valeur, NaN compris, traverse intacte. D'autres options existent : l'ancien format VTK texte (plus simple, plus gros, arrondi), HDF5 avec une description XDMF (efficace pour de longues séries temporelles), ou une collection `.pvd` qui regroupe un `.vtu` par instant sauvegardé. Aucune n'est implémentée ; elles seront ajoutées à oxiflow si un développement en a besoin.

### Décrire au lieu de programmer

Pour décrire un domaine dans un fichier, chaque composant est nommé avec les paramètres de son constructeur : un maillage par son type, son nombre de points et ses bornes ; un schéma par son type, sa vitesse et sa diffusion. Une fonction du temps, qu'une condition aux limites reçoit comme closure dans le code, est remplacée par une description de la fonction : une constante, un profil paramétré ou une table de valeurs. L'ensemble des noms est fermé : seuls les composants fournis par le crate peuvent être décrits. Les alternatives sont un langage d'expressions lu à l'exécution, que [DD-072](https://github.com/biface/oxiflow/issues/215) prévoit pour [v0.20.0](https://github.com/biface/oxiflow/milestone/19) [J20] afin de décrire explicitement des fonctions, ou un langage de script embarqué, qui ferait entrer un second langage dans le crate.

---

## Comment oxiflow l'organise

| Besoin | Type ou fonction | Feature | Source |
|---|---|---|---|
| sauvegarder l'état physique | `SimulationSnapshot` | — | [DT-025](https://github.com/biface/oxiflow/issues/66), [DD-029](https://github.com/biface/oxiflow/issues/77) |
| l'écrire et le lire | `write_snapshot`, `read_snapshot`, `SnapshotFormat::{Json, Bincode}` | `serde` | [#71](https://github.com/biface/oxiflow/issues/71) |
| garder l'état avant une divergence | `Solver::on_divergence` | — | [DD-029](https://github.com/biface/oxiflow/issues/77) |
| reprendre à partir d'un état | `PrescribedInitialState`, `Scenario::with_t_start` | — | [Calculateurs de contexte](Context-calculators#état-initial-imposé) |
| sauvegarder un résultat entier | `SimulationResult`, `MultiDomainState` (sérialisables) | `serde` | [#67](https://github.com/biface/oxiflow/issues/67) |
| visualiser l'état final | `SimulationResult::write_vtk` | `vtk` | [DT-027](https://github.com/biface/oxiflow/issues/75), [#78](https://github.com/biface/oxiflow/issues/78), [#193](https://github.com/biface/oxiflow/issues/193) |
| lire des données tabulées | `ExternalTabulated::from_hdf5` | `hdf5` | [Calculateurs de contexte](Context-calculators#externaltabulated-1) |
| décrire un domaine | `DomainSpec` avec `MeshSpec`, `ModelSpec`, `BoundaryConditionSpec`, `InitialStateSpec` | `serde` pour lire un fichier | [#108](https://github.com/biface/oxiflow/issues/108) |
| décrire un intégrateur implicite | `IntegratorSpec` | `sparse` | [#108](https://github.com/biface/oxiflow/issues/108) |
| décrire les réglages en temps | `TimeConfiguration`, `StepControl`, `IntegratorKind` (sérialisables) | `serde` | [DT-025](https://github.com/biface/oxiflow/issues/66) |

Les specs sont la forme externe d'objets WHAT et HOW, jamais un objet sérialisé : une `DomainSpec` est consommée une fois pour construire un `Domain`, et un `Domain` reste lui-même non sérialisable. Les calculateurs ne sont pas décrits par une spec : la chaîne d'un calcul se construit dans le code.

---

## Comment oxiflow le résout

### Instantané et reprise

`SimulationSnapshot` contient l'état, l'instant `t`, le nombre de pas, la configuration temporelle, l'étiquette de l'intégrateur et, après un échec, le message d'erreur et le résultat partiel. Tous les champs sont publics : un appelant qui pilote `SteppableSolver::step` dans sa propre boucle construit un instantané quand il le veut, d'où l'absence de méthode `checkpoint()`.

```rust
let snapshot = SimulationSnapshot {
    time_config: time,
    integrator: IntegratorKind::Euler,
    state: run.states.last().unwrap().clone(),
    t: run.t_final().unwrap(),
    n_steps: run.n_steps,
    error: None,
    partial: None,
};
write_snapshot(&snapshot, Path::new("run.bin"), SnapshotFormat::Bincode)?;

// plus tard : reconstruire le scénario, redonner l'état, repartir de son instant
let snapshot = read_snapshot(Path::new("run.bin"), SnapshotFormat::Bincode)?;
let model = PrescribedInitialState::new(Box::new(Decay), snapshot.state.clone());
let resumed = Scenario::single(Box::new(model), Box::new(UniformGrid1D::new(4, 0.0, 1.0)?))
    .with_t_start(snapshot.t);
```

Ce que reproduit le calcul repris (intégrateurs à un pas seulement, instants égaux à l'arrondi près) est détaillé dans [Intégration temporelle](Temporal-integration#reprendre-un-calcul).

### Garder un état divergé

Quand un pas produit un NaN ou un infini (`SolverDivergence`), ou quand la méthode de Newton épuise ses itérations (`NewtonNotConverged`), le solveur appelle `Solver::on_divergence` avec un instantané avant de renvoyer l'erreur ; le champ `error` de l'instantané contient le message, qui ne décrit donc pas toujours une valeur non finie. Par défaut, rien n'est fait. Pour garder l'état, on écrit un petit type de solveur qui implémente `Solver` par la boucle à pas fixe fournie (`solve_fixed_step`), délègue `SteppableSolver::step` à un solveur du crate et surcharge `on_divergence`, typiquement pour écrire l'instantané en `Bincode`, le seul format qui conserve les valeurs non finies :

```rust
struct KeepingEuler;

impl Solver for KeepingEuler {
    fn solve(&self, scenario: &Scenario, config: &SolverConfiguration)
        -> Result<SimulationResult, OxiflowError>
    {
        self.solve_fixed_step(scenario, config)
    }
    fn on_divergence(&self, snapshot: &SimulationSnapshot) {
        let _ = write_snapshot(snapshot, Path::new("diverged.bin"), SnapshotFormat::Bincode);
    }
}

impl SteppableSolver for KeepingEuler {
    fn step(&self, domain: &Domain, chain: &[&dyn ContextCalculator], state: &mut ContextValue,
            history: &[ContextValue], t: f64, dt: f64) -> Result<ContextValue, OxiflowError>
    {
        ForwardEulerSolver.step(domain, chain, state, history, t, dt)
    }
}
```

### Export VTK

Avec la feature `vtk`, `SimulationResult::write_vtk(mesh, path)` écrit le **dernier** état sauvegardé dans une grille non structurée XML (`.vtu`). Les nœuds viennent du maillage, reliés par des cellules segments dans l'ordre des nœuds. Un `ScalarField` donne un tableau, `field` ; un `VectorField` donne un tableau par composante, de `field_0` à `field_{d-1}`, pour que chaque espèce ou chaque champ physique ait sa propre échelle de couleurs dans ParaView ([#193](https://github.com/biface/oxiflow/issues/193)). Les données sont écrites dans l'encodage binaire en ligne de VTK, au bit près, NaN et infinis compris, ce qui permet d'examiner un état divergé. Le fichier est écrit par le crate lui-même, sans dépendance VTK tierce ([#191](https://github.com/biface/oxiflow/issues/191)).

### Un domaine décrit dans un fichier

Avec la feature `serde`, une `DomainSpec` se lit depuis tout format que `serde` prend en charge (les tests du crate utilisent JSON) ; en YAML :

```yaml
id: column
mesh:
  UniformGrid1D: { n_points: 200, x_start: 0.0, x_end: 0.25 }
model:
  Discretized:
    scheme:
      FVUpwind: { velocity: 1.0e-3, diffusion: 1.0e-6, boundary: Truncation }
boundary_conditions:
  - DanckwertsInlet: { dispersion: 1.0e-6, velocity: 1.0e-3, feed_variable: { External: { name: feed } } }
  - DanckwertsOutlet: {}
initial_state: { Uniform: 0.0 }   # facultatif, l'état propre du modèle sinon
```

`Domain::try_from(spec)` construit le maillage une fois et le partage entre le domaine et le schéma de flux, enveloppe le modèle dans un `PrescribedInitialState` quand un état initial est donné, et contrôle le domaine comme le ferait `Scenario::validate`. Ce que couvrent les specs :

| Spec | Variantes |
|---|---|
| `MeshSpec` | `UniformGrid1D { n_points, x_start, x_end }` — les paramètres du constructeur, pas les champs du maillage |
| `ModelSpec` | `Discretized { scheme, name }` : un `DiscretizedModel` sur un schéma de flux |
| `FluxSchemeSpec` | `FVCentered`, `FVUpwind`, `WENO3`, `WENO5`, `Limited`, `Adaptive`, chacun avec sa vitesse, sa diffusion et sa fermeture de stencil (`FluxBoundarySpec::{Truncation, Periodic}`) ; voir [Intégrateurs spatiaux](Spatial-integrators#construire-un-schéma-par-configuration) |
| `BoundaryConditionSpec` | `Dirichlet { region, value }`, `DanckwertsInlet`, `DanckwertsOutlet`, `InjectionInlet { profile }` ; voir [Conditions aux limites](Boundary-conditions#French) |
| `TimeFunctionSpec` | `Constant`, `Profile` (un profil d'injection), `Tabulated { points, interpolation }` |
| `InitialStateSpec` | `Uniform`, `Values` (une par nœud), `Dirac { amount }` (sur le premier nœud) |

Côté HOW, `IntegratorSpec` (feature `sparse`) décrit les trois intégrateurs implicites avec leurs réglages creux et de Newton, et se convertit en `BackwardEulerSolver`, `CrankNicolsonSolver` ou `BDF2Solver` ; il est présenté dans [Architecture](Architecture#dense-ou-creux--un-choix-purement-how). `TimeConfiguration`, `StepControl` et `IntegratorKind` sont sérialisables tels quels.

### Erreurs

| Situation | Erreur |
|---|---|
| fichier d'instantané impossible à écrire ou à lire, échec de sérialisation ou de désérialisation | `Persistence` |
| `write_vtk` : aucun état sauvegardé, maillage qui n'est pas 1D ou vide, état qui n'est pas un champ, taille différente de celle du maillage, fichier impossible à écrire | `Persistence` |
| `Domain::try_from` : paramètres de maillage invalides | `PreconditionFailed` |
| `Domain::try_from` : valeur de bord tabulée avec moins de deux points ou des instants non ordonnés | `ExternalData` |
| `Domain::try_from` : état initial sans une valeur par nœud | `InvalidDomain` |

---

## Limites

- **L'état final seulement, en 1D.** `write_vtk` exporte le dernier état sauvegardé d'un résultat mono-domaine, sur un maillage 1D ; les maillages 2D et 3D viennent avec [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11].
- **Un domaine par spec.** Une `DomainSpec` décrit un domaine ; un scénario multi-domaines, ses couplages et ses calculateurs s'assemblent dans le code.
- **Composants du crate seulement.** `CompositeModel`, les modèles définis hors du crate, les fonctions du temps sous forme d'expression et la fermeture `GhostCell` (qui porte les conditions aux limites du domaine par position) n'ont pas de spec ; la description explicite des fonctions relève de [DD-072](https://github.com/biface/oxiflow/issues/215), à [v0.20.0](https://github.com/biface/oxiflow/milestone/19) [J20], et `GhostCell` est à revoir avec [DD-051](https://github.com/biface/oxiflow/issues/152).
- **Pas d'historique dans un instantané.** BDF2 repart sur son pas d'amorçage.

## Pour aller plus loin

- [Calculateurs de contexte](Context-calculators#état-initial-imposé) — `PrescribedInitialState` et `ExternalTabulated::from_hdf5`
- [Intégration temporelle](Temporal-integration#reprendre-un-calcul) — ce que reproduit un calcul repris
- [Conditions aux limites](Boundary-conditions#French) — les conditions derrière `BoundaryConditionSpec`
- [Intégrateurs spatiaux](Spatial-integrators#construire-un-schéma-par-configuration) — `FluxSchemeSpec`
- [Architecture](Architecture#French) — la séparation entre WHAT et HOW que suivent les specs
