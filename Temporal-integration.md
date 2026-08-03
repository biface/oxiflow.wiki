<a name="English"></a>
# Temporal integration

🇬🇧 English | [🇫🇷 Français](#French)

This page covers the one `IntegratorKind` variant that is neither explicit nor implicit: it does not evaluate `f` itself at all, it *composes* other, already-existing integrators across a single outer step. Orthogonal to [Explicit solvers](Explicit-solvers) and [Implicit solvers](Implicit-solvers) (the schemes being composed) and to [Solving machinery](Solving-machinery) (Newton/sparse dispatch, which live one level below, inside whichever implicit sub-solver is chosen).

## Documents

- [IMEX — Strang operator splitting](#imex--strang-operator-splitting)

---

<a name="imex--strang-operator-splitting"></a>
## IMEX — Strang operator splitting

### Narrative

oxiflow's canonical form already names two separate contributions to $\partial u/\partial t$:

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

Some problems are best served by integrating each contribution with a *different* method rather than forcing both through the same one — a fast, cheap explicit scheme for a well-behaved term, an implicit scheme (with its per-step solve, see [Implicit solvers](Implicit-solvers)) for a stiff one. `OperatorSplittingSolver` composes $n \ge 2$ such contributions, each carrying its own full `Domain` (mesh, boundary conditions, model — not just a bare model, since [`SteppableSolver::step`](Explicit-solvers) always reads `domain.model`) and its own sub-solver, sharing one state between them.

This is **temporal** coupling, not the spatial coupling covered by `CouplingOperator` (INV-3, cross-domain, asymmetric source → target at an interface) — `OperatorSplittingSolver` composes contributions *within a single domain's own state*, in sequence, not across domains.

**v1 scope.** Only one-step sub-solvers (`history_depth() == 0`) are accepted — validated at construction, not discovered later at a random step. `SplittingScheme::Strang` is the only implemented and tested variant; `SplittingScheme::LieTrotter` (order 1, simpler sequential composition) is reserved but rejected at construction — a real second scheme has no concrete consumer yet, so it stays unimplemented rather than shipped untested.

### Formulation

For $n=2$ (the ergonomic `OperatorSplittingSolver::strang` constructor), writing $\Phi_1$/$\Phi_2$ for the two contributions' own single-step update:

$$u^{n+1} = \Phi_1\!\left(\tfrac{\Delta t}{2}\right) \circ \Phi_2(\Delta t) \circ \Phi_1\!\left(\tfrac{\Delta t}{2}\right)(u^n)$$

— a half-step of $\Phi_1$, a full step of $\Phi_2$, then a half-step of $\Phi_1$ again, applied right-to-left as with any function composition. Generalised to $n \ge 2$ operators, the same palindromic (symmetric) structure extends outward:

$$\Phi_1\!\left(\tfrac{\Delta t}{2}\right) \circ \cdots \circ \Phi_{n-1}\!\left(\tfrac{\Delta t}{2}\right) \circ \Phi_n(\Delta t) \circ \Phi_{n-1}\!\left(\tfrac{\Delta t}{2}\right) \circ \cdots \circ \Phi_1\!\left(\tfrac{\Delta t}{2}\right)$$

The symmetry (forward half-steps, one full step, the same half-steps undone in reverse order) is exactly what buys a full order of accuracy over the simpler `LieTrotter` sequence (full step of each operator, once, in order) — the same "cancel the leading-order error by symmetry" idea already familiar from Crank-Nicolson averaging both ends of a step (see [Implicit solvers](Implicit-solvers)), applied here to composing whole integrators rather than to a single derivative evaluation.

### Flow

```mermaid
flowchart LR
    A["u^n"] --> B["Φ1.step(Δt/2)\n(forward)"]
    B --> C["Φ2.step(Δt)\n(full)"]
    C --> D["Φ1.step(Δt/2)\n(reverse)"]
    D --> E["u^n+1"]
```

![Strang splitting's palindromic composition](strang-splitting.svg)

### Stability and accuracy

`SplittingScheme::Strang` is order 2 in the splitting itself; `LieTrotter` would be order 1 — this is *independent* of whichever order each sub-solver has on its own. Overall accuracy is therefore capped by the least accurate of: the splitting scheme, and each individual $\Phi_i$. Stability likewise composes from the sub-solvers' own properties (see [Explicit solvers](Explicit-solvers) and [Implicit solvers](Implicit-solvers) for each): pairing a stiff-but-bounded implicit operator with a CFL-restricted explicit one does not remove the explicit operator's own CFL restriction on `dt` — splitting changes *how* the contributions are combined, not the stability limits each one already has individually.

### Divergence behaviour — a known gap

`OperatorSplittingSolver::solve` calls `check_finite(&u, t_next)?` after every outer step, exactly like every other fixed-step solver — but, unlike every other solver on this wiki, it does **not** construct a `SimulationSnapshot` or call `self.on_divergence()` before propagating the error. `Solver::on_divergence()` defaults to a no-op, so this is not a crash — but it is a real, silent inconsistency: a divergent run here returns `OxiflowError::SolverDivergence` with no partial-trajectory snapshot for the caller to inspect, unlike Euler, RK4, DoPri45, Backward Euler, Crank-Nicolson, and BDF2, all of which build one. Worth fixing to match the rest of the codebase, not yet done.

### Cost

One outer step costs a half-step of every operator but the last, a full step of the last, then a half-step of every operator but the last again in reverse — for $n=2$, three sub-solver invocations total (two half-steps of $\Phi_1$, one full step of $\Phi_2$) rather than two. Each sub-solver invocation costs whatever that solver costs on its own (one `f` evaluation for an explicit half/full step, a full Newton loop for an implicit one — see the respective pages). The splitting itself adds no algorithmic cost beyond sequencing; the overhead is entirely the extra half-step evaluations the symmetric structure requires.

### oxiflow abstraction layer

`SplitOperator` (`domain` + `solver: Box<dyn SteppableSolver>`) is the unit of composition; `OperatorSplittingSolver::new` validates at construction (at least 2 operators, every sub-solver's `history_depth() == 0`, `LieTrotter` rejected) rather than failing later at an arbitrary step. `OperatorSplittingSolver::strang` is the ergonomic $n=2$ constructor matching the formulation above. `OperatorSplittingSolver` implements `Solver` only, not `SteppableSolver` — its own fixed-step loop deliberately mirrors `solve_fixed_step`'s shape (see [Explicit solvers](Explicit-solvers)) without reusing it directly, the same posture DoPri45 takes for its own reasons (see [Explicit solvers](Explicit-solvers)). `IntegratorKind::Imex` is its label — excluded from `is_explicit()` (neither purely explicit nor purely implicit); no `IntegratorSpec` variant exists for it.

---

<a name="French"></a>
# Intégration temporelle

[🇬🇧 English](#English) | 🇫🇷 Français

Cette page couvre l'unique variante d'`IntegratorKind` qui n'est ni explicite ni implicite : elle n'évalue jamais `f` elle-même, elle *compose* d'autres intégrateurs déjà existants sur un seul pas externe. Orthogonale aux [Solveurs explicites](Explicit-solvers) et [Solveurs implicites](Implicit-solvers) (les schémas composés) et à la [Machinerie de résolution](Solving-machinery) (Newton/dispatch creux, qui vivent un niveau plus bas, à l'intérieur de quel que soit le sous-solveur implicite choisi).

## Documents

- [IMEX — découpage d'opérateurs de Strang](#imex--découpage-dopérateurs-de-strang)

---

<a name="imex--découpage-dopérateurs-de-strang"></a>
## IMEX — découpage d'opérateurs de Strang

### Récit

La forme canonique d'oxiflow nomme déjà deux contributions distinctes à $\partial u/\partial t$ :

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

Certains problèmes sont mieux servis en intégrant chaque contribution avec une méthode *différente* plutôt qu'en forçant les deux à passer par la même — un schéma explicite rapide et peu coûteux pour un terme bien conditionné, un schéma implicite (avec sa résolution par pas, voir les [Solveurs implicites](Implicit-solvers)) pour un terme raide. `OperatorSplittingSolver` compose $n \ge 2$ contributions de ce type, chacune portant son propre `Domain` complet (maillage, conditions aux limites, modèle — pas seulement un modèle nu, puisque [`SteppableSolver::step`](Explicit-solvers) lit toujours `domain.model`) et son propre sous-solveur, partageant un seul état entre eux.

C'est un couplage **temporel**, pas le couplage spatial couvert par `CouplingOperator` (INV-3, inter-domaines, source → cible asymétrique à une interface) — `OperatorSplittingSolver` compose des contributions *au sein de l'état d'un seul domaine*, en séquence, pas entre domaines.

**Périmètre v1.** Seuls les sous-solveurs à un seul pas (`history_depth() == 0`) sont acceptés — validé à la construction, pas découvert plus tard à un pas quelconque. `SplittingScheme::Strang` est la seule variante implémentée et testée ; `SplittingScheme::LieTrotter` (ordre 1, composition séquentielle plus simple) est réservée mais rejetée à la construction — un véritable second schéma n'a pas encore de consommateur concret, donc il reste non implémenté plutôt que livré non testé.

### Formulation

Pour $n=2$ (le constructeur ergonomique `OperatorSplittingSolver::strang`), en notant $\Phi_1$/$\Phi_2$ la mise à jour propre à un seul pas de chacune des deux contributions :

$$u^{n+1} = \Phi_1\!\left(\tfrac{\Delta t}{2}\right) \circ \Phi_2(\Delta t) \circ \Phi_1\!\left(\tfrac{\Delta t}{2}\right)(u^n)$$

— un demi-pas de $\Phi_1$, un pas complet de $\Phi_2$, puis à nouveau un demi-pas de $\Phi_1$, appliqués de droite à gauche comme toute composition de fonctions. Généralisée à $n \ge 2$ opérateurs, la même structure palindromique (symétrique) s'étend vers l'extérieur :

$$\Phi_1\!\left(\tfrac{\Delta t}{2}\right) \circ \cdots \circ \Phi_{n-1}\!\left(\tfrac{\Delta t}{2}\right) \circ \Phi_n(\Delta t) \circ \Phi_{n-1}\!\left(\tfrac{\Delta t}{2}\right) \circ \cdots \circ \Phi_1\!\left(\tfrac{\Delta t}{2}\right)$$

La symétrie (demi-pas aller, un pas complet, les mêmes demi-pas défaits en ordre inverse) est exactement ce qui achète un ordre de précision complet par rapport à la séquence `LieTrotter` plus simple (un pas complet de chaque opérateur, une fois, dans l'ordre) — la même idée "annuler l'erreur dominante par symétrie" déjà rencontrée avec le moyennage de Crank-Nicolson aux deux extrémités d'un pas (voir les [Solveurs implicites](Implicit-solvers)), appliquée ici à la composition d'intégrateurs entiers plutôt qu'à une seule évaluation de dérivée.

### Déroulement

```mermaid
flowchart LR
    A["u^n"] --> B["Φ1.step(Δt/2)\n(aller)"]
    B --> C["Φ2.step(Δt)\n(complet)"]
    C --> D["Φ1.step(Δt/2)\n(retour)"]
    D --> E["u^n+1"]
```

![Composition palindromique du découpage de Strang](strang-splitting.svg)

### Stabilité et précision

`SplittingScheme::Strang` est d'ordre 2 dans le découpage lui-même ; `LieTrotter` serait d'ordre 1 — ceci est *indépendant* de l'ordre propre de chaque sous-solveur. La précision globale est donc plafonnée par le moins précis parmi : le schéma de découpage, et chaque $\Phi_i$ individuel. La stabilité se compose de même à partir des propriétés propres des sous-solveurs (voir les [Solveurs explicites](Explicit-solvers) et [Solveurs implicites](Implicit-solvers) pour chacun) : associer un opérateur implicite raide-mais-borné à un opérateur explicite restreint par la CFL ne supprime pas la restriction CFL propre de l'opérateur explicite sur `dt` — le découpage change *comment* les contributions sont combinées, pas les limites de stabilité que chacune possède déjà individuellement.

### Comportement de divergence — un écart connu

`OperatorSplittingSolver::solve` appelle `check_finite(&u, t_next)?` après chaque pas externe, exactement comme tout autre solveur à pas fixe — mais, contrairement à tout autre solveur de ce wiki, il ne construit **pas** de `SimulationSnapshot` et n'appelle pas `self.on_divergence()` avant de propager l'erreur. `Solver::on_divergence()` a un comportement par défaut sans effet, donc ce n'est pas un plantage — mais c'est une incohérence réelle et silencieuse : une exécution divergente ici retourne `OxiflowError::SolverDivergence` sans aucun instantané de trajectoire partielle à inspecter pour l'appelant, contrairement à Euler, RK4, DoPri45, Backward Euler, Crank-Nicolson et BDF2, qui en construisent tous un. À corriger pour s'aligner sur le reste du code, pas encore fait.

### Coût

Un pas externe coûte un demi-pas de chaque opérateur sauf le dernier, un pas complet du dernier, puis à nouveau un demi-pas de chaque opérateur sauf le dernier en ordre inverse — pour $n=2$, trois invocations de sous-solveur au total (deux demi-pas de $\Phi_1$, un pas complet de $\Phi_2$) plutôt que deux. Chaque invocation de sous-solveur coûte ce que ce solveur coûte par lui-même (une évaluation de `f` pour un demi/pas complet explicite, une boucle de Newton complète pour un implicite — voir les pages respectives). Le découpage lui-même n'ajoute aucun coût algorithmique au-delà du séquencement ; le surcoût vient entièrement des évaluations de demi-pas supplémentaires qu'exige la structure symétrique.

### Couche d'abstraction oxiflow

`SplitOperator` (`domain` + `solver: Box<dyn SteppableSolver>`) est l'unité de composition ; `OperatorSplittingSolver::new` valide à la construction (au moins 2 opérateurs, `history_depth() == 0` pour chaque sous-solveur, `LieTrotter` rejeté) plutôt que d'échouer plus tard à un pas quelconque. `OperatorSplittingSolver::strang` est le constructeur ergonomique pour $n=2$ correspondant à la formulation ci-dessus. `OperatorSplittingSolver` n'implémente que `Solver`, pas `SteppableSolver` — sa propre boucle à pas fixe reproduit délibérément la forme de `solve_fixed_step` (voir les [Solveurs explicites](Explicit-solvers)) sans la réutiliser directement, la même posture que DoPri45 adopte pour ses propres raisons (voir les [Solveurs explicites](Explicit-solvers)). `IntegratorKind::Imex` est son étiquette — exclue d'`is_explicit()` (ni purement explicite, ni purement implicite) ; aucune variante `IntegratorSpec` n'existe pour elle.
