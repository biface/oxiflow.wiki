<a name="English"></a>
# Solving machinery

🇬🇧 English | [🇫🇷 Français](#French)

This page covers the machinery that resolves the algebraic system a single **implicit** time step produces — orthogonal to *how time advances* ([Temporal integration](Temporal-integration)) and to *how space is discretised* ([Spatial integrators](Spatial-integrators)). The resolution chain for one implicit step is:

```
implicit time step → Newton iteration → linear solve (dense or sparse)
```

Both topics below exist purely at that third, HOW-only layer: neither has a `IntegratorKind` variant of its own, and neither is ever invoked outside an implicit solver's step.

## Documents

- [Newton iteration](#newton-iteration)
- [Dense/sparse linear dispatch](#densesparse-linear-dispatch)

---

<a name="newton-iteration"></a>
## Newton iteration

### Narrative

`BackwardEulerSolver`, `CrankNicolsonSolver`, and `BDF2Solver` each reduce their implicit step to the same shape: find `u` solving `g(u) = 0`, where `g` folds in everything already known (the previous state(s), the step size, the `θ`/BDF2 weighting) alongside the still-unknown `f(u) = compute_physics(u)`. Before v0.7.0 (DD-044), every implicit step performed exactly **one** correction with a frozen Jacobian — exact when `f` is affine in `u`, only a first-order approximation otherwise, with no way to know which case applied. `solver::methods::newton` replaces that single correction with a genuinely iterated loop, shared identically by all three integrators.

### Formulation

Every consumer's implicit equation reduces to:

$$g(u) = \alpha (u - u^{*}) - c \cdot f(u)$$

where $u^{*}$ folds in every term that does not depend on the unknown $u$, computed once by the caller before the loop starts:

| Integrator | $\alpha$ | $c$ | $u^{*}$ |
|---|---|---|---|
| Backward Euler ($\theta=1$) / Crank-Nicolson ($\theta=0.5$) | $1$ | $\theta\,\Delta t$ | $u^n + \Delta t(1-\theta)f(u^n)$ |
| BDF2 | $3/2$ | $\Delta t$ | $\dfrac{4u^n - u^{n-1}}{3}$ |

Each Newton iterate applies a linearised correction:

$$\left[\alpha I - c\,J_f\right]\,\delta u = -g(u), \qquad u \leftarrow u + \delta u$$

with $J_f = \partial f/\partial u$ (from `finite_difference_jacobian` or its banded equivalent). Convergence is tested, after each correction, against one of three criteria (`NewtonConvergence`):

- **`ResidualOnly`**: $\lVert g(u)\rVert < \text{tol}_\text{abs} + \text{tol}_\text{rel}\lVert u\rVert$ — cheapest, since $f(u)$ is already evaluated to build the next correction.
- **`CombinedOr`**: residual **or** correction norm $\lVert\delta u\rVert$ satisfies the tolerance.
- **`CombinedAnd`**: both must — the strictest.

**What `tol_abs`/`tol_rel` are for.** These two numbers are not free-floating configuration knobs — they serve two purposes at once: an **exit criterion**, so the loop stops instead of iterating uselessly once a correction no longer changes anything that matters; and a **numerical-coherence gauge**, so that "no longer changes anything that matters" is judged against the physical model actually being resolved, not against an arbitrary constant.

The split explains why there are two terms, not one. `tol_rel * ||u||` scales the criterion to the magnitude of the state itself — a criterion tested against a fixed absolute number alone would demand the same precision whether `u` sits around `1` or around `10⁶`, which is meaningless: what matters is precision *relative to the quantity being solved for*. `tol_abs` alone exists for the opposite edge case — when `u` itself sits near zero, a purely relative criterion (`tol_rel * ||u||` collapsing toward zero) would either never be satisfied or would demand an arbitrarily tiny absolute correction that the surrounding computation cannot actually deliver. Together, `tol_abs + tol_rel * ||u||` keeps the stopping point numerically meaningful across the whole range of `u` the physical model can produce.

That last point — what the surrounding computation can actually deliver — is also why the same pair cannot simply be tightened without limit: `finite_difference_jacobian`'s central-difference perturbation floors the achievable precision (catastrophic cancellation on stiff affine problems, `λ = 1e4` in the regression tests), so an unreasonably tight `tol_abs` would make the loop chase a correction the Jacobian itself cannot resolve accurately enough to produce — exhausting `max_iterations` on floating-point noise rather than converging. This is exactly why `stiff_jacobian_convergence()` exists as a separate, explicitly named tolerance pair rather than tightening the general-purpose default.

In practice, the pair is set in one of three ways, in order of precedence:

1. **Explicit, via the builder** — `solver.with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs, tol_rel })`. Whatever the caller passes is used verbatim; nothing here is inferred from the problem.
2. **`NewtonConvergence::default()`** — `ResidualOnly { tol_abs: 1e-8, tol_rel: 1e-6 }`, used when a solver is built via the generic Newton-loop path with no explicit convergence call. A reasonable starting point, not tuned to any specific problem.
3. **`stiff_jacobian_convergence()`** — `ResidualOnly { tol_abs: 1e-5, tol_rel: 1e-6 }`, used internally by `theta_method_step`/`bdf2_step` and by the implicit solvers' own zero-config constructors (`BackwardEulerSolver::new()` and siblings, with no builder calls at all) — the looser `tol_abs` matching the precision floor described above. `NewtonConvergence::default()` is left untouched at its stricter value for callers who configure the loop explicitly; only the zero-config path substitutes this looser, explicitly named tolerance.

### Flow

```mermaid
flowchart TD
    A["u ← u₀, evaluate f(u), J_f(u)"] --> B["residual g(u)"]
    B --> C["linear_correction:\n(αI − cJ_f)δu = −g(u)"]
    C --> D["u ← u + δu"]
    D --> E{"converged?\n(NewtonConvergence)"}
    E -->|yes| F["return u"]
    E -->|no, iterations left| G{"JacobianStrategy"}
    G -->|ModifiedFrozen| B
    G -->|FullNewton| H["re-evaluate J_f(u)"] --> B
    G -->|StagnationCheck, stagnating| H
    G -->|StagnationCheck, not stagnating| B
    E -->|no, budget exhausted| I["OxiflowError::NewtonNotConverged"]
```

![Newton-Raphson tangent-line convergence](newton-iteration.svg)

### Convergence behaviour

Three Jacobian refresh strategies (`JacobianStrategy`) trade robustness against cost:

- **`ModifiedFrozen`** (default) — Jacobian evaluated once, at the initial guess, reused for every correction. Matches the pre-DD-044 behaviour as a special case, not a separate code path.
- **`FullNewton`** — re-evaluated at every iterate. Most robust on strongly nonlinear problems (quadratic local convergence), at the cost of one Jacobian evaluation per iteration.
- **`ModifiedWithStagnationCheck { stagnation_ratio }`** — reuses the frozen Jacobian while the residual shrinks acceptably; refreshes only once `residual_norm_k / residual_norm_{k-1} > stagnation_ratio`.

For an affine `f`, a single `ModifiedFrozen` correction is already exact (up to floating-point rounding) — the loop's post-correction residual sits at machine precision and passes any reasonable tolerance on the first pass. This is never special-cased in the code: affine-ness is inferred for free from the residual itself, not tracked as a property of the model (which would leak a WHAT-side fact into the HOW-side loop).

### Divergence behaviour

If `max_iterations` is exhausted without satisfying `params.convergence`, `solve` returns `OxiflowError::NewtonNotConverged { iterations, residual }` rather than silently returning a first-order-accurate value. This is a deliberate behavioural change from the pre-DD-044 single-correction path, which never checked convergence and so could never fail this way: calling the new loop with the historical defaults (`max_iterations = 1`, `ModifiedFrozen`) reproduces the exact same numeric result on every affine regression case, but now surfaces an explicit error instead of a silent approximation on a genuinely nonlinear model. The fix for a caller hitting this is to widen `max_iterations` or relax the tolerance — not to suppress the error.

### Algorithmic cost

Per iteration: one $f(u)$ evaluation (always), one linear solve (always, dense or sparse per the [dispatch below](#densesparse-linear-dispatch)), and a Jacobian evaluation *only* when the strategy calls for it. `FullNewton` pays a full Jacobian assembly every iteration — for `finite_difference_jacobian`, that is $O(n)$ perturbation evaluations for a dense $n\times n$ system, or bandwidth-limited for the sparse path. `ModifiedFrozen` pays that cost exactly once, trading iteration count (more iterations to reach the same tolerance on a nonlinear problem) for per-iteration cost. `ModifiedWithStagnationCheck` sits between the two, paying the refresh only when progress actually slows.

### oxiflow abstraction layer

`solver::methods::newton` knows nothing about `Domain`, `ContextCalculator`, `Mesh`, or `faer` — `solve` is parameterised over caller-supplied closures for $f(u)$ and $J_f$, and over `&dyn LinearSolver` for the correction step, which is exactly what keeps it agnostic to the dense/sparse choice below. `residual`/`linear_correction`/`solve` are `pub(crate)` — never called directly by user code. The public surface is `NewtonConvergence`, `JacobianStrategy`, and the three builders exposed on every implicit solver:

```rust
solver
    .with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs: 1e-8, tol_rel: 1e-6 })
    .with_jacobian_strategy(JacobianStrategy::ModifiedWithStagnationCheck { stagnation_ratio: 0.9 })
    .with_max_newton_iterations(20);
```

Reached, at the integrator level, via `theta_method_step_newton` (Backward Euler/Crank-Nicolson) and `bdf2_step_newton` (BDF2) — `BDF2Solver`'s startup/bootstrap step is the one exception, unconditionally using the older non-configurable `theta_method_step` path.

---

<a name="densesparse-linear-dispatch"></a>
## Dense/sparse linear dispatch

### Narrative

Every Newton correction — and every pre-DD-044 single correction — ends in the same place: a linear system to solve. Two backends exist behind one choice, made explicitly by the caller, never inferred from problem size on its own: `LinearSolver` (dense, `nalgebra` LU — the default, appropriate for the small systems implicit integrators produce before large discretisations) and `SparseLinearSolver` (sparse, `faer` LU, arriving with DD-043 for the large banded systems a fine spatial mesh eventually produces). They are siblings, not one extending the other — `faer`'s sparse column matrix is structurally incompatible with `nalgebra::DMatrix` without a conversion that would erase the memory benefit sparsity exists to provide in the first place (the same non-inheritance posture as `FluxDivergenceOperator`/`DiscreteOperator`).

Selection is wired through three builders on `BackwardEulerSolver`/`CrankNicolsonSolver`:

```rust
solver
    .with_sparse_solver(Box::new(FaerSparseSolver))
    .with_jacobian_bandwidth(scheme.stencil_radius()) // from the spatial scheme, DD-039
    .with_sparse_threshold(100);                      // default
```

With no `sparse_solver` configured, the dense path is taken unconditionally — there is nothing to hand the sparse dispatch. `jacobian_bandwidth` is asserted by the caller from the spatial scheme's own `stencil_radius()` (see [Spatial integrators](Spatial-integrators)); it is never read back from a `PhysicalModel` — bandwidth is a property of the numerical scheme in use, not of the physics (DD-043, amendment 1).

### Formulation

The dense path solves `A·x = b` directly via LU decomposition (`nalgebra`). The sparse path assembles the Jacobian in banded form using a Curtis–Powell–Reid (CPR) graph-colouring scheme: columns whose bands `[j−k, j+k]` never overlap are perturbed together in a single finite-difference evaluation, cutting the number of perturbation evaluations from $n$ (dense) to $2k+1$ (banded) — independent of $n$:

$$\text{colors} = 2k+1, \qquad \text{columns of colour } c = \{c, c+(2k+1), c+2(2k+1), \dots\}$$

The assembled system for the theta-method step is $\left[I - \theta\,\Delta t\,J\right]\delta u = \Delta t\,f(u^n)$, solved once via `SparseLinearSolver::solve` (`faer`'s own sparse LU, `sp_lu()`).

### Flow

```mermaid
flowchart TD
    A["step() called"] --> B{"sparse_solver\nconfigured?"}
    B -->|no| C["theta_method_step_newton\n(dense, iterated)"]
    B -->|yes| D["theta_method_step_adaptive"]
    D --> E{"n > sparse_threshold\n&& bandwidth is Some?"}
    E -->|no| F["theta_method_step\n(dense, single correction)"]
    E -->|yes| G["banded_jacobian_entries\n(CPR colouring)"] --> H["SparseLinearSolver::solve\n(faer sp_lu)"]
```

![Dense vs. banded Jacobian sparsity pattern](dense-vs-banded.svg)

### Convergence and accuracy behaviour — a known gap

**Neither branch of `theta_method_step_adaptive` goes through the iterated Newton loop.** Whether the sparse path is actually taken (`n > sparse_threshold` and a bandwidth configured) or it falls back to the dense path, both call `theta_method_step` — the pre-DD-044, single-correction function — never `theta_method_step_newton`. Concretely: configuring a `sparse_solver` at all silently forfeits Newton iteration, on both its branches, regardless of whether the system actually ends up solved sparse or dense. This is a genuine, documented gap (DD-043/DD-044 composition), not an oversight discovered here: single-correction accuracy is exact for an affine `f`, but only first-order-accurate for a genuinely nonlinear one — with no `NewtonNotConverged` ever raised to signal it, since the single-correction path never checks convergence at all. Configuring sparse dispatch on a nonlinear model today means accepting this accuracy trade-off; there is currently no way to get both sparse dispatch and iterated Newton in the same step.

### Cost

Per Jacobian assembly: the dense path pays $n$ finite-difference evaluations (one perturbation per column); the banded path pays $2k+1$ (independent of $n$) via CPR colouring — a substantial saving whenever $k \ll n$. Per linear solve: dense LU is $O(n^3)$ in general; banded/sparse LU (`faer`) exploits the band structure, with cost scaling with $n$ and $k$ rather than $n$ alone. The `sparse_threshold` (default 100) exists precisely because the sparse path's fixed overheads (triplet assembly, `faer` conversions) are not worth paying below some system size — the crossover point is a tuning knob, not a fixed architectural constant.

### oxiflow abstraction layer

`LinearSolver` (`solver::linear`) and `SparseLinearSolver` (`solver::sparse`, `#[cfg(feature = "sparse")]` only — zero overhead without the feature) are the two public traits; `NalgebraDenseSolver` and `FaerSparseSolver` their respective default implementations. `theta_method_step_adaptive`, `banded_jacobian_entries`, and `theta_method_step` itself are `pub(crate)` — reached only through the three builders above, never called directly.

**Verification status.** `solver::sparse` was written without a working Rust toolchain able to resolve `faer`'s own dependency graph in this environment — the exact `faer` 0.24 API surface (`SparseColMat::try_new_from_triplets`, `Triplet`, `sp_lu()`'s error type) is transcribed from documentation and general familiarity, not confirmed against a real compile. Treat this module's exact method signatures as provisional until validated by the person's own toolchain (`cargo build --features sparse`).

---

<a name="French"></a>
# Machinerie de résolution

[🇬🇧 English](#English) | 🇫🇷 Français

Cette page couvre la machinerie qui résout le système algébrique produit par un seul pas de temps **implicite** — orthogonale à *comment le temps avance* ([Intégration temporelle](Temporal-integration)) et à *comment l'espace est discrétisé* ([Intégrateurs spatiaux](Spatial-integrators)). La chaîne de résolution d'un pas implicite est :

```
pas de temps implicite → itération de Newton → résolution linéaire (dense ou creuse)
```

Les deux sujets ci-dessous existent uniquement à cette troisième couche, purement HOW : ni l'un ni l'autre n'a de variante `IntegratorKind` propre, et ni l'un ni l'autre n'est jamais invoqué en dehors du pas d'un solveur implicite.

## Documents

- [Itération de Newton](#itération-de-newton)
- [Dispatch linéaire dense/creux](#dispatch-linéaire-densecreux)

---

<a name="itération-de-newton"></a>
## Itération de Newton

### Récit

`BackwardEulerSolver`, `CrankNicolsonSolver` et `BDF2Solver` réduisent chacun leur pas implicite à la même forme : trouver `u` tel que `g(u) = 0`, où `g` regroupe tout ce qui est déjà connu (le(s) état(s) précédent(s), le pas de temps, la pondération `θ`/BDF2) aux côtés du `f(u) = compute_physics(u)` encore inconnu. Avant v0.7.0 (DD-044), chaque pas implicite effectuait exactement **une** correction avec un jacobien figé — exacte lorsque `f` est affine en `u`, une simple approximation au premier ordre sinon, sans aucun moyen de savoir quel cas s'appliquait. `solver::methods::newton` remplace cette correction unique par une boucle réellement itérée, partagée à l'identique par les trois intégrateurs.

### Formulation

L'équation implicite de chaque consommateur se réduit à :

$$g(u) = \alpha (u - u^{*}) - c \cdot f(u)$$

où $u^{*}$ regroupe tous les termes indépendants de l'inconnue $u$, calculés une seule fois par l'appelant avant que la boucle ne démarre :

| Intégrateur | $\alpha$ | $c$ | $u^{*}$ |
|---|---|---|---|
| Backward Euler ($\theta=1$) / Crank-Nicolson ($\theta=0.5$) | $1$ | $\theta\,\Delta t$ | $u^n + \Delta t(1-\theta)f(u^n)$ |
| BDF2 | $3/2$ | $\Delta t$ | $\dfrac{4u^n - u^{n-1}}{3}$ |

Chaque itération de Newton applique une correction linéarisée :

$$\left[\alpha I - c\,J_f\right]\,\delta u = -g(u), \qquad u \leftarrow u + \delta u$$

avec $J_f = \partial f/\partial u$ (issu de `finite_difference_jacobian` ou de son équivalent bande). La convergence est testée, après chaque correction, selon l'un de trois critères (`NewtonConvergence`) :

- **`ResidualOnly`** : $\lVert g(u)\rVert < \text{tol}_\text{abs} + \text{tol}_\text{rel}\lVert u\rVert$ — le moins coûteux, puisque $f(u)$ est déjà évalué pour construire la correction suivante.
- **`CombinedOr`** : le résidu **ou** la norme de correction $\lVert\delta u\rVert$ satisfait la tolérance.
- **`CombinedAnd`** : les deux doivent la satisfaire — le plus strict.

**À quoi servent `tol_abs`/`tol_rel`.** Ces deux nombres ne sont pas de simples réglages libres — ils remplissent deux rôles à la fois : un **critère de sortie**, pour que la boucle s'arrête au lieu d'itérer inutilement une fois qu'une correction ne change plus rien qui compte ; et une **jauge de cohérence numérique**, pour que « ne change plus rien qui compte » soit jugé par rapport au modèle physique réellement résolu, pas par rapport à une constante arbitraire.

Cette séparation explique pourquoi il y a deux termes, pas un seul. `tol_rel * ||u||` met à l'échelle le critère par rapport à la grandeur de l'état lui-même — un critère testé contre un seul nombre absolu fixe exigerait la même précision que `u` soit de l'ordre de `1` ou de `10⁶`, ce qui n'a pas de sens : ce qui compte, c'est la précision *relative à la grandeur qu'on résout*. `tol_abs` seul existe pour le cas limite inverse — quand `u` lui-même est proche de zéro, un critère purement relatif (`tol_rel * ||u||` s'effondrant vers zéro) ne serait soit jamais satisfait, soit exigerait une correction absolue arbitrairement petite que le calcul environnant ne peut pas réellement fournir. Ensemble, `tol_abs + tol_rel * ||u||` garde le point d'arrêt numériquement significatif sur toute la plage de `u` que le modèle physique peut produire.

Ce dernier point — ce que le calcul environnant peut réellement fournir — explique aussi pourquoi cette même paire ne peut pas simplement être resserrée sans limite : la perturbation par différences centrées de `finite_difference_jacobian` plafonne la précision atteignable (annulation catastrophique sur les problèmes affines raides, `λ = 1e4` dans les tests de régression), si bien qu'un `tol_abs` déraisonnablement serré ferait courir la boucle après une correction que le jacobien lui-même ne peut pas résoudre avec assez de précision pour la produire — épuisant `max_iterations` sur du bruit flottant plutôt que de converger. C'est exactement pourquoi `stiff_jacobian_convergence()` existe comme une paire de tolérance distincte et explicitement nommée, plutôt que de resserrer la valeur par défaut à usage général.

En pratique, la paire est fixée de l'une de ces trois façons, par ordre de priorité :

1. **Explicitement, via le builder** — `solver.with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs, tol_rel })`. Ce que l'appelant fournit est utilisé tel quel ; rien n'est déduit du problème ici.
2. **`NewtonConvergence::default()`** — `ResidualOnly { tol_abs: 1e-8, tol_rel: 1e-6 }`, utilisé quand un solveur est construit via le chemin générique de la boucle de Newton sans appel explicite de convergence. Un point de départ raisonnable, non ajusté à un problème particulier.
3. **`stiff_jacobian_convergence()`** — `ResidualOnly { tol_abs: 1e-5, tol_rel: 1e-6 }`, utilisé en interne par `theta_method_step`/`bdf2_step` et par les constructeurs zéro-configuration des solveurs implicites eux-mêmes (`BackwardEulerSolver::new()` et ses frères, sans aucun appel de builder) — le `tol_abs` plus lâche correspondant exactement au plancher de précision décrit ci-dessus. `NewtonConvergence::default()` reste inchangée à sa valeur plus stricte pour les appelants qui configurent la boucle explicitement ; seul le chemin zéro-configuration substitue cette tolérance plus lâche, explicitement nommée.

### Déroulement

```mermaid
flowchart TD
    A["u ← u₀, évalue f(u), J_f(u)"] --> B["résidu g(u)"]
    B --> C["linear_correction :\n(αI − cJ_f)δu = −g(u)"]
    C --> D["u ← u + δu"]
    D --> E{"convergé ?\n(NewtonConvergence)"}
    E -->|oui| F["retourne u"]
    E -->|non, itérations restantes| G{"JacobianStrategy"}
    G -->|ModifiedFrozen| B
    G -->|FullNewton| H["réévalue J_f(u)"] --> B
    G -->|StagnationCheck, stagnation| H
    G -->|StagnationCheck, pas de stagnation| B
    E -->|non, budget épuisé| I["OxiflowError::NewtonNotConverged"]
```

![Convergence par tangentes successives (Newton-Raphson)](newton-iteration.svg)

### Comportement de convergence

Trois stratégies de rafraîchissement du jacobien (`JacobianStrategy`) arbitrent robustesse contre coût :

- **`ModifiedFrozen`** (par défaut) — jacobien évalué une seule fois, à l'estimation initiale, réutilisé pour chaque correction. Reproduit le comportement pré-DD-044 comme cas particulier de la boucle générique, pas comme chemin de code séparé.
- **`FullNewton`** — réévalué à chaque itération. Le plus robuste sur les problèmes fortement non linéaires (convergence locale quadratique), au prix d'une évaluation de jacobien par itération.
- **`ModifiedWithStagnationCheck { stagnation_ratio }`** — réutilise le jacobien figé tant que le résidu décroît de façon acceptable ; ne rafraîchit qu'une fois `residual_norm_k / residual_norm_{k-1} > stagnation_ratio`.

Pour un `f` affine, une seule correction `ModifiedFrozen` est déjà exacte (à l'arrondi flottant près) — le résidu post-correction de la boucle se retrouve à la précision machine et passe n'importe quelle tolérance raisonnable dès le premier passage. Ceci n'est jamais traité comme un cas particulier dans le code : le caractère affine est déduit gratuitement du résidu lui-même, pas suivi comme une propriété du modèle (ce qui ferait fuiter un fait côté WHAT dans la boucle côté HOW).

### Comportement de divergence

Si `max_iterations` est épuisé sans satisfaire `params.convergence`, `solve` retourne `OxiflowError::NewtonNotConverged { iterations, residual }` plutôt que de retourner silencieusement une valeur exacte au premier ordre seulement. C'est un changement de comportement délibéré par rapport au chemin à correction unique pré-DD-044, qui ne vérifiait jamais la convergence et ne pouvait donc jamais échouer de cette façon : appeler la nouvelle boucle avec les valeurs par défaut historiques (`max_iterations = 1`, `ModifiedFrozen`) reproduit exactement le même résultat numérique sur chaque cas de régression affine, mais fait désormais apparaître une erreur explicite au lieu d'une approximation silencieuse sur un modèle réellement non linéaire. La correction pour un appelant qui rencontre cette erreur consiste à élargir `max_iterations` ou assouplir la tolérance — pas à supprimer l'erreur.

### Coût algorithmique

Par itération : une évaluation de $f(u)$ (toujours), une résolution linéaire (toujours, dense ou creuse selon le [dispatch ci-dessous](#dispatch-linéaire-densecreux)), et une évaluation de jacobien *uniquement* quand la stratégie l'exige. `FullNewton` paie un assemblage complet du jacobien à chaque itération — pour `finite_difference_jacobian`, cela représente $O(n)$ évaluations par perturbation pour un système dense $n\times n$, ou limité par la largeur de bande sur le chemin creux. `ModifiedFrozen` paie ce coût une seule fois, échangeant le nombre d'itérations (davantage d'itérations pour atteindre la même tolérance sur un problème non linéaire) contre le coût par itération. `ModifiedWithStagnationCheck` se situe entre les deux, ne payant le rafraîchissement que lorsque la progression ralentit réellement.

### Couche d'abstraction oxiflow

`solver::methods::newton` ne connaît rien de `Domain`, `ContextCalculator`, `Mesh` ni `faer` — `solve` est paramétrée par des closures fournies par l'appelant pour $f(u)$ et $J_f$, et par `&dyn LinearSolver` pour l'étape de correction, ce qui est exactement ce qui la maintient agnostique au choix dense/creux ci-dessous. `residual`/`linear_correction`/`solve` sont `pub(crate)` — jamais appelées directement par le code utilisateur. La surface publique se limite à `NewtonConvergence`, `JacobianStrategy`, et aux trois builders exposés sur chaque solveur implicite :

```rust
solver
    .with_newton_convergence(NewtonConvergence::CombinedOr { tol_abs: 1e-8, tol_rel: 1e-6 })
    .with_jacobian_strategy(JacobianStrategy::ModifiedWithStagnationCheck { stagnation_ratio: 0.9 })
    .with_max_newton_iterations(20);
```

Atteinte, au niveau de l'intégrateur, via `theta_method_step_newton` (Backward Euler/Crank-Nicolson) et `bdf2_step_newton` (BDF2) — le pas de démarrage/bootstrap de `BDF2Solver` est la seule exception, empruntant sans condition l'ancien chemin non configurable `theta_method_step`.

---

<a name="dispatch-linéaire-densecreux"></a>
## Dispatch linéaire dense/creux

### Récit

Chaque correction de Newton — et chaque correction unique pré-DD-044 — se termine au même endroit : un système linéaire à résoudre. Deux backends coexistent derrière un seul choix, fait explicitement par l'appelant, jamais déduit de la seule taille du problème : `LinearSolver` (dense, LU `nalgebra` — le défaut, adapté aux petits systèmes que produisent les intégrateurs implicites avant les discrétisations importantes) et `SparseLinearSolver` (creux, LU `faer`, arrivé avec DD-043 pour les grands systèmes bande qu'un maillage spatial fin finit par produire). Ce sont des traits frères, pas l'un étendant l'autre — la matrice colonne creuse de `faer` est structurellement incompatible avec `nalgebra::DMatrix` sans une conversion qui effacerait le bénéfice mémoire que la parcimonie est censée apporter (la même posture de non-héritage que `FluxDivergenceOperator`/`DiscreteOperator`).

La sélection passe par trois builders sur `BackwardEulerSolver`/`CrankNicolsonSolver` :

```rust
solver
    .with_sparse_solver(Box::new(FaerSparseSolver))
    .with_jacobian_bandwidth(scheme.stencil_radius()) // issu du schéma spatial, DD-039
    .with_sparse_threshold(100);                      // valeur par défaut
```

Sans `sparse_solver` configuré, le chemin dense est pris sans condition — il n'y a rien à transmettre au dispatch creux. `jacobian_bandwidth` est affirmé par l'appelant à partir du `stencil_radius()` propre au schéma spatial (voir [Intégrateurs spatiaux](Spatial-integrators)) ; il n'est jamais relu depuis un `PhysicalModel` — la largeur de bande est une propriété du schéma numérique utilisé, pas de la physique (DD-043, amendement 1).

### Formulation

Le chemin dense résout `A·x = b` directement par décomposition LU (`nalgebra`). Le chemin creux assemble le jacobien sous forme bande via un schéma de coloration de graphe de Curtis–Powell–Reid (CPR) : les colonnes dont les bandes `[j−k, j+k]` ne se recouvrent jamais sont perturbées ensemble en une seule évaluation par différences finies, réduisant le nombre d'évaluations par perturbation de $n$ (dense) à $2k+1$ (bande) — indépendamment de $n$ :

$$\text{couleurs} = 2k+1, \qquad \text{colonnes de couleur } c = \{c, c+(2k+1), c+2(2k+1), \dots\}$$

Le système assemblé pour le pas de la méthode theta est $\left[I - \theta\,\Delta t\,J\right]\delta u = \Delta t\,f(u^n)$, résolu une seule fois via `SparseLinearSolver::solve` (le LU creux propre à `faer`, `sp_lu()`).

### Déroulement

```mermaid
flowchart TD
    A["step() appelé"] --> B{"sparse_solver\nconfiguré ?"}
    B -->|non| C["theta_method_step_newton\n(dense, itéré)"]
    B -->|oui| D["theta_method_step_adaptive"]
    D --> E{"n > sparse_threshold\n&& bandwidth défini ?"}
    E -->|non| F["theta_method_step\n(dense, correction unique)"]
    E -->|oui| G["banded_jacobian_entries\n(coloration CPR)"] --> H["SparseLinearSolver::solve\n(faer sp_lu)"]
```

![Motif de parcimonie dense vs bande du jacobien](dense-vs-banded.svg)

### Comportement de convergence et de précision — un écart connu

**Aucune des deux branches de `theta_method_step_adaptive` ne passe par la boucle de Newton itérée.** Que le chemin creux soit réellement emprunté (`n > sparse_threshold` et une largeur de bande configurée) ou qu'il se replie sur le chemin dense, les deux appellent `theta_method_step` — la fonction à correction unique pré-DD-044 — jamais `theta_method_step_newton`. Concrètement : configurer un `sparse_solver`, quel qu'il soit, renonce silencieusement à l'itération de Newton, sur les deux branches, indépendamment du fait que le système soit finalement résolu creux ou dense. C'est un écart réel et documenté (composition DD-043/DD-044), pas une découverte faite ici : la précision à correction unique est exacte pour un `f` affine, mais seulement précise au premier ordre pour un `f` réellement non linéaire — sans qu'aucun `NewtonNotConverged` ne soit jamais levé pour le signaler, puisque le chemin à correction unique ne vérifie la convergence à aucun moment. Configurer le dispatch creux sur un modèle non linéaire aujourd'hui revient à accepter ce compromis de précision ; il n'existe actuellement aucun moyen d'obtenir à la fois le dispatch creux et Newton itéré dans le même pas.

### Coût

Par assemblage de jacobien : le chemin dense paie $n$ évaluations par différences finies (une perturbation par colonne) ; le chemin bande en paie $2k+1$ (indépendamment de $n$) via la coloration CPR — une économie substantielle dès que $k \ll n$. Par résolution linéaire : le LU dense est en $O(n^3)$ en général ; le LU bande/creux (`faer`) exploite la structure de bande, avec un coût qui dépend de $n$ et $k$ plutôt que de $n$ seul. `sparse_threshold` (100 par défaut) existe précisément parce que les coûts fixes du chemin creux (assemblage des triplets, conversions `faer`) ne valent pas la peine en dessous d'une certaine taille de système — le point de croisement est un réglage ajustable, pas une constante architecturale figée.

### Couche d'abstraction oxiflow

`LinearSolver` (`solver::linear`) et `SparseLinearSolver` (`solver::sparse`, `#[cfg(feature = "sparse")]` uniquement — coût nul sans la feature) sont les deux traits publics ; `NalgebraDenseSolver` et `FaerSparseSolver` leurs implémentations par défaut respectives. `theta_method_step_adaptive`, `banded_jacobian_entries`, et `theta_method_step` lui-même sont `pub(crate)` — atteints uniquement via les trois builders ci-dessus, jamais appelés directement.

**État de vérification.** `solver::sparse` a été écrit sans toolchain Rust fonctionnelle capable de résoudre le graphe de dépendances propre de `faer` dans cet environnement — la surface d'API exacte de `faer` 0.24 (`SparseColMat::try_new_from_triplets`, `Triplet`, le type d'erreur de `sp_lu()`) est transcrite depuis la documentation et une familiarité générale, pas confirmée par une compilation réelle. À traiter comme provisoire jusqu'à validation par la toolchain de la personne (`cargo build --features sparse`).
