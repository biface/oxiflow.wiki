<a name="English"></a>
# Spatial integrators

🇬🇧 English | [🇫🇷 Français](#French)

This page covers the concrete spatial schemes behind INV-2 (see [Architecture](Architecture#spatial-discretization-operators--inv-2) for the trait-level architecture: `DiscreteOperator` vs. `FluxDivergenceOperator`, `DiscretizedModel<Op>`, `FluxBoundary`). Orthogonal to every other page on this wiki: these schemes compute *spatial* derivatives or fluxes, consumed by whichever [Explicit](Explicit-solvers) or [Implicit](Implicit-solvers) time integrator drives the simulation — the two axes are fully decoupled, by design.

## Documents

- [Finite differences (FD)](#finite-differences-fd)
- [Finite volumes (FV)](#finite-volumes-fv)
- [WENO](#weno)
- [Flux limiters (MUSCL)](#flux-limiters-muscl)
- [Adaptive WENO/limiter blend](#adaptive-wenolimiter-blend)

---

<a name="finite-differences-fd"></a>
## Finite differences (FD)

### Narrative

The simplest spatial scheme: approximate a derivative directly from neighbouring nodal values, with no physical parameters involved at all — `dx` from the mesh is the only input. This is exactly why FD implements `DiscreteOperator`, not `FluxDivergenceOperator`: a gradient or Laplacian is a pure function of the field and the mesh, consumed transparently through a `ContextCalculator` (`FDGradientCalculator`) — a model declares a required context variable and never knows FD produced it.

### Formulation

Three schemes, all on `UniformGrid1D`:

- **`UpwindGradient`** (1st order): $\dfrac{u_{i+1}-u_i}{\Delta x}$ (forward) or $\dfrac{u_i - u_{i-1}}{\Delta x}$ (backward), selected via `Direction`. Advection-dominant use case — the decentering itself is what keeps an advection scheme stable (see [Flux limiters](#flux-limiters-muscl) for the same idea in flux form).
- **`CenteredGradient`** (2nd order): $\dfrac{u_{i+1}-u_{i-1}}{2\Delta x}$ — diffusion-dominant use case.
- **`CenteredLaplacian`** (2nd order): $\dfrac{u_{i-1} - 2u_i + u_{i+1}}{\Delta x^2}$.

Boundary nodes fall back to a one-sided stencil (1st order) at both ends — `UpwindGradient::Forward` reuses `Backward`'s formula at the last node and vice versa; `CenteredGradient`/`CenteredLaplacian` drop to a one-sided 2-/3-point stencil at the edges rather than reaching outside the domain.

### Flow

```mermaid
flowchart LR
    A["field u, mesh"] --> B["dx = mesh.characteristic_length()"]
    B --> C["compute_from_dx(u, dx, ...)"]
    C --> D["ContextValue::ScalarField"]
```

![FD stencils: upwind forward/backward and centered gradient](fd-stencils.svg)

### Stability

FD gradients feed explicit or implicit solvers exactly as any other `ContextCalculator` output — the stability properties belong entirely to the *time* integrator consuming them ([Explicit solvers](Explicit-solvers)' CFL, [Implicit solvers](Implicit-solvers)' A/L-stability), not to the FD scheme itself. `UpwindGradient`'s decentering is what makes an advection-dominant model well-behaved under an explicit integrator in the first place — a centered gradient on pure advection tends to oscillate regardless of how stable the time integrator is, which is precisely why `CenteredGradient` is documented as diffusion-dominant, not general-purpose.

### Divergence behaviour

No divergence detection of its own — `compute_from_dx` returns `OxiflowError::InvalidDomain` only for a structurally invalid input (fewer nodes than the stencil needs: 2 for `UpwindGradient`/`CenteredGradient`, 3 for `CenteredLaplacian`), checked once at every call. Numerical blow-up from an unstable `dt` downstream is caught by the *solver's* `check_finite`, not here.

### Cost

$O(n)$ per call, one pass over the field — no allocation beyond the output vector, no iteration. The cheapest spatial scheme on this page by a wide margin; the trade-off is accuracy (1st or 2nd order) and the requirement that the flux be expressible as a `ContextCalculator`-computed quantity rather than a complete `∇·F` term.

### oxiflow abstraction layer

`fd::UpwindGradient`, `fd::CenteredGradient`, `fd::CenteredLaplacian` all implement `DiscreteOperator<MeshType = UniformGrid1D>`. Each exposes a `pub(crate) compute_from_dx(...)` associated function operating on a raw `dx: f64` rather than `&Self::MeshType` — `FDGradientCalculator`/`FDLaplacianCalculator` hold `Arc<dyn Mesh>` (object-safe, INV-1), which cannot produce a concrete `&UniformGrid1D` without downcasting; since the only mesh datum any FD stencil needs is the scalar `characteristic_length()`, the stencil math is factored out to accept that scalar directly, shared identically by `apply()` and the calculators.

---

<a name="finite-volumes-fv"></a>
## Finite volumes (FV)

### Narrative

Where FD approximates a derivative from point samples, FV starts from the integral (divergence-theorem) form of the conservation law and tracks *cell averages* rather than nodal values: `u[i]` is reinterpreted as the average of `u` over the cell between nodes `i` and `i+1`, not the value *at* node `i`. This is why FV implements `FluxDivergenceOperator`, not `DiscreteOperator`: it computes the complete `∇·F(u, ∇u)` term directly, needing the physical parameters (`v`, `D`) that define `F` itself — consumed via `DiscretizedModel<Op>` (see [Architecture](Architecture#spatial-discretization-operators--inv-2)), not through a `ContextCalculator`.

### Formulation

Both schemes share `F(u, ∇u) = v·u − D·∂u/∂x` (advection + Fick's-law diffusion), differing only in how the advective face value is reconstructed:

- **`FVCenteredFlux`** (2nd order advection): face value $= \dfrac{u_{\text{left}} + u_{\text{right}}}{2}$.
- **`FVUpwindFlux`** (1st order advection, robust for strong advection): face value $= u_{\text{left}}$ if $v \ge 0$, else $u_{\text{right}}$ — where `FVCenteredFlux` would oscillate near a sharp front.

Both: diffusive term always $-D\,\dfrac{u_{\text{right}} - u_{\text{left}}}{\Delta x}$ (centered, symmetric — only advection needs directional bias). The cell-average divergence itself is *exact* (divergence theorem, no scheme-independent truncation error of its own): $\dfrac{d u_i}{dt} = -\dfrac{F_{i+1/2} - F_{i-1/2}}{\Delta x}$ — all approximation error comes from the face-flux reconstruction, none from the flux-difference step.

### Flow

```mermaid
flowchart LR
    A["cell averages u[i]"] --> B["face_flux(left, right)\nper FluxBoundary variant"]
    B --> C["periodic_divergence /\ntruncated_divergence /\nghost_cell_divergence"]
    C --> D["ContextValue::ScalarField\n(∇·F)"]
```

![FV cell-average semantics and face flux](fv-cells.svg)

### Stability

Both check the explicit advective CFL condition $|v|\Delta t/\Delta x \le 1$ directly inside `apply()`, via the shared `check_cfl` — failing explicitly with `OxiflowError::PreconditionFailed` rather than silently returning an unstable result. This covers the *advective* condition only; the diffusive term's own stability limit (Fourier number $D\Delta t/\Delta x^2 \le 0.5$) is not checked here — out of scope, conceptually the solver's step-size control's responsibility if ever enforced.

### Divergence behaviour

`OxiflowError::PreconditionFailed` on CFL violation (above) or on too few cells for the chosen `FluxBoundary` (`Truncation` needs at least 3 cells: 2 boundary + 1 interior to borrow a formula from). `FluxBoundary::GhostCell` additionally fails explicitly if the referenced `BoundaryCondition` does not implement `ghost_value()` — no generic fallback is substituted (DD-042).

### Cost

$O(n)$ per call — one face-flux evaluation per cell, reused for both neighbours (`periodic_divergence`/`truncated_divergence` each read two already-computed face values per cell, not four). `stencil_radius() = 1` for both — the narrowest of every scheme on this page after FD's own 1-2 point stencils, which is exactly why `jacobian_bandwidth` for an implicit solver built on FV stays small (see [Implicit solvers](Implicit-solvers)' sparse dispatch).

### oxiflow abstraction layer

`fv::FVCenteredFlux`/`fv::FVUpwindFlux` implement `FluxDivergenceOperator<MeshType = UniformGrid1D>`. `required_variables()` returns `vec![]` for both — `velocity`/`diffusion` are constant scalars fixed at construction (DD-039's "simple case"; a space/time-varying case would declare them as `ContextVariable`s instead). `periodic_divergence`/`truncated_divergence` are `pub(crate)` helpers shared by both structs; `FluxBoundary::GhostCell` dispatch is handled by a private `ghost_cell_divergence`.

---

<a name="weno"></a>
## WENO

### Narrative

`FVUpwindFlux` is only 1st order; `FVCenteredFlux` oscillates near sharp fronts. WENO (Weighted Essentially Non-Oscillatory) resolves that tension by reconstructing the face value from *several* candidate substencils, weighting each by a nonlinear function of its own local smoothness: smooth substencils dominate the blend (recovering high formal order), while a substencil straddling a discontinuity is suppressed rather than averaged in (avoiding the oscillation a fixed high-order linear reconstruction would produce there). Substencil formulas and ideal weights follow Jiang & Shu (1996); the nonlinear weighting itself uses WENO-Z (Borges, Carmona, Costa & Don, 2008) rather than the original Jiang-Shu formula, for a concrete reason below.

### Formulation

`WENO3` (2 substencils, 3rd order) and `WENO5` (3 substencils, 5th order) both reconstruct only the advective face value — the diffusive term stays the same centered difference as FV. WENO-Z's weight for substencil $k$:

$$\alpha_k = d_k\left(1 + \frac{\tau}{\varepsilon + \beta_k}\right), \qquad \tau = |\beta_0 - \beta_{K-1}|$$

where $\beta_k$ is that substencil's smoothness indicator, $d_k$ its ideal (linear) weight, $\varepsilon = 10^{-6}$ guards against division by zero. **Why WENO-Z, not classical Jiang-Shu** ($\alpha_k = d_k/(\varepsilon+\beta_k)^2$): the classical formula loses accuracy at critical points (where the reconstructed derivative vanishes) — it cannot distinguish "near a critical point" from "near a discontinuity", since both make $\beta_k$ small relative to its neighbours. WENO-Z's global contrast term $\tau$ fixes this: at a critical point every $\beta_k$ is comparably small, so $\tau$ is itself small, damping the correction back toward the ideal weights; near a true discontinuity, $\tau$ stays large, preserving the same suppression as before.

### Flow

```mermaid
flowchart LR
    A["candidate substencils\nq0, q1 (WENO3)"] --> B["smoothness β0, β1"]
    B --> C["WENO-Z weights\nα_k = d_k(1+τ/(ε+β_k))"]
    C --> D["face value =\n(α0·q0+α1·q1)/(α0+α1)"]
    D --> E["F = v·u_face − D·∂u/∂x"]
```

![WENO multi-substencil weighted reconstruction](weno-reconstruction.svg)

### Stability and accuracy — a known, literature-documented limitation

Both check the same advective CFL condition as FV, via `check_cfl`. On accuracy: **`WENO3` is routinely observed converging closer to 2nd order than its formal 3rd** — measured consistently at a convergence ratio of ~2.7 (grid halving) rather than the ~7.4 that true 3rd order would give, across three independently-verified fixes (ideal-weight correction, WENO-Z reweighting, true-cell-average test data) that each rigorously should have mattered and barely moved the number. This ruled out an implementation bug (confirmed by direct Taylor expansion of the fully-assembled scheme, not just the isolated reconstruction) and pointed to a genuine, known property of WENO3 specifically: combining only *two* substencils buys just one extra order (2nd → 3rd), which needs a much tighter weight-perturbation tolerance than standard nonlinear weight formulas (Jiang-Shu or WENO-Z alike) actually deliver — `WENO5`'s three substencils buy three extra orders (2nd → 5th) with a correspondingly looser, more forgiving tolerance, and does not show this degradation. The regression test's threshold (`ratio > 2.5`) reflects what is actually, repeatedly measured — not an aspirational 3rd-order target.

### Divergence behaviour

Same `check_cfl` guard as FV; `FluxBoundary::Truncation`/`GhostCell` fail explicitly on too few cells for WENO's wider stencil (`stencil_radius() = 2` for `WENO3`, `3` for `WENO5` — see Cost below), the same posture as FV but with a larger minimum.

### Cost

$O(n)$ per call, but with a materially wider stencil than FD/FV: `stencil_radius() = 2` (`WENO3`) or `3` (`WENO5`) — directly setting `jacobian_bandwidth` for an implicit solver built on top (see [Implicit solvers](Implicit-solvers)). Per face, WENO3 evaluates 2 substencil reconstructions plus their smoothness indicators; WENO5 evaluates 3 — more arithmetic per face than FV, in exchange for the non-oscillatory high-order behaviour FV alone cannot provide.

### oxiflow abstraction layer

`weno::WENO3`/`weno::WENO5` implement `FluxDivergenceOperator<MeshType = UniformGrid1D>`. `weno_combine2`/`weno_combine3` (`pub(crate)`) implement the WENO-Z weighting for 2 and 3 substencils respectively. `WENO3::smoothness` — a normalised `[0, 1)` local smoothness indicator, `0` for smooth data approaching `1` near a kink — is exposed `pub(crate)` specifically for [Adaptive WENO/limiter blend](#adaptive-wenolimiter-blend) to reuse, not for `WENO3` itself. Shares `FluxBoundary`, `check_cfl`, and the wide-stencil boundary helpers (`periodic_wide_divergence`/`truncated_wide_divergence`/`ghost_cell_wide_divergence`) with [Flux limiters](#flux-limiters-muscl) below.

---

<a name="flux-limiters-muscl"></a>
## Flux limiters (MUSCL)

### Narrative

WENO's multi-substencil reconstruction is powerful but comparatively expensive. A slope limiter buys the same qualitative property — 2nd order where smooth, non-oscillatory near a discontinuity — much more cheaply, at the cost of being less sophisticated than WENO's nonlinear blend. Useful on its own for advection-dominated regions where WENO's extra cost buys little, and as the "steep" half of the [adaptive blend](#adaptive-wenolimiter-blend) below.

### Formulation

A MUSCL-style limited *reconstruction*, not a flux blend (the two are mathematically equivalent for this scalar advective term, but a reconstruction avoids re-deriving FV's own flux formulas as a dependency). For $v \ge 0$, window $\{a,b,c\} = \{u_{i-1}, u_i, u_{i+1}\}$:

$$r = \frac{b-a}{c-b} \quad \text{(upstream slope / downstream slope)}, \qquad u_{\text{face}} = b + \tfrac{1}{2}\varphi(r)(c-b)$$

($v<0$ mirrors this on $\{b,c,d\}=\{u_i,u_{i+1},u_{i+2}\}$.) $\varphi(r)=0$ recovers pure upwind (always non-oscillatory); $\varphi(r)=1$ recovers a centered/Lax–Wendroff correction (2nd order, can oscillate). Three limiters, all satisfying $\varphi(r)=0$ for $r\le 0$ (a local extremum or discontinuous slope — clip to pure upwind) and $\varphi(1)=1$ (exact on a locally linear field):

| Limiter | $\varphi(r)$ | Character |
|---|---|---|
| `MinMod` | $\max(0,\min(1,r))$ | Most diffusive/restrictive — caps at 1 |
| `VanLeer` | $\dfrac{r+\lvert r\rvert}{1+\lvert r\rvert}$ | Smooth, strictly between the other two |
| `Superbee` | $\max(0,\min(2r,1),\min(r,2))$ | Least diffusive, most compressive — saturates at 2 |

Ordering $\text{MinMod} \le \text{VanLeer} \le \text{Superbee}$ for $r>1$ — checked directly in the tests.

### Flow

```mermaid
flowchart LR
    A["window {a,b,c} or {b,c,d}"] --> B["r = upstream/downstream slope"]
    B --> C["φ(r) — MinMod/VanLeer/Superbee"]
    C --> D["u_face = b + ½·φ(r)·(c−b)"]
    D --> E["F = v·u_face − D·∂u/∂x"]
```

![Unlimited reconstruction overshoots at a sharp front; limited reconstruction clips to upwind](limiter-reconstruction.svg)

### Stability

Same advective CFL check as FV/WENO. The `r = 0/0` case (a locally constant field) returns `0.0` rather than propagating `NaN` — safe in both cases it covers: a genuinely constant field also has a near-zero numerator, so the face value is insensitive to $\varphi$'s exact value regardless; a genuine extremum (non-negligible numerator, opposite or discontinuous slope) is exactly where every limiter here already clips toward pure upwind, so defaulting to `0.0` lands on the same non-oscillatory choice a genuine extremum would demand.

### Divergence behaviour

Same `FluxBoundary`-driven guards as WENO — `LimitedFlux`'s stencil footprint is deliberately identical to `WENO3`'s (`{i-1,i,i+1}` for $v\ge0$, `{i,i+1,i+2}` for $v<0$), so it reuses the exact same margins and minimum-cell-count checks.

### Cost

$O(n)$ per call — one ratio, one $\varphi$ evaluation, one reconstruction per face; cheaper per face than WENO (no multi-substencil smoothness indicators to combine), at the cost of a simpler, less sophisticated non-oscillatory mechanism. `stencil_radius()` matches WENO3's (2) despite the cheaper per-face arithmetic, since the *footprint* is identical even though the *computation* is lighter.

### oxiflow abstraction layer

`limiters::Limiter` (`MinMod`/`VanLeer`/`Superbee`, `#[non_exhaustive]`) exposes `phi(r)`; `limiters::LimitedFlux` implements `FluxDivergenceOperator<MeshType = UniformGrid1D>`. The private `ratio()` helper is the only place the `0/0` guard lives. Shares `FluxBoundary`/`check_cfl`/the wide-stencil helpers with `weno` — relocated to `operators` specifically because both modules needed the exact same boundary-handling logic (a second concrete consumer, not a speculative generalisation).

---

<a name="adaptive-wenolimiter-blend"></a>
## Adaptive WENO/limiter blend

### Narrative

The last piece: a scheme that picks WENO where the solution is smooth and a limiter where it is steep, rather than committing to one or the other globally. `AdaptiveFlux` reuses `WENO3` and `LimitedFlux` directly — it holds one instance of each internally and calls their already-tested `face_flux`, contributing only the blending policy itself, no reconstruction math duplicated.

### Formulation

Two-level gating. First, a **global** on/off gate from the mesh Péclet number $\text{Pe} = |v|\Delta x/D$ (constant here, since $v$/$D$ are themselves constant — there is no *local* Péclet to speak of in this scope): if $\text{Pe} \le \text{peclet\_threshold}$ (diffusion-dominated), the limiter never engages, every face uses `WENO3` alone — diffusion already damps what WENO's weighting exists to suppress, so blending buys nothing there. Above the threshold, a **per-face** blend driven by `WENO3::smoothness(i)` (reused, not recomputed):

$$\text{gate} = \begin{cases} 0 & \text{Pe} \le \text{peclet\_threshold} \\ \text{smoothness}(i) & \text{otherwise} \end{cases} \qquad F(i) = (1-\text{gate})\,F_{\text{weno}}(i) + \text{gate}\,F_{\text{limited}}(i)$$

`gate = 0` (either from the Péclet gate or a genuinely smooth field) recovers `WENO3` exactly; `gate → 1` recovers `LimitedFlux`. Since `smoothness` is a continuous function of the data, the blend has no hard discontinuous switch between the two schemes to introduce its own spurious oscillation.

### Flow

```mermaid
flowchart TD
    A["Pe = |v|·dx/D"] --> B{"Pe ≤ peclet_threshold?"}
    B -->|yes| C["gate = 0 everywhere\n(pure WENO3)"]
    B -->|no| D["gate(i) = WENO3::smoothness(i)"]
    C --> E["F(i) = (1−gate)·F_weno + gate·F_limited"]
    D --> E
```

![Adaptive blend driven by smoothness, gated by Péclet](adaptive-blend.svg)

### Stability

Inherits `WENO3`'s and `LimitedFlux`'s own CFL check (both share `check_cfl`); no additional stability concern from the blend itself, since it is a convex combination ($0\le\text{gate}\le1$, per `smoothness`'s own range) of two already-stable face fluxes, never an extrapolation beyond either.

### Divergence behaviour

Identical `FluxBoundary` margins to `WENO3` (the blend's footprint is `WENO3`'s footprint, since `LimitedFlux`'s stencil was deliberately matched to it) — same guards, same minimum-cell-count failures, nothing additional introduced by the blending logic itself.

### Cost

Strictly more than either scheme alone: every face pays for *both* a WENO3 substencil reconstruction and a limiter reconstruction whenever the Péclet gate is active, plus the smoothness evaluation shared between them. Below the Péclet threshold, cost collapses to `WENO3` alone (the limiter is never evaluated) — the global gate is as much a cost-avoidance mechanism as a physical one.

### oxiflow abstraction layer

`adaptive::AdaptiveFlux` implements `FluxDivergenceOperator<MeshType = UniformGrid1D>`, constructed from `velocity`/`diffusion`/`limiter`/`peclet_threshold`/`boundary` — internally building its own `WENO3` and `LimitedFlux` with matching parameters. `stencil_radius()` matches `WENO3`'s exactly. `WENO5` is deliberately not wired in here — no concrete second consumer needing the extra order yet; extending would be additive, not a redesign, if one arises.

---

<a name="French"></a>
# Intégrateurs spatiaux

[🇬🇧 English](#English) | 🇫🇷 Français

Cette page couvre les schémas spatiaux concrets derrière INV-2 (voir l'[Architecture](Architecture#opérateurs-de-discrétisation-spatiale--inv-2) pour l'architecture au niveau des traits : `DiscreteOperator` vs. `FluxDivergenceOperator`, `DiscretizedModel<Op>`, `FluxBoundary`). Orthogonale à toute autre page de ce wiki : ces schémas calculent des dérivées ou des flux *spatiaux*, consommés par n'importe quel intégrateur temporel [explicite](Explicit-solvers) ou [implicite](Implicit-solvers) qui pilote la simulation — les deux axes sont entièrement découplés, par construction.

## Documents

- [Différences finies (FD)](#différences-finies-fd)
- [Volumes finis (FV)](#volumes-finis-fv)
- [WENO](#weno-1)
- [Limiteurs de flux (MUSCL)](#limiteurs-de-flux-muscl)
- [Mélange adaptatif WENO/limiteur](#mélange-adaptatif-wenolimiteur)

---

<a name="différences-finies-fd"></a>
## Différences finies (FD)

### Récit

Le schéma spatial le plus simple : approximer une dérivée directement à partir des valeurs nodales voisines, sans aucun paramètre physique en jeu — `dx` issu du maillage est la seule entrée. C'est exactement pourquoi FD implémente `DiscreteOperator`, pas `FluxDivergenceOperator` : un gradient ou un laplacien est une fonction pure du champ et du maillage, consommée de façon transparente par un `ContextCalculator` (`FDGradientCalculator`) — un modèle déclare une variable de contexte requise sans jamais savoir que FD l'a produite.

### Formulation

Trois schémas, tous sur `UniformGrid1D` :

- **`UpwindGradient`** (1er ordre) : $\dfrac{u_{i+1}-u_i}{\Delta x}$ (forward) ou $\dfrac{u_i - u_{i-1}}{\Delta x}$ (backward), sélectionné via `Direction`. Cas d'usage à advection dominante — le décentrage est précisément ce qui garde un schéma d'advection stable (voir les [limiteurs de flux](#limiteurs-de-flux-muscl) pour la même idée sous forme de flux).
- **`CenteredGradient`** (2e ordre) : $\dfrac{u_{i+1}-u_{i-1}}{2\Delta x}$ — cas d'usage à diffusion dominante.
- **`CenteredLaplacian`** (2e ordre) : $\dfrac{u_{i-1} - 2u_i + u_{i+1}}{\Delta x^2}$.

Les nœuds de bord retombent sur un gabarit one-sided (1er ordre) aux deux extrémités — `UpwindGradient::Forward` réutilise la formule de `Backward` au dernier nœud et réciproquement ; `CenteredGradient`/`CenteredLaplacian` passent à un gabarit one-sided à 2/3 points aux bords plutôt que de sortir du domaine.

### Déroulement

```mermaid
flowchart LR
    A["champ u, maillage"] --> B["dx = mesh.characteristic_length()"]
    B --> C["compute_from_dx(u, dx, ...)"]
    C --> D["ContextValue::ScalarField"]
```

![Gabarits FD : upwind forward/backward et gradient centré](fd-stencils.svg)

### Stabilité

Les gradients FD alimentent les solveurs explicites ou implicites exactement comme n'importe quelle autre sortie de `ContextCalculator` — les propriétés de stabilité appartiennent entièrement à l'intégrateur *temporel* qui les consomme (la CFL des [solveurs explicites](Explicit-solvers), l'A/L-stabilité des [solveurs implicites](Implicit-solvers)), pas au schéma FD lui-même. Le décentrage d'`UpwindGradient` est précisément ce qui rend un modèle à advection dominante bien conditionné sous un intégrateur explicite — un gradient centré sur de l'advection pure a tendance à osciller quelle que soit la stabilité de l'intégrateur temporel, ce qui explique exactement pourquoi `CenteredGradient` est documenté comme diffusion-dominant, pas généraliste.

### Comportement de divergence

Aucune détection de divergence propre — `compute_from_dx` retourne `OxiflowError::InvalidDomain` uniquement pour une entrée structurellement invalide (moins de nœuds que le gabarit n'en exige : 2 pour `UpwindGradient`/`CenteredGradient`, 3 pour `CenteredLaplacian`), vérifié une fois à chaque appel. L'explosion numérique due à un `dt` instable en aval est captée par le `check_finite` du *solveur*, pas ici.

### Coût

$O(n)$ par appel, un seul passage sur le champ — aucune allocation au-delà du vecteur de sortie, aucune itération. Le schéma spatial le moins coûteux de cette page, de loin ; la contrepartie est la précision (1er ou 2e ordre) et l'exigence que le flux soit exprimable comme une grandeur calculée par `ContextCalculator` plutôt qu'un terme `∇·F` complet.

### Couche d'abstraction oxiflow

`fd::UpwindGradient`, `fd::CenteredGradient`, `fd::CenteredLaplacian` implémentent tous `DiscreteOperator<MeshType = UniformGrid1D>`. Chacun expose une fonction associée `pub(crate) compute_from_dx(...)` opérant sur un `dx: f64` brut plutôt que sur `&Self::MeshType` — `FDGradientCalculator`/`FDLaplacianCalculator` portent un `Arc<dyn Mesh>` (object-safe, INV-1), qui ne peut produire un `&UniformGrid1D` concret sans downcast ; puisque la seule donnée de maillage dont un gabarit FD a besoin est le scalaire `characteristic_length()`, le calcul du gabarit est factorisé pour accepter ce scalaire directement, partagé à l'identique par `apply()` et les calculateurs.

---

<a name="volumes-finis-fv"></a>
## Volumes finis (FV)

### Récit

Là où FD approxime une dérivée à partir d'échantillons ponctuels, FV part de la forme intégrale (théorème de la divergence) de la loi de conservation et suit des *moyennes de cellule* plutôt que des valeurs nodales : `u[i]` est réinterprété comme la moyenne de `u` sur la cellule entre les nœuds `i` et `i+1`, pas la valeur *au* nœud `i`. C'est pourquoi FV implémente `FluxDivergenceOperator`, pas `DiscreteOperator` : il calcule directement le terme complet `∇·F(u, ∇u)`, nécessitant les paramètres physiques (`v`, `D`) qui définissent `F` lui-même — consommé via `DiscretizedModel<Op>` (voir l'[Architecture](Architecture#opérateurs-de-discrétisation-spatiale--inv-2)), pas via un `ContextCalculator`.

### Formulation

Les deux schémas partagent `F(u, ∇u) = v·u − D·∂u/∂x` (advection + diffusion loi de Fick), ne différant que dans la reconstruction de la valeur de face advective :

- **`FVCenteredFlux`** (advection 2e ordre) : valeur de face $= \dfrac{u_{\text{gauche}} + u_{\text{droite}}}{2}$.
- **`FVUpwindFlux`** (advection 1er ordre, robuste en advection forte) : valeur de face $= u_{\text{gauche}}$ si $v \ge 0$, sinon $u_{\text{droite}}$ — là où `FVCenteredFlux` oscillerait près d'un front raide.

Les deux : terme diffusif toujours $-D\,\dfrac{u_{\text{droite}} - u_{\text{gauche}}}{\Delta x}$ (centré, symétrique — seule l'advection a besoin d'un biais directionnel). La divergence de moyenne de cellule elle-même est *exacte* (théorème de la divergence, aucune erreur de troncature propre au schéma) : $\dfrac{d u_i}{dt} = -\dfrac{F_{i+1/2} - F_{i-1/2}}{\Delta x}$ — toute l'erreur d'approximation vient de la reconstruction du flux de face, aucune du pas de différence de flux.

### Déroulement

```mermaid
flowchart LR
    A["moyennes de cellule u[i]"] --> B["face_flux(gauche, droite)\nselon la variante FluxBoundary"]
    B --> C["periodic_divergence /\ntruncated_divergence /\nghost_cell_divergence"]
    C --> D["ContextValue::ScalarField\n(∇·F)"]
```

![Sémantique de moyenne de cellule FV et flux de face](fv-cells.svg)

### Stabilité

Les deux vérifient directement la condition CFL advective explicite $|v|\Delta t/\Delta x \le 1$ à l'intérieur d'`apply()`, via `check_cfl` partagé — échouant explicitement avec `OxiflowError::PreconditionFailed` plutôt que de retourner silencieusement un résultat instable. Ceci ne couvre que la condition *advective* ; la limite de stabilité propre au terme diffusif (nombre de Fourier $D\Delta t/\Delta x^2 \le 0.5$) n'est pas vérifiée ici — hors périmètre, conceptuellement de la responsabilité du contrôle de pas du solveur si jamais imposée.

### Comportement de divergence

`OxiflowError::PreconditionFailed` en cas de violation CFL (ci-dessus) ou de trop peu de cellules pour le `FluxBoundary` choisi (`Truncation` exige au moins 3 cellules : 2 de bord + 1 intérieure pour emprunter une formule). `FluxBoundary::GhostCell` échoue en plus explicitement si la `BoundaryCondition` référencée n'implémente pas `ghost_value()` — aucun repli générique n'est substitué (DD-042).

### Coût

$O(n)$ par appel — une évaluation de flux de face par cellule, réutilisée pour les deux voisins (`periodic_divergence`/`truncated_divergence` lisent chacune deux valeurs de face déjà calculées par cellule, pas quatre). `stencil_radius() = 1` pour les deux — le plus étroit de tous les schémas de cette page après les gabarits à 1-2 points de FD, ce qui explique exactement pourquoi `jacobian_bandwidth` pour un solveur implicite bâti sur FV reste petit (voir le dispatch creux des [solveurs implicites](Implicit-solvers)).

### Couche d'abstraction oxiflow

`fv::FVCenteredFlux`/`fv::FVUpwindFlux` implémentent `FluxDivergenceOperator<MeshType = UniformGrid1D>`. `required_variables()` retourne `vec![]` pour les deux — `velocity`/`diffusion` sont des scalaires constants fixés à la construction (le "cas simple" de DD-039 ; un cas variable en espace/temps les déclarerait comme `ContextVariable` à la place). `periodic_divergence`/`truncated_divergence` sont des helpers `pub(crate)` partagés par les deux structs ; le dispatch `FluxBoundary::GhostCell` est géré par un `ghost_cell_divergence` privé.

---

<a name="weno-1"></a>
## WENO

### Récit

`FVUpwindFlux` n'est qu'au 1er ordre ; `FVCenteredFlux` oscille près des fronts raides. WENO (Weighted Essentially Non-Oscillatory) résout cette tension en reconstruisant la valeur de face à partir de *plusieurs* sous-gabarits candidats, pondérant chacun par une fonction non linéaire de sa propre régularité locale : les sous-gabarits réguliers dominent le mélange (récupérant un ordre formel élevé), tandis qu'un sous-gabarit chevauchant une discontinuité est supprimé plutôt que moyenné (évitant l'oscillation qu'une reconstruction linéaire d'ordre élevé fixe produirait là). Les formules de sous-gabarit et les poids idéaux suivent Jiang & Shu (1996) ; la pondération non linéaire elle-même utilise WENO-Z (Borges, Carmona, Costa & Don, 2008) plutôt que la formule Jiang-Shu originale, pour une raison concrète ci-dessous.

### Formulation

`WENO3` (2 sous-gabarits, 3e ordre) et `WENO5` (3 sous-gabarits, 5e ordre) reconstruisent tous deux uniquement la valeur de face advective — le terme diffusif reste la même différence centrée que FV. Poids WENO-Z pour le sous-gabarit $k$ :

$$\alpha_k = d_k\left(1 + \frac{\tau}{\varepsilon + \beta_k}\right), \qquad \tau = |\beta_0 - \beta_{K-1}|$$

où $\beta_k$ est l'indicateur de régularité de ce sous-gabarit, $d_k$ son poids idéal (linéaire), $\varepsilon = 10^{-6}$ protège contre la division par zéro. **Pourquoi WENO-Z, pas Jiang-Shu classique** ($\alpha_k = d_k/(\varepsilon+\beta_k)^2$) : la formule classique perd en précision aux points critiques (où la dérivée reconstruite s'annule) — elle ne peut pas distinguer "près d'un point critique" de "près d'une discontinuité", puisque les deux rendent $\beta_k$ petit par rapport à ses voisins. Le terme de contraste global $\tau$ de WENO-Z corrige cela : à un point critique, chaque $\beta_k$ est comparablement petit, donc $\tau$ est lui-même petit, ramenant la correction vers les poids idéaux ; près d'une véritable discontinuité, $\tau$ reste grand, préservant la même suppression qu'avant.

### Déroulement

```mermaid
flowchart LR
    A["sous-gabarits candidats\nq0, q1 (WENO3)"] --> B["régularité β0, β1"]
    B --> C["poids WENO-Z\nα_k = d_k(1+τ/(ε+β_k))"]
    C --> D["valeur de face =\n(α0·q0+α1·q1)/(α0+α1)"]
    D --> E["F = v·u_face − D·∂u/∂x"]
```

![Reconstruction WENO pondérée multi-sous-gabarits](weno-reconstruction.svg)

### Stabilité et précision — une limitation connue, documentée dans la littérature

Les deux vérifient la même condition CFL advective que FV, via `check_cfl`. Côté précision : **`WENO3` converge en pratique de façon régulière plus près du 2e ordre que de son 3e ordre formel** — mesuré de façon cohérente à un ratio de convergence d'environ 2,7 (division du maillage par deux) plutôt que les ~7,4 qu'un vrai 3e ordre donnerait, sur trois corrections vérifiées indépendamment (correction des poids idéaux, repondération WENO-Z, données de test en vraie moyenne de cellule) qui auraient chacune rigoureusement dû compter et n'ont quasiment pas déplacé le chiffre. Cela a écarté un bug d'implémentation (confirmé par développement de Taylor direct du schéma entièrement assemblé, pas seulement de la reconstruction isolée) et pointé vers une propriété réelle et connue, spécifique à WENO3 : combiner seulement *deux* sous-gabarits n'achète qu'un seul ordre supplémentaire (2e → 3e), ce qui exige une tolérance de perturbation des poids bien plus serrée que ce que les formules de pondération non linéaire standard (Jiang-Shu comme WENO-Z) délivrent réellement — les trois sous-gabarits de `WENO5` achètent trois ordres supplémentaires (2e → 5e) avec une tolérance correspondamment plus lâche et plus indulgente, et ne montre pas cette dégradation. Le seuil du test de régression (`ratio > 2.5`) reflète ce qui est réellement, systématiquement mesuré — pas une cible aspirationnelle de 3e ordre.

### Comportement de divergence

Même garde-fou `check_cfl` que FV ; `FluxBoundary::Truncation`/`GhostCell` échouent explicitement en cas de trop peu de cellules pour le gabarit plus large de WENO (`stencil_radius() = 2` pour `WENO3`, `3` pour `WENO5` — voir Coût ci-dessous), la même posture que FV mais avec un minimum plus élevé.

### Coût

$O(n)$ par appel, mais avec un gabarit sensiblement plus large que FD/FV : `stencil_radius() = 2` (`WENO3`) ou `3` (`WENO5`) — fixant directement `jacobian_bandwidth` pour un solveur implicite bâti dessus (voir les [solveurs implicites](Implicit-solvers)). Par face, WENO3 évalue 2 reconstructions de sous-gabarit plus leurs indicateurs de régularité ; WENO5 en évalue 3 — davantage de calcul par face que FV, en échange du comportement non oscillatoire d'ordre élevé que FV seul ne peut pas fournir.

### Couche d'abstraction oxiflow

`weno::WENO3`/`weno::WENO5` implémentent `FluxDivergenceOperator<MeshType = UniformGrid1D>`. `weno_combine2`/`weno_combine3` (`pub(crate)`) implémentent la pondération WENO-Z pour 2 et 3 sous-gabarits respectivement. `WENO3::smoothness` — un indicateur de régularité locale normalisé `[0, 1)`, `0` pour des données régulières s'approchant de `1` près d'un coude — est exposé `pub(crate)` spécifiquement pour être réutilisé par le [mélange adaptatif WENO/limiteur](#mélange-adaptatif-wenolimiteur), pas pour `WENO3` lui-même. Partage `FluxBoundary`, `check_cfl`, et les helpers de bord à gabarit large (`periodic_wide_divergence`/`truncated_wide_divergence`/`ghost_cell_wide_divergence`) avec les [limiteurs de flux](#limiteurs-de-flux-muscl) ci-dessous.

---

<a name="limiteurs-de-flux-muscl"></a>
## Limiteurs de flux (MUSCL)

### Récit

La reconstruction multi-sous-gabarits de WENO est puissante mais relativement coûteuse. Un limiteur de pente achète la même propriété qualitative — 2e ordre là où c'est régulier, non oscillatoire près d'une discontinuité — bien moins cher, au prix d'être moins sophistiqué que le mélange non linéaire de WENO. Utile seul pour les régions à advection dominante où le surcoût de WENO n'achète pas grand-chose, et comme la moitié "raide" du [mélange adaptatif](#mélange-adaptatif-wenolimiteur) ci-dessous.

### Formulation

Une *reconstruction* limitée de style MUSCL, pas un mélange de flux (les deux sont mathématiquement équivalents pour ce terme advectif scalaire, mais une reconstruction évite de re-dériver les propres formules de flux de FV comme dépendance). Pour $v \ge 0$, fenêtre $\{a,b,c\} = \{u_{i-1}, u_i, u_{i+1}\}$ :

$$r = \frac{b-a}{c-b} \quad \text{(pente amont / pente aval)}, \qquad u_{\text{face}} = b + \tfrac{1}{2}\varphi(r)(c-b)$$

($v<0$ reflète ceci sur $\{b,c,d\}=\{u_i,u_{i+1},u_{i+2}\}$.) $\varphi(r)=0$ récupère l'upwind pur (toujours non oscillatoire) ; $\varphi(r)=1$ récupère une correction centrée/Lax-Wendroff (2e ordre, peut osciller). Trois limiteurs, tous satisfaisant $\varphi(r)=0$ pour $r\le 0$ (un extremum local ou une pente discontinue — repli vers l'upwind pur) et $\varphi(1)=1$ (exact sur un champ localement linéaire) :

| Limiteur | $\varphi(r)$ | Caractère |
|---|---|---|
| `MinMod` | $\max(0,\min(1,r))$ | Le plus diffusif/restrictif — plafonne à 1 |
| `VanLeer` | $\dfrac{r+\lvert r\rvert}{1+\lvert r\rvert}$ | Lisse, strictement entre les deux autres |
| `Superbee` | $\max(0,\min(2r,1),\min(r,2))$ | Le moins diffusif, le plus compressif — sature à 2 |

Ordre $\text{MinMod} \le \text{VanLeer} \le \text{Superbee}$ pour $r>1$ — vérifié directement dans les tests.

### Déroulement

```mermaid
flowchart LR
    A["fenêtre {a,b,c} ou {b,c,d}"] --> B["r = pente amont/aval"]
    B --> C["φ(r) — MinMod/VanLeer/Superbee"]
    C --> D["u_face = b + ½·φ(r)·(c−b)"]
    D --> E["F = v·u_face − D·∂u/∂x"]
```

![Reconstruction non limitée qui dépasse à un front raide ; reconstruction limitée qui se replie vers l'upwind](limiter-reconstruction.svg)

### Stabilité

Même vérification CFL advective que FV/WENO. Le cas `r = 0/0` (champ localement constant) retourne `0.0` plutôt que de propager `NaN` — sûr dans les deux cas couverts : un champ réellement constant a aussi un numérateur proche de zéro, donc la valeur de face est de toute façon insensible à la valeur exacte de $\varphi$ ; un véritable extremum (numérateur non négligeable, pente opposée ou discontinue) est exactement là où tous les limiteurs ici se replient déjà vers l'upwind pur, donc le défaut à `0.0` tombe sur le même choix non oscillatoire qu'exigerait un véritable extremum.

### Comportement de divergence

Mêmes garde-fous pilotés par `FluxBoundary` que WENO — l'empreinte de gabarit de `LimitedFlux` est délibérément identique à celle de `WENO3` (`{i-1,i,i+1}` pour $v\ge0$, `{i,i+1,i+2}` pour $v<0$), donc elle réutilise exactement les mêmes marges et vérifications de nombre minimal de cellules.

### Coût

$O(n)$ par appel — un ratio, une évaluation de $\varphi$, une reconstruction par face ; moins cher par face que WENO (aucun indicateur de régularité multi-sous-gabarit à combiner), au prix d'un mécanisme non oscillatoire plus simple, moins sophistiqué. `stencil_radius()` correspond à celui de WENO3 (2) malgré une arithmétique par face moins coûteuse, puisque l'*empreinte* est identique même si le *calcul* est plus léger.

### Couche d'abstraction oxiflow

`limiters::Limiter` (`MinMod`/`VanLeer`/`Superbee`, `#[non_exhaustive]`) expose `phi(r)` ; `limiters::LimitedFlux` implémente `FluxDivergenceOperator<MeshType = UniformGrid1D>`. Le helper privé `ratio()` est le seul endroit où vit le garde-fou `0/0`. Partage `FluxBoundary`/`check_cfl`/les helpers à gabarit large avec `weno` — relocalisés dans `operators` précisément parce que les deux modules avaient besoin de la même logique de traitement de bord (un second consommateur concret, pas une généralisation spéculative).

---

<a name="mélange-adaptatif-wenolimiteur"></a>
## Mélange adaptatif WENO/limiteur

### Récit

La dernière pièce : un schéma qui choisit WENO là où la solution est régulière et un limiteur là où elle est raide, plutôt que de s'engager globalement pour l'un ou l'autre. `AdaptiveFlux` réutilise directement `WENO3` et `LimitedFlux` — il porte en interne une instance de chacun et appelle leur `face_flux` déjà testé, ne contribuant que la politique de mélange elle-même, aucune duplication de la logique de reconstruction.

### Formulation

Un gating à deux niveaux. D'abord, une porte **globale** on/off à partir du nombre de Péclet de maillage $\text{Pe} = |v|\Delta x/D$ (constant ici, puisque $v$/$D$ sont eux-mêmes constants — il n'y a pas de Péclet *local* à proprement parler dans ce périmètre) : si $\text{Pe} \le \text{peclet\_threshold}$ (diffusion dominante), le limiteur ne s'engage jamais, chaque face utilise `WENO3` seul — la diffusion amortit déjà ce que la pondération de WENO existe pour supprimer, donc le mélange n'achète rien là. Au-dessus du seuil, un mélange **par face** piloté par `WENO3::smoothness(i)` (réutilisé, pas recalculé) :

$$\text{gate} = \begin{cases} 0 & \text{Pe} \le \text{peclet\_threshold} \\ \text{smoothness}(i) & \text{sinon} \end{cases} \qquad F(i) = (1-\text{gate})\,F_{\text{weno}}(i) + \text{gate}\,F_{\text{limited}}(i)$$

`gate = 0` (que ce soit via la porte Péclet ou un champ réellement régulier) récupère exactement `WENO3` ; `gate → 1` récupère `LimitedFlux`. Puisque `smoothness` est une fonction continue des données, le mélange n'a pas de bascule discontinue dure entre les deux schémas susceptible d'introduire sa propre oscillation parasite.

### Déroulement

```mermaid
flowchart TD
    A["Pe = |v|·dx/D"] --> B{"Pe ≤ peclet_threshold ?"}
    B -->|oui| C["gate = 0 partout\n(WENO3 pur)"]
    B -->|non| D["gate(i) = WENO3::smoothness(i)"]
    C --> E["F(i) = (1−gate)·F_weno + gate·F_limited"]
    D --> E
```

![Mélange adaptatif piloté par la régularité, gaté par le Péclet](adaptive-blend.svg)

### Stabilité

Hérite de la propre vérification CFL de `WENO3` et `LimitedFlux` (les deux partagent `check_cfl`) ; aucune préoccupation de stabilité supplémentaire due au mélange lui-même, puisque c'est une combinaison convexe ($0\le\text{gate}\le1$, selon la propre plage de `smoothness`) de deux flux de face déjà stables, jamais une extrapolation au-delà de l'un ou l'autre.

### Comportement de divergence

Marges `FluxBoundary` identiques à celles de `WENO3` (l'empreinte du mélange est celle de `WENO3`, puisque le gabarit de `LimitedFlux` a été délibérément ajusté sur elle) — mêmes garde-fous, mêmes échecs de nombre minimal de cellules, rien d'additionnel introduit par la logique de mélange elle-même.

### Coût

Strictement plus que l'un ou l'autre schéma seul : chaque face paie pour *à la fois* une reconstruction de sous-gabarit WENO3 et une reconstruction de limiteur dès que la porte Péclet est active, plus l'évaluation de régularité partagée entre les deux. En dessous du seuil de Péclet, le coût s'effondre à `WENO3` seul (le limiteur n'est jamais évalué) — la porte globale est autant un mécanisme d'évitement de coût qu'un mécanisme physique.

### Couche d'abstraction oxiflow

`adaptive::AdaptiveFlux` implémente `FluxDivergenceOperator<MeshType = UniformGrid1D>`, construit à partir de `velocity`/`diffusion`/`limiter`/`peclet_threshold`/`boundary` — bâtissant en interne son propre `WENO3` et `LimitedFlux` avec des paramètres assortis. `stencil_radius()` correspond exactement à celui de `WENO3`. `WENO5` n'est délibérément pas branché ici — aucun second consommateur concret n'a encore besoin de l'ordre supplémentaire ; l'extension serait additive, pas une refonte, si un besoin apparaît.
