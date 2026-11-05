<a name="English"></a>
# Example: transient heat transfer in a bar

🇬🇧 English | [🇫🇷 Français](#French)

Heat conduction in a steel bar 10 cm long, in physical units, with both ends held at fixed temperatures. Two cases are computed with oxiflow and compared with exact solutions: a homogeneous bar cooling down, and a bar whose conductivity varies along its length, brought to its steady state.

Source: `examples/heat_transfer_1d.rs` in the repository, with the model, the two runs and their exact solutions in `rsc/models/heat_transfer_1d.rs` and the graded conductivity in `rsc/models/graded_conductivity.rs`. Run it with `cargo run --example heat_transfer_1d`; it exits with an error if a check exceeds its tolerance. `examples/heat_transfer_1d_plot.rs` replays the same runs and draws the figures of the last section, `cargo run --release --example heat_transfer_1d_plot`.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source, the results from its output.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solutions](#result-and-comparison-with-the-exact-solutions)

---

## The physical problem

![The two cases: a homogeneous bar cooling from 100 °C, and a graded bar at steady state, with their exact temperature profiles](example-heat-transfer-1d-bar.svg)

**The equation.** Along the bar, of axis $x$ from 0 to $L$ = 0.1 m, the temperature $T(x, t)$ obeys

```math
\rho \cdot c_p \cdot \frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\left(\lambda(x) \cdot \frac{\partial T}{\partial x}\right)
```

- $\rho$ = 7850 kg/m³ is the density of the steel and $`c_p`$ = 460 J/(kg·K) its specific heat; their product is the heat needed to warm one cubic metre by one degree;
- $\lambda$ is the thermal conductivity, in W/(m·K): how easily heat flows through the metal. $`-\lambda \cdot \partial T / \partial x`$ is the heat flux, from hot to cold.

When $\lambda$ is constant, $`\lambda_0`$ = 50 W/(m·K), the equation is a diffusion equation with diffusivity $`\alpha = \lambda_0 / (\rho \cdot c_p) \approx 1.385 \cdot 10^{-5}`$ m²/s ([Physical domains](Physical-equations#transient-heat-transfer)).

**Case (a): cooling of a homogeneous bar.** The bar starts at 100 °C everywhere, and from $t$ = 0 both ends are held at 20 °C. Heat leaves through the ends, the bar cools from the outside in, and its temperature tends to 20 °C.

The exact solution is a sum of sine profiles, the **modes** of the bar, each fading at its own rate:

```math
T(x, t) = 20 + \sum_{k \text{ odd}} \frac{4 \cdot 80}{k \cdot \pi} \cdot \sin\left(\frac{k \cdot \pi \cdot x}{L}\right) \cdot \exp\left(-\left(\frac{k \cdot \pi}{L}\right)^2 \cdot \alpha \cdot t\right)
```

The mode $k$ has $k$ half-waves along the bar and decays with the time constant $`L^2 / (k^2 \cdot \pi^2 \cdot \alpha)`$: the finer the wiggle, the faster it fades. The slowest mode, $k = 1$, sets how long the bar takes to cool: about 73 s. The fastest modes are needed only at the start, to represent the jump between the 100 °C bar and its 20 °C ends.

**Case (b): graded bar.** The conductivity increases linearly along the bar, $`\lambda(x) = \lambda_0 \cdot (1 + x / L)`$, so it doubles from one end to the other. The bar starts at 20 °C, the end $x = 0$ is held at 100 °C and the end $x = L$ at 20 °C. After enough time, the temperature stops changing: the bar reaches its **steady state**. Then the heat flux is the same at every point (whatever enters a slice must leave it), so $`\lambda \cdot \partial T / \partial x`$ is constant: where the metal conducts better, a gentler slope carries the same flux. This gives a logarithmic profile instead of a straight line:

```math
T(x) = 100 - 80 \cdot \frac{\ln(1 + x / L)}{\ln 2}
```

## The numerical problem

**Discretisation in space.** The bar is divided into 101 nodes, 1 mm apart. Expanding the derivative of the product, the right-hand side becomes $`\lambda \cdot T'' + \lambda' \cdot T'`$, where a prime denotes $\partial / \partial x$: $T''$ is the curvature of the profile, $T'$ its slope and $\lambda'$ the slope of the conductivity. $T''$ comes from the centred three-point Laplacian and $T'$ from the centred gradient, both of second order; $\lambda$ and $\lambda'$ are given by formula at each node. Dropping the $`\lambda' \cdot T'`$ term would give a steady profile wrong by several degrees.

**Why an implicit integrator.** Diffusion is stiff: an explicit step would have to stay below $`\Delta x^2 / (2 \cdot \alpha) \approx 0.036`$ s for stability, about two thousand steps per time constant. The example uses implicit integrators with steps of 0.5 s in case (a), where $`\alpha \cdot \Delta t / \Delta x^2 \approx 6.9`$, and 50 s in case (b), where it is about 690 ([Temporal integration](Temporal-integration#English)).

**Crank–Nicolson or BDF2.** Both are second-order and stable for any step (*A-stable*), but they do not treat the fastest modes alike. In one step, an integrator multiplies each mode by an **amplification factor**. For the fast modes of the initial jump, the exact factor is practically zero: they vanish at once. Crank–Nicolson's factor tends to −1 for those modes, so they survive, changing sign at every step, and fade only slowly. BDF2's factor tends to 0, as the exact one does: it is *L-stable* and removes them within a few steps. After the first step, Crank–Nicolson's minimum temperature is 5.94 °C, below the 20 °C of the ends, which the exact solution never goes under; BDF2's is 20.000 °C.

**Case (b) and Newton's method.** The steady state is reached by advancing in time with large steps of Backward Euler, which is L-stable and damps the slowest mode by a factor of 1.7 or more per step. The problem is linear, so one Newton correction would be exact with an exact Jacobian; the solver computes its Jacobian by finite differences, whose rounding grows with $`\alpha \cdot \Delta t / \Delta x^2`$. At 50 s, one correction leaves a residual of about $1.5 \cdot 10^{-2}$, above the default tolerance, and a second one absorbs it. The implicit solvers are therefore given a budget of 5 Newton iterations, checked after each correction ([Solving machinery](Solving-machinery#English)).

**The ends.** Both ends are held by `Dirichlet` conditions. The solvers keep the end nodes exactly at their value, and every saved state carries them, the initial state included ([Boundary conditions](Boundary-conditions#a-constrained-node-is-algebraic)).

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `HeatConduction1D`, defined in `rsc/models/heat_transfer_1d.rs` | returns $`(\lambda \cdot T'' + \lambda' \cdot T') / (\rho \cdot c_p)`$ at every node |
| Mesh | `UniformGrid1D::new(101, 0.0, 0.1)` | the 101 nodes |
| Boundary conditions | two `Dirichlet::constant`, on `BoundaryRegion::Face` with `FaceSide::Lower` and `Upper` | hold the two ends |
| Domain and scenario | `Domain::new("bar", …).with_boundary_conditions(…)`, then `Scenario::multi` | one domain with its conditions |
| Calculators | `FDLaplacianCalculator`, `FDGradientCalculator` with `FDScheme::Central`, two `CoefficientField::of_x` for $\lambda$ and $\lambda'$ | provide $T''$, $T'$, $\lambda$ and $\lambda'$ as context variables |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), integrator)`, plus the calculators | end time, fixed step, saved states |
| Solvers | `CrankNicolsonSolver`, `BDF2Solver`, `BackwardEulerSolver`, each with `with_max_newton_iterations(5)` | advance the two cases |

The conductivity is a property of the material, yet it is supplied as a calculator attached to the configuration, like the derivatives. This follows from where coefficient fields were placed in oxiflow, next to tabulated external data ([DD-066](https://github.com/biface/oxiflow/issues/181)). The same model serves both cases: in case (a), $\lambda$ is constant and $\lambda'$ is zero.

```mermaid
flowchart TD
    M["HeatConduction1D\nρ·cp, initial temperature"] --> D["Domain bar\nwith two Dirichlet conditions"]
    G["UniformGrid1D\n101 nodes on 0.1 m"] --> D
    D --> S["Scenario::multi"]
    C["Calculators\nLaplacian, centred gradient, λ, λ'"] --> K["SolverConfiguration\nfixed step, saved states"]
    S --> R["Implicit solver\nCrank–Nicolson, BDF2 or Backward Euler"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Comparison\nFourier series, logarithmic profile"]
```

## Result and comparison with the exact solutions

The error is the largest difference over the nodes between the computed and the exact temperature.

**Case (a)**, steps of 0.5 s, checked at 30, 60 and 120 s with a tolerance of $10^{-2}$ °C; the values at 10 s are reported, not checked:

| Time | Crank–Nicolson | BDF2 |
|---|---|---|
| 10 s (reported) | $2.8 \cdot 10^{-1}$ °C | $2.0 \cdot 10^{-2}$ °C |
| 30 s | $4.1 \cdot 10^{-3}$ °C | $1.5 \cdot 10^{-3}$ °C |
| 60 s | $8.6 \cdot 10^{-4}$ °C | $3.8 \cdot 10^{-4}$ °C |
| 120 s | $9.1 \cdot 10^{-4}$ °C | $1.2 \cdot 10^{-3}$ °C |

At 10 s, Crank–Nicolson still carries the oscillations of the initial jump and its error is more than ten times BDF2's; from 30 s on, both are within the tolerance. At later times the remaining error is that of the spatial discretisation, which does not depend on the integrator.

![Case (a): temperature along the bar at 10, 30, 60 and 120 s, the Fourier series as lines and BDF2 as dots, and the initial state in grey](heat_transfer_1d_cooling.svg)

The BDF2 dots lie on the Fourier curves at every time drawn: the largest error, $2.0 \cdot 10^{-2}$ °C at 10 s, is far below what the figure can show, and the profile flattens towards the 20 °C of the ends as the slowest mode fades. Crank–Nicolson is not drawn: its error at 10 s, 0.28 °C, would not be visible at this scale either; its undershoot after the first step is described in [The numerical problem](#the-numerical-problem).

**Case (b)**, Backward Euler with steps of 50 s, compared with the steady profile; checked at 3000 s with a tolerance of $5 \cdot 10^{-4}$ °C:

| Time | Error |
|---|---|
| 500 s | $4.7 \cdot 10^{-2}$ °C |
| 1000 s | $1.9 \cdot 10^{-5}$ °C |
| 1500 s and later | $6.1 \cdot 10^{-5}$ °C |

The error falls as the transient dies out. It passes through a minimum around 1000 s, where the remaining transient happens to offset part of the spatial error, then settles at $6.1 \cdot 10^{-5}$ °C, the error of the discretisation itself: the computed solution has reached the steady state of the discrete equations.

![Case (b): temperature along the graded bar at 50, 100, 150 and 200 s, the state at 3000 s as dots on the exact steady profile, and dashed, the straight steady profile of a homogeneous bar](heat_transfer_1d_graded.svg)

The bar warms from its hot end, and by 200 s its profile is already close to the steady one, which the dots at 3000 s follow. The dashed straight line is the steady profile of a homogeneous bar between the same temperatures; it is also what the model would converge to without the $`\lambda' \cdot T'`$ term, since $`\lambda \cdot T'' = 0`$ makes the profile straight. The two formulas differ by up to 6.9 °C, near $x$ = 44 mm: this is the effect of the graded conductivity.

Both cases converge at second order in space: measured on 51, 101 and 201 nodes, halving $\Delta x$ divides the late-time error by four.

## Where to go next

- [Physical domains and equations](Physical-equations#transient-heat-transfer) — heat transfer among the other domains
- [Temporal integration](Temporal-integration#English) — A- and L-stability, and the choice of integrator
- [Boundary conditions](Boundary-conditions#English) — how the ends are held

---

<a name="French"></a>
# Exemple : transfert thermique transitoire dans une barre

[🇬🇧 English](#English) | 🇫🇷 Français

Conduction de la chaleur dans une barre d'acier de 10 cm, en unités physiques, ses deux extrémités étant tenues à des températures fixes. Deux cas sont calculés avec oxiflow et comparés à des solutions exactes : une barre homogène qui refroidit, et une barre dont la conductivité varie le long de sa longueur, menée à son état stationnaire.

Source : `examples/heat_transfer_1d.rs` dans le dépôt, le modèle, les deux calculs et leurs solutions exactes dans `rsc/models/heat_transfer_1d.rs`, la conductivité variable dans `rsc/models/graded_conductivity.rs`. Il se lance par `cargo run --example heat_transfer_1d` et se termine en erreur si une vérification dépasse sa tolérance. `examples/heat_transfer_1d_plot.rs` rejoue les mêmes calculs et trace les figures de la dernière section, `cargo run --release --example heat_transfer_1d_plot`.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source, les résultats de sa sortie.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec les solutions exactes](#résultat-et-comparaison-avec-les-solutions-exactes)

---

## Le problème physique

![Les deux cas : une barre homogène qui refroidit depuis 100 °C, et une barre à conductivité variable à l'état stationnaire, avec leurs profils de température exacts](example-heat-transfer-1d-bar.svg)

**L'équation.** Le long de la barre, d'axe $x$ de 0 à $L$ = 0,1 m, la température $T(x, t)$ obéit à

```math
\rho \cdot c_p \cdot \frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\left(\lambda(x) \cdot \frac{\partial T}{\partial x}\right)
```

- $\rho$ = 7850 kg/m³ est la masse volumique de l'acier et $`c_p`$ = 460 J/(kg·K) sa chaleur massique ; leur produit est la chaleur nécessaire pour réchauffer un mètre cube d'un degré ;
- $\lambda$ est la conductivité thermique, en W/(m·K) : la facilité avec laquelle la chaleur traverse le métal. $`-\lambda \cdot \partial T / \partial x`$ est le flux de chaleur, du chaud vers le froid.

Quand $\lambda$ est constante, $`\lambda_0`$ = 50 W/(m·K), l'équation est une équation de diffusion de diffusivité $`\alpha = \lambda_0 / (\rho \cdot c_p) \approx 1{,}385 \cdot 10^{-5}`$ m²/s ([Domaines physiques](Physical-equations#transfert-thermique-transitoire)).

**Cas (a) : refroidissement d'une barre homogène.** La barre part de 100 °C partout et, dès $t$ = 0, ses deux extrémités sont tenues à 20 °C. La chaleur sort par les extrémités, la barre refroidit de l'extérieur vers l'intérieur, et sa température tend vers 20 °C.

La solution exacte est une somme de profils en sinus, les **modes** de la barre, qui s'éteignent chacun à sa propre vitesse :

```math
T(x, t) = 20 + \sum_{k \text{ impair}} \frac{4 \cdot 80}{k \cdot \pi} \cdot \sin\left(\frac{k \cdot \pi \cdot x}{L}\right) \cdot \exp\left(-\left(\frac{k \cdot \pi}{L}\right)^2 \cdot \alpha \cdot t\right)
```

Le mode $k$ compte $k$ demi-ondes le long de la barre et décroît avec la constante de temps $`L^2 / (k^2 \cdot \pi^2 \cdot \alpha)`$ : plus l'ondulation est fine, plus elle s'éteint vite. Le mode le plus lent, $k = 1$, fixe le temps de refroidissement de la barre : environ 73 s. Les modes les plus rapides ne servent qu'au départ, pour représenter le saut entre la barre à 100 °C et ses extrémités à 20 °C.

**Cas (b) : barre à conductivité variable.** La conductivité croît linéairement le long de la barre, $`\lambda(x) = \lambda_0 \cdot (1 + x / L)`$ : elle double d'un bout à l'autre. La barre part de 20 °C, l'extrémité $x = 0$ est tenue à 100 °C et l'extrémité $x = L$ à 20 °C. Au bout d'un temps suffisant, la température cesse de changer : la barre atteint son **état stationnaire**. Le flux de chaleur est alors le même en tout point (ce qui entre dans une tranche doit en sortir), donc $`\lambda \cdot \partial T / \partial x`$ est constant : là où le métal conduit mieux, une pente plus douce transporte le même flux. On obtient un profil logarithmique au lieu d'une droite :

```math
T(x) = 100 - 80 \cdot \frac{\ln(1 + x / L)}{\ln 2}
```

## Le problème numérique

**Discrétisation en espace.** La barre est divisée en 101 nœuds espacés de 1 mm. En développant la dérivée du produit, le second membre devient $`\lambda \cdot T'' + \lambda' \cdot T'`$, où un prime désigne $\partial / \partial x$ : $T''$ est la courbure du profil, $T'$ sa pente et $\lambda'$ la pente de la conductivité. $T''$ vient du laplacien centré à trois points et $T'$ du gradient centré, tous deux d'ordre 2 ; $\lambda$ et $\lambda'$ sont donnés par leur formule en chaque nœud. Omettre le terme $`\lambda' \cdot T'`$ donnerait un profil stationnaire faux de plusieurs degrés.

**Pourquoi un intégrateur implicite.** La diffusion est raide : un pas explicite devrait rester sous $`\Delta x^2 / (2 \cdot \alpha) \approx 0{,}036`$ s pour être stable, soit environ deux mille pas par constante de temps. L'exemple utilise des intégrateurs implicites avec des pas de 0,5 s dans le cas (a), où $`\alpha \cdot \Delta t / \Delta x^2 \approx 6{,}9`$, et de 50 s dans le cas (b), où il vaut environ 690 ([Intégration temporelle](Temporal-integration#French)).

**Crank–Nicolson ou BDF2.** Les deux sont d'ordre 2 et stables pour tout pas (*A-stables*), mais ils ne traitent pas de la même façon les modes les plus rapides. En un pas, un intégrateur multiplie chaque mode par un **facteur d'amplification**. Pour les modes rapides du saut initial, le facteur exact est pratiquement nul : ils disparaissent d'un coup. Le facteur de Crank–Nicolson tend vers −1 pour ces modes : ils survivent, changent de signe à chaque pas et ne s'éteignent que lentement. Le facteur de BDF2 tend vers 0, comme le facteur exact : il est *L-stable* et les élimine en quelques pas. Après le premier pas, la température minimale de Crank–Nicolson vaut 5,94 °C, sous les 20 °C des extrémités, ce que la solution exacte ne fait jamais ; celle de BDF2 vaut 20,000 °C.

**Cas (b) et méthode de Newton.** L'état stationnaire est atteint en avançant dans le temps à grands pas d'Euler implicite, qui est L-stable et amortit le mode le plus lent d'un facteur 1,7 ou plus à chaque pas. Le problème est linéaire : une seule correction de Newton serait exacte avec un jacobien exact ; le solveur calcule son jacobien par différences finies, dont l'arrondi croît avec $`\alpha \cdot \Delta t / \Delta x^2`$. À 50 s, une correction laisse un résidu d'environ $1{,}5 \cdot 10^{-2}$, au-dessus de la tolérance par défaut, et une seconde l'absorbe. Les solveurs implicites reçoivent donc un budget de 5 itérations de Newton, vérifié après chaque correction ([Machinerie de résolution](Solving-machinery#French)).

**Les extrémités.** Les deux extrémités sont tenues par des conditions `Dirichlet`. Les solveurs maintiennent exactement les nœuds d'extrémité à leur valeur, et chaque état sauvegardé les porte, l'état initial compris ([Conditions aux limites](Boundary-conditions#un-nœud-contraint-est-algébrique)).

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `HeatConduction1D`, défini dans `rsc/models/heat_transfer_1d.rs` | renvoie $`(\lambda \cdot T'' + \lambda' \cdot T') / (\rho \cdot c_p)`$ en chaque nœud |
| Maillage | `UniformGrid1D::new(101, 0.0, 0.1)` | les 101 nœuds |
| Conditions aux limites | deux `Dirichlet::constant`, sur `BoundaryRegion::Face` avec `FaceSide::Lower` et `Upper` | tiennent les deux extrémités |
| Domaine et scénario | `Domain::new("bar", …).with_boundary_conditions(…)`, puis `Scenario::multi` | un domaine avec ses conditions |
| Calculateurs | `FDLaplacianCalculator`, `FDGradientCalculator` avec `FDScheme::Central`, deux `CoefficientField::of_x` pour $\lambda$ et $\lambda'$ | fournissent $T''$, $T'$, $\lambda$ et $\lambda'$ comme variables de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), integrator)`, plus les calculateurs | temps final, pas fixe, états sauvegardés |
| Solveurs | `CrankNicolsonSolver`, `BDF2Solver`, `BackwardEulerSolver`, chacun avec `with_max_newton_iterations(5)` | font avancer les deux cas |

La conductivité est une propriété du matériau, et pourtant elle est fournie par un calculateur attaché à la configuration, comme les dérivées. Cela découle de la place donnée aux champs de coefficients dans oxiflow, à côté des données externes tabulées ([DD-066](https://github.com/biface/oxiflow/issues/181)). Le même modèle sert aux deux cas : dans le cas (a), $\lambda$ est constante et $\lambda'$ nulle.

```mermaid
flowchart TD
    M["HeatConduction1D\nρ·cp, température initiale"] --> D["Domaine bar\navec deux conditions Dirichlet"]
    G["UniformGrid1D\n101 nœuds sur 0,1 m"] --> D
    D --> S["Scenario::multi"]
    C["Calculateurs\nlaplacien, gradient centré, λ, λ'"] --> K["SolverConfiguration\npas fixe, états sauvegardés"]
    S --> R["Solveur implicite\nCrank–Nicolson, BDF2 ou Euler implicite"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Comparaison\nsérie de Fourier, profil logarithmique"]
```

## Résultat et comparaison avec les solutions exactes

L'écart est la plus grande différence, sur les nœuds, entre la température calculée et la température exacte.

**Cas (a)**, pas de 0,5 s, vérifié à 30, 60 et 120 s avec une tolérance de $10^{-2}$ °C ; les valeurs à 10 s sont rapportées, pas vérifiées :

| Instant | Crank–Nicolson | BDF2 |
|---|---|---|
| 10 s (rapporté) | $2{,}8 \cdot 10^{-1}$ °C | $2{,}0 \cdot 10^{-2}$ °C |
| 30 s | $4{,}1 \cdot 10^{-3}$ °C | $1{,}5 \cdot 10^{-3}$ °C |
| 60 s | $8{,}6 \cdot 10^{-4}$ °C | $3{,}8 \cdot 10^{-4}$ °C |
| 120 s | $9{,}1 \cdot 10^{-4}$ °C | $1{,}2 \cdot 10^{-3}$ °C |

À 10 s, Crank–Nicolson porte encore les oscillations du saut initial et son écart dépasse dix fois celui de BDF2 ; à partir de 30 s, les deux sont dans la tolérance. Aux instants suivants, l'écart restant est celui de la discrétisation en espace, qui ne dépend pas de l'intégrateur.

![Cas (a) : température le long de la barre à 10, 30, 60 et 120 s, la série de Fourier en traits et BDF2 en points, l'état initial en gris](heat_transfer_1d_cooling.svg)

Les points de BDF2 tombent sur les courbes de Fourier à chaque instant tracé : le plus grand écart, $2{,}0 \cdot 10^{-2}$ °C à 10 s, est bien en deçà de ce que la figure peut montrer, et le profil s'aplatit vers les 20 °C des extrémités à mesure que le mode le plus lent s'éteint. Crank–Nicolson n'est pas tracé : son écart à 10 s, 0,28 °C, ne serait pas visible non plus à cette échelle ; son dépassement après le premier pas est décrit dans [Le problème numérique](#le-problème-numérique).

**Cas (b)**, Euler implicite à pas de 50 s, comparé au profil stationnaire ; vérifié à 3000 s avec une tolérance de $5 \cdot 10^{-4}$ °C :

| Instant | Écart |
|---|---|
| 500 s | $4{,}7 \cdot 10^{-2}$ °C |
| 1000 s | $1{,}9 \cdot 10^{-5}$ °C |
| 1500 s et au-delà | $6{,}1 \cdot 10^{-5}$ °C |

L'écart diminue à mesure que le transitoire s'éteint. Il passe par un minimum vers 1000 s, où le transitoire restant compense par hasard une partie de l'écart spatial, puis se stabilise à $6{,}1 \cdot 10^{-5}$ °C, l'écart de la discrétisation elle-même : la solution calculée a atteint l'état stationnaire des équations discrètes.

![Cas (b) : température le long de la barre à conductivité variable à 50, 100, 150 et 200 s, l'état à 3000 s en points sur le profil stationnaire exact et, en pointillés, le profil stationnaire rectiligne d'une barre homogène](heat_transfer_1d_graded.svg)

La barre se réchauffe depuis son extrémité chaude, et dès 200 s son profil est proche du profil stationnaire, que suivent les points à 3000 s. La droite en pointillés est le profil stationnaire d'une barre homogène entre les mêmes températures ; c'est aussi celui vers lequel convergerait le modèle sans le terme $`\lambda' \cdot T'`$, puisque $`\lambda \cdot T'' = 0`$ rend le profil rectiligne. Les deux formules diffèrent d'au plus 6,9 °C, vers $x$ = 44 mm : c'est l'effet de la conductivité variable.

Les deux cas convergent à l'ordre 2 en espace : mesuré sur 51, 101 et 201 nœuds, diviser $\Delta x$ par deux divise l'écart final par quatre.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#transfert-thermique-transitoire) — le transfert thermique parmi les autres domaines
- [Intégration temporelle](Temporal-integration#French) — A- et L-stabilité, et le choix de l'intégrateur
- [Conditions aux limites](Boundary-conditions#French) — comment les extrémités sont tenues
