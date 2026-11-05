<a name="English"></a>
# Example: Burgers boundary layer at a wall

🇬🇧 English | [🇫🇷 Français](#French)

A viscous shock runs into a wall where the velocity is held at zero. It stops there and relaxes into a steady **boundary layer**, a thin region near the wall where the velocity falls from its outer value to zero, whose thickness is proportional to the viscosity. The example computes that layer with oxiflow for three Reynolds numbers and checks it against the exact steady profile.

Source: `examples/burgers_boundary_layer.rs` in the repository, with the scenario, the runs and the steady solution in `rsc/models/burgers_boundary_layer.rs` and its model in `rsc/models/viscous_burgers.rs`. Run it with `cargo run --example burgers_boundary_layer`; it exits with an error if a check exceeds its tolerance. `examples/burgers_boundary_layer_plot.rs` and `examples/burgers_boundary_layer_simul.rs` replay the same runs and draw the figures and the animation of the last section, `cargo run --release --example burgers_boundary_layer_plot` and `cargo run --release --example burgers_boundary_layer_simul`.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source and from the model file, the results from its output. The curves of the diagram are drawn from the exact solutions the example uses.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![The initial viscous shock moving towards the wall, and the exact steady boundary layer for three Reynolds numbers](example-burgers-boundary-layer.svg)

**The equation.** Burgers' equation is a model of fluid mechanics with no particular material behind it ([Physical domains](Physical-equations#viscous-burgers-equation)):

```math
\frac{\partial u}{\partial t} + u \cdot \frac{\partial u}{\partial x} = \nu \cdot \frac{\partial^2 u}{\partial x^2}, \qquad 0 \lt x \lt 1
```

It is written in **dimensionless** form: $x$ is measured in units of the length $L$ of the domain, the velocity $u$ in units of the inflow velocity $U$, and time in units of $L / U$, the time the inflow takes to cross the domain. The viscosity $\nu$ is then the inverse of the **Reynolds number**, $\nu = 1 / \text{Re}$, which compares the carrying of momentum by the flow with its smoothing by viscosity. The term $u \cdot \partial u / \partial x$ means that the velocity carries itself: fast regions catch up with slow ones and fronts steepen. The term $`\nu \cdot \partial^2 u / \partial x^2`$ smooths them.

**The setup.** At $x = 0$, fluid comes in at $u = 1$; at $x = 1$ there is a wall, where the velocity is zero. At $t = 0$ the domain holds a **viscous shock**, a smooth step from 1 to 0:

```math
u(x, 0) = \frac{1}{2} - \frac{1}{2} \cdot \tanh\left(\frac{x - 0.6}{4 \cdot \nu}\right)
```

$\tanh$, the hyperbolic tangent, goes smoothly from −1 to +1 around zero, over a width of a few units of its argument; here the step is centred at $x$ = 0.6 and about $4 \cdot \nu$ wide. On an infinite line this profile is an exact solution of Burgers' equation that travels without changing shape, at the average of the two velocities on either side, $(1 + 0)/2 = 1/2$. It therefore reaches the wall at $t$ = 0.8. The wall stops it, and the profile relaxes towards a steady state. The run goes to $t$ = 2.4.

**The exact steady state.** When nothing changes in time, the equation reduces to $`u \cdot u' = \nu \cdot u''`$, where a prime denotes $d / dx$. Since $u \cdot u'$ is the derivative of $u^2/2$, it can be integrated once: $`u^2/2 = \nu \cdot u' + C`$. Far from the wall the velocity reaches an outer value $A$ and stops varying, $u' = 0$, which gives $C = A^2/2$ and

```math
\nu \cdot \frac{du}{dx} = \frac{u^2 - A^2}{2}, \qquad \text{so} \qquad u(x) = A \cdot \tanh\left(\frac{A \cdot (1 - x)}{2 \cdot \nu}\right)
```

which is zero at the wall. The outer value is set by the inflow condition $u(0) = 1$, that is $`A \cdot \tanh(A / (2 \cdot \nu)) = 1`$, which the example solves by Newton's method. For the three viscosities, $A / (2 \cdot \nu)$ is at least 25, and $\tanh(25)$ differs from 1 by about $4 \cdot 10^{-22}$: $A$ equals 1 to double precision.

**The thickness of the layer.** The **99 % thickness** $`\delta_{99}`$ is the distance from the wall at which the velocity reaches 99 % of its outer value. With $\text{atanh}$ the inverse of $\tanh$:

```math
\delta_{99} = \frac{2 \cdot \nu}{A} \cdot \text{atanh}(0.99) \approx 5.29 \cdot \nu
```

The layer is thinner as the viscosity decreases: 0.1059, 0.0529 and 0.0265 for $\text{Re}$ = 50, 100 and 200.

## The numerical problem

**Space.** 401 nodes, $\Delta x = 1/400$. The model uses the advective form of the equation and reads two derivatives: the centred gradient $\partial u / \partial x$ and the centred three-point Laplacian $`\partial^2 u / \partial x^2`$, both of second order. A centred gradient can oscillate on steep fronts ([Spatial integrators](Spatial-integrators#monotonicity-and-godunovs-theorem)), but here viscosity dominates at the scale of a cell: the **cell Reynolds number** $\lvert u \rvert \cdot \Delta x / \nu$, which compares carrying and smoothing over one cell, is at most 0.5, well below 2, the value above which the centred scheme produces oscillations.

**Resolution.** The thinner the layer, the fewer nodes it spans: $`\delta_{99} / \Delta x`$ is 42.3, 21.2 and 10.6 for the three Reynolds numbers. The spatial error therefore grows with $\text{Re}$.

**Time.** RK4 is explicit, so its step is limited by diffusion ([Numerical stability](Physical-equations#numerical-stability)). The example takes the largest step $\Delta t = 2.4 / n$, with $n$ a multiple of 8, that keeps $`\nu \cdot \Delta t / \Delta x^2`$ at or below 0.6, below RK4's limit of about 0.7: $\Delta t$ = $1.875 \cdot 10^{-4}$, $3.75 \cdot 10^{-4}$ and $7.5 \cdot 10^{-4}$ for $\text{Re}$ = 50, 100 and 200. The run thus ends exactly at $t$ = 2.4, and a state is saved every 0.3 time units. The advective limit is not reached: $\lvert u \rvert \cdot \Delta t / \Delta x$ is at most 0.3.

**The ends.** Two `Dirichlet` conditions hold $u = 1$ at the inflow and $u = 0$ at the wall ([Boundary conditions](Boundary-conditions#English)); the saved states carry those values.

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `ViscousBurgers { nu, u_l: 1.0, u_r: 0.0, x0: 0.6 }`, from `rsc/models/viscous_burgers.rs`, used unchanged | returns $`\nu \cdot u'' - u \cdot u'`$ at every node; its initial state is the viscous shock |
| Mesh | a `UniformGrid1D` of 401 nodes on (0, 1) | the nodes |
| Boundary conditions | two `Dirichlet::constant`, on the lower face (1) and the upper face (0) | inflow and wall |
| Domain and scenario | `Domain::new("channel", …).with_boundary_conditions(…)`, then `Scenario::multi` | one domain with its conditions |
| Calculators | `FDGradientCalculator` with `FDScheme::Central`, `FDLaplacianCalculator` | provide $u'$ and $u''$ as context variables |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(2.4, StepControl::Fixed { dt }).saving_every(n / 8), IntegratorKind::RK4)`, plus the calculators | end time, fixed step, eight saved states |
| Solver | `RK4Solver.solve(&scenario, &config)`, once per Reynolds number | advances the run |

```mermaid
flowchart TD
    M["ViscousBurgers\nν, inflow 1, wall 0, shock at 0.6"] --> D["Domain channel\ntwo Dirichlet conditions"]
    G["UniformGrid1D\n401 nodes on 0 to 1"] --> D
    D --> S["Scenario::multi"]
    C["Calculators\ncentred gradient, Laplacian"] --> K["SolverConfiguration\nt end 2.4, fixed step, RK4"]
    S --> R["RK4Solver::solve\nfor Re = 50, 100, 200"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Checks\nprofile, 99 % thickness, steadiness"]
```

## Result and comparison with the exact solution

The example compares the state at $t$ = 2.4 with the exact steady profile, over the whole layer and through its 99 % thickness, located on the grid by linear interpolation between the two nodes that bracket $0.99 \cdot A$:

| Re | $\nu$ | Profile error (max over the nodes) | Tolerance | $`\delta_{99}`$ computed | $`\delta_{99}`$ exact | Relative error | Tolerance |
|---|---|---|---|---|---|---|---|
| 50 | 0.02 | $5.84 \cdot 10^{-4}$ | $1.2 \cdot 10^{-3}$ | 0.10576 | 0.10587 | $1.0 \cdot 10^{-3}$ | $2 \cdot 10^{-3}$ |
| 100 | 0.01 | $2.35 \cdot 10^{-3}$ | $5 \cdot 10^{-3}$ | 0.05268 | 0.05293 | $4.9 \cdot 10^{-3}$ | $10^{-2}$ |
| 200 | 0.005 | $9.59 \cdot 10^{-3}$ | $2 \cdot 10^{-2}$ | 0.02605 | 0.02647 | $1.56 \cdot 10^{-2}$ | $3 \cdot 10^{-2}$ |

![The steady boundary layers at t = 2.4 for Re = 50, 100 and 200, velocity against the distance from the wall, the exact profiles as lines, RK4 as dots and the exact 99 % thicknesses dashed](burgers_boundary_layer_profiles.svg)

The velocity rises from zero at the wall to the outer value, and the dots of RK4 lie on the exact profiles. Each time $\text{Re}$ doubles, the layer becomes half as thick: the dashed 99 % thicknesses fall at 0.106, 0.053 and 0.026, and the steepest layer, at $\text{Re}$ = 200, spans only about ten nodes.

**The layer is steady.** The largest change between the states saved at $t$ = 2.1 and 2.4 is $2.1 \cdot 10^{-8}$ for $\text{Re}$ = 50 and zero for the other two, four orders of magnitude below the profile error: what is compared is indeed the steady state.

**Where the errors come from.** They are spatial: both converge at second order, as measured on 201, 401 and 801 nodes. They grow with $\text{Re}$ because the layer spans fewer nodes, and they depend only on $\Delta x / \nu$: $\text{Re}$ = 50 on 201 nodes gives the same errors as $\text{Re}$ = 100 on 401 nodes, since the exact profile depends on $x$ only through $(1 - x) / \nu$.

![The three layers against (1 − x) / ν, every node, on the curve tanh of half that variable](burgers_boundary_layer_collapse.svg)

Drawn against $(1 - x) / \nu$, the three layers are one curve, $`\tanh\left((1 - x) / (2 \cdot \nu)\right)`$, since $A$ = 1 to double precision. In that variable the nodes are $\Delta x / \nu$ apart, 0.125, 0.25 and 0.5: at $\text{Re}$ = 200 the dots are four times sparser, and they are the only ones whose departure from the curve can be seen, around $(1 - x) / \nu$ = 2, where the profile bends most.

The reference chart produced by `viscous_burgers_plot` shows a different experiment, the travelling shock alone on a domain with no wall and another viscosity; it is not used here.

![Animation: the viscous shocks of Re = 50, 100 and 200 running into the wall and relaxing to their boundary layers, from t = 0 to 2.4](burgers_boundary_layer_simul.svg)

The animation replays the three runs, saved 100 times up to $t$ = 2.4. The shocks, wider at lower $\text{Re}$, move towards the wall at speed 1/2 and reach it at $t$ = 0.8; the wall stops them, and each settles into its boundary layer well before $t$ = 1.2. The time bar marks the frame on display. It plays on the wiki and in a web browser; a viewer that does not play SVG animations shows the first frame.

## Where to go next

- [Physical domains and equations](Physical-equations#viscous-burgers-equation) — Burgers' equation among the other domains
- [Spatial integrators](Spatial-integrators#English) — centred stencils and their order
- [Boundary conditions](Boundary-conditions#English) — how the inflow and the wall are held

---

<a name="French"></a>
# Exemple : couche limite de Burgers sur une paroi

[🇬🇧 English](#English) | 🇫🇷 Français

Un choc visqueux vient frapper une paroi où la vitesse est tenue à zéro. Il s'y arrête et se relaxe en une **couche limite** stationnaire, une mince région près de la paroi où la vitesse passe de sa valeur extérieure à zéro, d'épaisseur proportionnelle à la viscosité. L'exemple calcule cette couche avec oxiflow pour trois nombres de Reynolds et la compare au profil stationnaire exact.

Source : `examples/burgers_boundary_layer.rs` dans le dépôt, le scénario, les calculs et la solution stationnaire dans `rsc/models/burgers_boundary_layer.rs`, son modèle dans `rsc/models/viscous_burgers.rs`. Il se lance par `cargo run --example burgers_boundary_layer` et se termine en erreur si une vérification dépasse sa tolérance. `examples/burgers_boundary_layer_plot.rs` et `examples/burgers_boundary_layer_simul.rs` rejouent les mêmes calculs et tracent les figures et l'animation de la dernière section, `cargo run --release --example burgers_boundary_layer_plot` et `cargo run --release --example burgers_boundary_layer_simul`.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source et du fichier du modèle, les résultats de sa sortie. Les courbes du schéma sont tracées à partir des solutions exactes qu'utilise l'exemple.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![Le choc visqueux initial qui avance vers la paroi, et la couche limite stationnaire exacte pour trois nombres de Reynolds](example-burgers-boundary-layer.svg)

**L'équation.** L'équation de Burgers est un modèle de mécanique des fluides sans matériau particulier derrière ([Domaines physiques](Physical-equations#équation-de-burgers-visqueuse)) :

```math
\frac{\partial u}{\partial t} + u \cdot \frac{\partial u}{\partial x} = \nu \cdot \frac{\partial^2 u}{\partial x^2}, \qquad 0 \lt x \lt 1
```

Elle est écrite sous forme **adimensionnée** : $x$ est mesuré en unités de la longueur $L$ du domaine, la vitesse $u$ en unités de la vitesse d'arrivée $U$, et le temps en unités de $L / U$, le temps que met l'écoulement entrant à traverser le domaine. La viscosité $\nu$ est alors l'inverse du **nombre de Reynolds**, $\nu = 1 / \text{Re}$, qui compare le transport de quantité de mouvement par l'écoulement à son adoucissement par la viscosité. Le terme $u \cdot \partial u / \partial x$ signifie que la vitesse se transporte elle-même : les zones rapides rattrapent les lentes et les fronts se raidissent. Le terme $`\nu \cdot \partial^2 u / \partial x^2`$ les adoucit.

**La configuration.** En $x = 0$, le fluide entre à $u = 1$ ; en $x = 1$ se trouve une paroi, où la vitesse est nulle. À $t = 0$, le domaine contient un **choc visqueux**, une marche régulière de 1 à 0 :

```math
u(x, 0) = \frac{1}{2} - \frac{1}{2} \cdot \tanh\left(\frac{x - 0{,}6}{4 \cdot \nu}\right)
```

$\tanh$, la tangente hyperbolique, passe régulièrement de −1 à +1 autour de zéro, sur une largeur de quelques unités de son argument ; ici, la marche est centrée en $x$ = 0,6 et large d'environ $4 \cdot \nu$. Sur une droite infinie, ce profil est une solution exacte de l'équation de Burgers qui se déplace sans se déformer, à la moyenne des deux vitesses de part et d'autre, $(1 + 0)/2 = 1/2$. Il atteint donc la paroi à $t$ = 0,8. La paroi l'arrête, et le profil se relaxe vers un état stationnaire. Le calcul va jusqu'à $t$ = 2,4.

**L'état stationnaire exact.** Quand rien ne change dans le temps, l'équation se réduit à $`u \cdot u' = \nu \cdot u''`$, où un prime désigne $d / dx$. Comme $u \cdot u'$ est la dérivée de $u^2/2$, on peut intégrer une fois : $`u^2/2 = \nu \cdot u' + C`$. Loin de la paroi, la vitesse atteint une valeur extérieure $A$ et ne varie plus, $u' = 0$, ce qui donne $C = A^2/2$ et

```math
\nu \cdot \frac{du}{dx} = \frac{u^2 - A^2}{2}, \qquad \text{donc} \qquad u(x) = A \cdot \tanh\left(\frac{A \cdot (1 - x)}{2 \cdot \nu}\right)
```

qui s'annule à la paroi. La valeur extérieure est fixée par la condition d'entrée $u(0) = 1$, c'est-à-dire $`A \cdot \tanh(A / (2 \cdot \nu)) = 1`$, que l'exemple résout par la méthode de Newton. Pour les trois viscosités, $A / (2 \cdot \nu)$ vaut au moins 25, et $\tanh(25)$ ne diffère de 1 que d'environ $4 \cdot 10^{-22}$ : $A$ vaut 1 en double précision.

**L'épaisseur de la couche.** L'**épaisseur à 99 %** $`\delta_{99}`$ est la distance à la paroi où la vitesse atteint 99 % de sa valeur extérieure. Avec $\text{atanh}$ la réciproque de $\tanh$ :

```math
\delta_{99} = \frac{2 \cdot \nu}{A} \cdot \text{atanh}(0{,}99) \approx 5{,}29 \cdot \nu
```

La couche est d'autant plus mince que la viscosité est faible : 0,1059, 0,0529 et 0,0265 pour $\text{Re}$ = 50, 100 et 200.

## Le problème numérique

**L'espace.** 401 nœuds, $\Delta x = 1/400$. Le modèle utilise la forme advective de l'équation et lit deux dérivées : le gradient centré $\partial u / \partial x$ et le laplacien centré à trois points $`\partial^2 u / \partial x^2`$, tous deux d'ordre 2. Un gradient centré peut osciller sur des fronts raides ([Intégrateurs spatiaux](Spatial-integrators#monotonie-et-théorème-de-godunov)), mais ici la viscosité domine à l'échelle d'une cellule : le **nombre de Reynolds de maille** $\lvert u \rvert \cdot \Delta x / \nu$, qui compare transport et adoucissement sur une cellule, vaut au plus 0,5, bien sous 2, la valeur au-delà de laquelle le schéma centré produit des oscillations.

**La résolution.** Plus la couche est mince, moins elle couvre de nœuds : $`\delta_{99} / \Delta x`$ vaut 42,3, 21,2 et 10,6 pour les trois nombres de Reynolds. L'erreur spatiale croît donc avec $\text{Re}$.

**Le temps.** RK4 est explicite : son pas est limité par la diffusion ([Stabilité numérique](Physical-equations#stabilité-numérique)). L'exemple prend le plus grand pas $\Delta t = 2{,}4 / n$, avec $n$ multiple de 8, qui garde $`\nu \cdot \Delta t / \Delta x^2`$ à 0,6 au plus, sous la limite de RK4, voisine de 0,7 : $\Delta t$ = $1{,}875 \cdot 10^{-4}$, $3{,}75 \cdot 10^{-4}$ et $7{,}5 \cdot 10^{-4}$ pour $\text{Re}$ = 50, 100 et 200. Le calcul s'arrête ainsi exactement à $t$ = 2,4, et un état est sauvegardé toutes les 0,3 unités de temps. La limite advective n'est pas atteinte : $\lvert u \rvert \cdot \Delta t / \Delta x$ vaut au plus 0,3.

**Les extrémités.** Deux conditions `Dirichlet` tiennent $u = 1$ à l'entrée et $u = 0$ à la paroi ([Conditions aux limites](Boundary-conditions#French)) ; les états sauvegardés portent ces valeurs.

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `ViscousBurgers { nu, u_l: 1.0, u_r: 0.0, x0: 0.6 }`, de `rsc/models/viscous_burgers.rs`, utilisé tel quel | renvoie $`\nu \cdot u'' - u \cdot u'`$ en chaque nœud ; son état initial est le choc visqueux |
| Maillage | une `UniformGrid1D` de 401 nœuds sur (0, 1) | les nœuds |
| Conditions aux limites | deux `Dirichlet::constant`, sur la face inférieure (1) et la face supérieure (0) | entrée et paroi |
| Domaine et scénario | `Domain::new("channel", …).with_boundary_conditions(…)`, puis `Scenario::multi` | un domaine avec ses conditions |
| Calculateurs | `FDGradientCalculator` avec `FDScheme::Central`, `FDLaplacianCalculator` | fournissent $u'$ et $u''$ comme variables de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(2.4, StepControl::Fixed { dt }).saving_every(n / 8), IntegratorKind::RK4)`, plus les calculateurs | temps final, pas fixe, huit états sauvegardés |
| Solveur | `RK4Solver.solve(&scenario, &config)`, une fois par nombre de Reynolds | fait avancer le calcul |

```mermaid
flowchart TD
    M["ViscousBurgers\nν, entrée 1, paroi 0, choc en 0,6"] --> D["Domaine channel\ndeux conditions Dirichlet"]
    G["UniformGrid1D\n401 nœuds de 0 à 1"] --> D
    D --> S["Scenario::multi"]
    C["Calculateurs\ngradient centré, laplacien"] --> K["SolverConfiguration\nt final 2,4, pas fixe, RK4"]
    S --> R["RK4Solver::solve\npour Re = 50, 100, 200"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Vérifications\nprofil, épaisseur à 99 %, stationnarité"]
```

## Résultat et comparaison avec la solution exacte

L'exemple compare l'état à $t$ = 2,4 au profil stationnaire exact, sur toute la couche et par son épaisseur à 99 %, localisée sur la grille par interpolation linéaire entre les deux nœuds qui encadrent $0{,}99 \cdot A$ :

| Re | $\nu$ | Écart de profil (max sur les nœuds) | Tolérance | $`\delta_{99}`$ calculée | $`\delta_{99}`$ exacte | Écart relatif | Tolérance |
|---|---|---|---|---|---|---|---|
| 50 | 0,02 | $5{,}84 \cdot 10^{-4}$ | $1{,}2 \cdot 10^{-3}$ | 0,10576 | 0,10587 | $1{,}0 \cdot 10^{-3}$ | $2 \cdot 10^{-3}$ |
| 100 | 0,01 | $2{,}35 \cdot 10^{-3}$ | $5 \cdot 10^{-3}$ | 0,05268 | 0,05293 | $4{,}9 \cdot 10^{-3}$ | $10^{-2}$ |
| 200 | 0,005 | $9{,}59 \cdot 10^{-3}$ | $2 \cdot 10^{-2}$ | 0,02605 | 0,02647 | $1{,}56 \cdot 10^{-2}$ | $3 \cdot 10^{-2}$ |

![Les couches limites stationnaires à t = 2,4 pour Re = 50, 100 et 200, vitesse en fonction de la distance à la paroi, les profils exacts en traits, RK4 en points et les épaisseurs à 99 % exactes en pointillés](burgers_boundary_layer_profiles.svg)

La vitesse monte de zéro à la paroi jusqu'à sa valeur extérieure, et les points de RK4 tombent sur les profils exacts. Chaque fois que $\text{Re}$ double, la couche devient deux fois plus mince : les épaisseurs à 99 % en pointillés tombent à 0,106, 0,053 et 0,026, et la couche la plus raide, à $\text{Re}$ = 200, ne couvre qu'une dizaine de nœuds.

**La couche est stationnaire.** La plus grande variation entre les états sauvegardés à $t$ = 2,1 et 2,4 vaut $2{,}1 \cdot 10^{-8}$ pour $\text{Re}$ = 50 et zéro pour les deux autres, quatre ordres de grandeur sous l'écart de profil : c'est bien l'état stationnaire qui est comparé.

**D'où viennent les écarts.** Ils sont spatiaux : les deux convergent à l'ordre 2, mesuré sur 201, 401 et 801 nœuds. Ils croissent avec $\text{Re}$ parce que la couche couvre moins de nœuds, et ne dépendent que de $\Delta x / \nu$ : $\text{Re}$ = 50 sur 201 nœuds donne les mêmes écarts que $\text{Re}$ = 100 sur 401 nœuds, puisque le profil exact ne dépend de $x$ qu'à travers $(1 - x) / \nu$.

![Les trois couches en fonction de (1 − x) / ν, tous les nœuds, sur la courbe tanh de la moitié de cette variable](burgers_boundary_layer_collapse.svg)

Tracées en fonction de $(1 - x) / \nu$, les trois couches ne forment qu'une courbe, $`\tanh\left((1 - x) / (2 \cdot \nu)\right)`$, puisque $A$ = 1 à la précision double. Dans cette variable, les nœuds sont espacés de $\Delta x / \nu$, soit 0,125, 0,25 et 0,5 : à $\text{Re}$ = 200, les points sont quatre fois plus espacés, et ce sont les seuls dont l'écart à la courbe se voit, vers $(1 - x) / \nu$ = 2, là où le profil se courbe le plus.

Le graphique de référence produit par `viscous_burgers_plot` montre une autre expérience, le choc mobile seul, sur un domaine sans paroi et avec une autre viscosité ; il n'est pas repris ici.

![Animation : les chocs visqueux de Re = 50, 100 et 200 qui atteignent la paroi et se relaxent en couches limites, de t = 0 à 2,4](burgers_boundary_layer_simul.svg)

L'animation rejoue les trois calculs, sauvegardés 100 fois jusqu'à $t$ = 2,4. Les chocs, plus larges quand $\text{Re}$ est plus faible, avancent vers la paroi à la vitesse 1/2 et l'atteignent à $t$ = 0,8 ; la paroi les arrête, et chacun s'établit en couche limite bien avant $t$ = 1,2. La barre de temps indique l'image affichée. Elle se joue sur le wiki et dans un navigateur ; une visionneuse qui ne joue pas les animations SVG affiche la première image.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#équation-de-burgers-visqueuse) — l'équation de Burgers parmi les autres domaines
- [Intégrateurs spatiaux](Spatial-integrators#French) — les stencils centrés et leur ordre
- [Conditions aux limites](Boundary-conditions#French) — comment l'entrée et la paroi sont tenues
