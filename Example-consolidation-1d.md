<a name="English"></a>
# Example: Terzaghi consolidation of a clay layer

🇬🇧 English | [🇫🇷 Français](#French)

A saturated clay layer is loaded suddenly. At first the water in its pores carries the whole load, as an excess pressure; that pressure then dissipates over years as the water drains out, and the clay settles. The example follows this **consolidation** in physical units with oxiflow and checks it against Terzaghi's series solution, both the pressure profiles and the average degree of consolidation.

Source: `examples/consolidation_1d.rs` in the repository, with the model, the run and Terzaghi's series in `rsc/models/consolidation_1d.rs`. Run it with `cargo run --example consolidation_1d`; it exits with an error if a check exceeds its tolerance. `examples/consolidation_1d_plot.rs` replays the same run and draws the figures of the last section, `cargo run --release --example consolidation_1d_plot`.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source, the results from its output. The pressure profiles of the diagram are drawn from the series solution the example uses.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![A clay layer between two drained sand layers under a load, and the exact pore-pressure profiles at five times](example-consolidation-1d.svg)

**Flow in a porous medium.** A soil is a skeleton of solid grains with pores between them. Below the water table the pores are full of water, which can flow through them. **Darcy's law** gives the flow: water moves from high to low pressure, at a discharge per unit area

```math
q = -\frac{k}{\gamma_w} \cdot \frac{\partial u}{\partial z}
```

where $u$ is the water pressure, $z$ the depth, $k$ the **hydraulic conductivity** of the soil (in m/s: very small for a clay, large for a sand) and $`\gamma_w`$ the unit weight of water (about 9.81 kN/m³). It has the same form as Fick's or Fourier's law: a flux proportional to the slope, from high to low.

**Effective stress.** A load applied on a saturated soil is shared between the grains and the water. Terzaghi's principle of effective stress says that the total stress $\sigma$ is the sum of the stress carried by the skeleton, the **effective stress** $\sigma'$, and the pore pressure: $\sigma = \sigma' + u$. Only the effective stress compresses the skeleton. Water itself is nearly incompressible, so when a load is applied suddenly, the skeleton cannot compress until water has left the pores, and the whole load first appears as an **excess pore pressure**, above the hydrostatic pressure the water had before.

**Consolidation.** As the water drains towards a permeable layer, the excess pressure falls, the effective stress rises by the same amount, and the clay compresses: the ground settles. Writing that the water leaving a slice equals the decrease in volume of that slice, with Darcy's law for the water and a compressibility $`m_v`$ for the skeleton (the relative decrease in volume per unit increase of effective stress), gives **Terzaghi's equation**:

```math
\frac{\partial u}{\partial t} = c_v \cdot \frac{\partial^2 u}{\partial z^2}, \qquad c_v = \frac{k}{m_v \cdot \gamma_w}
```

$`c_v`$ is the **coefficient of consolidation**, in m²/s. The example uses its value directly, $`c_v`$ = 1 m²/year ($3.169 \cdot 10^{-8}$ m²/s, with the Julian year of 365.25 days), without separating $k$ and $`m_v`$. Here $u$ denotes the excess pore pressure only.

**The setup.** A clay layer 4 m thick lies between two sand layers, which drain freely: at both faces the excess pressure is zero. At $t$ = 0 a load of 100 kPa is applied, so $u$ = 100 kPa everywhere inside the layer. Water drains up and down, each half of the layer towards its nearest face: the **drainage path** is $`H_{dr}`$ = 2 m. By symmetry, no water crosses the mid-plane, which behaves as an impermeable boundary: the upper half of this run is also the consolidation of a 2 m layer drained at its top only and resting on an impermeable base.

**Terzaghi's series solution.** Time is measured by the **time factor** $`T_v = c_v \cdot t / H_{dr}^2`$, dimensionless: here $`T_v`$ = 1 is 4 years. With $z$ measured from the top face and $`M_m = \pi \cdot (2 m + 1) / 2`$:

```math
u(z, t) = \sum_{m \ge 0} \frac{2 \cdot u_0}{M_m} \cdot \sin\left(\frac{M_m \cdot z}{H_{dr}}\right) \cdot \exp\left(-M_m^2 \cdot T_v\right)
```

As for the heat equation, each term is a mode that decays at its own rate; the slowest, $m = 0$, controls the end of the consolidation. The curves of $u$ against depth at given times are called **isochrones**. The **average degree of consolidation** $U$ measures how far the consolidation has gone. Take the mean $\bar{u}$ of the excess pressure over the whole thickness of the layer, divide it by the initial pressure $`u_0`$, and subtract that ratio from 1: $`U = 1 - \bar{u} / u_0`$. $U$ is 0 when the load is applied, while all the excess pressure is still there, and tends to 1 as it disappears. Since the settlement follows the effective stress, which takes over the pressure lost by the water, $U$ is also the fraction of the final settlement already reached. For the series solution:

```math
U(T_v) = 1 - \sum_{m \ge 0} \frac{2}{M_m^2} \cdot \exp\left(-M_m^2 \cdot T_v\right)
```

Both series are infinite; the example stops each one when a bound on everything left out falls below $10^{-12}$ kPa for $u$ and $10^{-14}$ for $U$, so the reference values are exact to well below the computed errors.

## The numerical problem

**Space.** 101 nodes over the 4 m, $\Delta z$ = 4 cm. The model reads one context value, the centred three-point Laplacian of the pressure, of second order, and multiplies it by $`c_v`$. The two faces are held at zero by `Dirichlet` conditions ([Boundary conditions](Boundary-conditions#English)).

**The impermeable base without a condition.** The run is symmetric about $z$ = 2 m, so the node on the mid-plane has neighbours with equal values on either side. That is the second-order mirror form of a zero-flux condition. The upper half of the run therefore gives the case of a layer on an impermeable base, to second order, without a dedicated boundary condition: the crate does not provide a zero-flux condition of that order on boundary regions (its zero-gradient condition, `DanckwertsOutlet`, is of first order). The example reports how far the computed state departs from symmetry.

**Time.** The initial data are discontinuous at the faces: 100 kPa just inside, 0 on the face. That jump excites the fastest, stiffest modes of the grid. BDF2 is L-stable and damps them within a few steps ([Temporal integration](Temporal-integration#English)). The step is $`\Delta T_v`$ = 0.005, about 7.3 days, for which $`c_v \cdot \Delta t / \Delta z^2`$ = 12.5: 25 times the explicit limit. The problem is linear, and at that value one Newton correction converges, so the solver keeps its default budget of one iteration. The run goes to $`T_v`$ = 1, four years.

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `Consolidation1D`, defined in `rsc/models/consolidation_1d.rs` | returns $`c_v \cdot u''`$ at every node; its initial state is 100 kPa |
| Mesh | a `UniformGrid1D` of 101 nodes over 4 m | the nodes |
| Boundary conditions | two `Dirichlet::constant(…, 0.0)`, on the lower and upper faces | the drained faces |
| Domain and scenario | `Domain::new("clay", …).with_boundary_conditions(…)`, then `Scenario::multi` | one domain with its conditions |
| Calculator | `FDLaplacianCalculator` | provides $u''$ as a context variable |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), IntegratorKind::BDF2)`, plus the calculator | end time, fixed step, saved states |
| Solver | `BDF2Solver::new().solve(&scenario, &config)` | advances the run |

```mermaid
flowchart TD
    M["Consolidation1D\ncv, initial pressure 100 kPa"] --> D["Domain clay\ntwo Dirichlet conditions at 0"]
    G["UniformGrid1D\n101 nodes over 4 m"] --> D
    D --> S["Scenario::multi"]
    C["FDLaplacianCalculator"] --> K["SolverConfiguration\nstep 7.3 days, BDF2"]
    S --> R["BDF2Solver::solve"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Checks\nisochrones, degree of consolidation, symmetry"]
```

## Result and comparison with the exact solution

**Isochrones**, largest difference over the nodes between the computed and the series pressure; checked from $`T_v`$ = 0.1 with a tolerance of $3 \cdot 10^{-2}$ kPa:

| $`T_v`$ | Time | Error | Departure from symmetry (reported) |
|---|---|---|---|
| 0.05 (reported) | 0.2 years | $1.15 \cdot 10^{-1}$ kPa | |
| 0.1 | 0.4 years | $1.31 \cdot 10^{-2}$ kPa | $4.3 \cdot 10^{-7}$ kPa |
| 0.2 | 0.8 years | $7.38 \cdot 10^{-3}$ kPa | $1.3 \cdot 10^{-7}$ kPa |
| 0.5 | 2 years | $2.66 \cdot 10^{-3}$ kPa | $1.5 \cdot 10^{-7}$ kPa |
| 1 | 4 years | $1.18 \cdot 10^{-3}$ kPa | $3.0 \cdot 10^{-9}$ kPa |

At early times the profile error is dominated by the discontinuity at the faces, which the grid cannot represent; at $`T_v`$ = 0.05 it is reported, not checked. It then falls steadily, and it converges at second order in space (measured on 51, 101 and 201 nodes at $`T_v`$ = 0.1 and 0.5).

![Isochrones: excess pore pressure across the 4 m layer at Tv = 0.05, 0.1, 0.2, 0.5 and 1, depth downwards, Terzaghi's series as lines and BDF2 as dots, the initial state in grey and the mid-plane dashed](consolidation_1d_isochrones.svg)

The BDF2 dots lie on the series at every time factor drawn. Each isochrone is symmetric about the dashed mid-plane and crosses it vertically: the pressure gradient, hence the flow of water, is zero there, which is why the upper half of the run also describes a 2 m layer on an impermeable base. The pressure falls first near the drained faces, where the isochrone at $`T_v`$ = 0.05 is still steep, and the mid-plane, farthest from the drains, is the last to lose its pressure: about a tenth of the load remains there after four years.

**Average degree of consolidation**, computed by the trapezoidal rule over the layer; tolerance $10^{-4}$:

| $`T_v`$ | Computed | Series | Error |
|---|---|---|---|
| 0.05 | 0.252291 | 0.252313 | $2.2 \cdot 10^{-5}$ |
| 0.1 | 0.356858 | 0.356823 | $3.4 \cdot 10^{-5}$ |
| 0.2 | 0.504113 | 0.504088 | $2.6 \cdot 10^{-5}$ |
| 0.5 | 0.763953 | 0.763950 | $2.7 \cdot 10^{-6}$ |
| 1 | 0.931258 | 0.931260 | $1.9 \cdot 10^{-6}$ |

The degree of consolidation is an average, so it is accurate even at $`T_v`$ = 0.05, where the profile itself is not yet: the error at the faces is local and largely cancels in the mean. Half the settlement is reached at about $`T_v`$ = 0.2, that is 0.8 years, and 93 % after four years.

![Average degree of consolidation U against the time factor Tv on a logarithmic axis, U downwards, Terzaghi's series as a line and the computed values as dots](consolidation_1d_degree.svg)

The figure follows the soil-mechanics convention: $`T_v`$ on a logarithmic axis and $U$ increasing downwards. The dots come from the same run saved at every step, $`T_v`$ every 0.005. They lie on the series except at the first step, where the dot sits visibly above the curve: one step after the load, the computed mean still bears the jump at the faces. That gap closes within a few steps, and from $`T_v`$ = 0.05 the error is that of the table.

## Where to go next

- [Physical domains and equations](Physical-equations#flow-in-porous-media) — flow in porous media among the other domains, and unsaturated soils
- [Temporal integration](Temporal-integration#English) — L-stability and stiff problems
- [Boundary conditions](Boundary-conditions#English) — the drained faces

---

<a name="French"></a>
# Exemple : consolidation de Terzaghi d'une couche d'argile

[🇬🇧 English](#English) | 🇫🇷 Français

Une couche d'argile saturée est chargée brusquement. L'eau de ses pores porte d'abord toute la charge, sous forme de surpression ; cette pression se dissipe ensuite pendant des années à mesure que l'eau s'évacue, et l'argile se tasse. L'exemple suit cette **consolidation** en unités physiques avec oxiflow et la compare à la solution en série de Terzaghi, pour les profils de pression comme pour le degré moyen de consolidation.

Source : `examples/consolidation_1d.rs` dans le dépôt, le modèle, le calcul et les séries de Terzaghi dans `rsc/models/consolidation_1d.rs`. Il se lance par `cargo run --example consolidation_1d` et se termine en erreur si une vérification dépasse sa tolérance. `examples/consolidation_1d_plot.rs` rejoue le même calcul et trace les figures de la dernière section, `cargo run --release --example consolidation_1d_plot`.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source, les résultats de sa sortie. Les profils de pression du schéma sont tracés à partir de la solution en série qu'utilise l'exemple.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![Une couche d'argile entre deux couches de sable drainées, sous une charge, et les profils exacts de surpression interstitielle à cinq instants](example-consolidation-1d.svg)

**L'écoulement en milieu poreux.** Un sol est un squelette de grains solides séparés par des pores. Sous la nappe, les pores sont pleins d'eau, qui peut y circuler. La **loi de Darcy** donne l'écoulement : l'eau va des fortes vers les faibles pressions, avec un débit par unité de surface

```math
q = -\frac{k}{\gamma_w} \cdot \frac{\partial u}{\partial z}
```

où $u$ est la pression de l'eau, $z$ la profondeur, $k$ la **conductivité hydraulique** du sol (en m/s : très petite pour une argile, grande pour un sable) et $`\gamma_w`$ le poids volumique de l'eau (environ 9,81 kN/m³). Elle a la même forme que la loi de Fick ou de Fourier : un flux proportionnel à la pente, des fortes vers les faibles valeurs.

**La contrainte effective.** Une charge appliquée à un sol saturé se partage entre les grains et l'eau. Le principe de la contrainte effective de Terzaghi dit que la contrainte totale $\sigma$ est la somme de la contrainte portée par le squelette, la **contrainte effective** $\sigma'$, et de la pression interstitielle : $\sigma = \sigma' + u$. Seule la contrainte effective comprime le squelette. L'eau étant presque incompressible, quand une charge est appliquée brusquement, le squelette ne peut se comprimer qu'une fois l'eau sortie des pores, et toute la charge apparaît d'abord comme une **surpression interstitielle**, au-dessus de la pression hydrostatique qu'avait l'eau auparavant.

**La consolidation.** À mesure que l'eau s'évacue vers une couche perméable, la surpression diminue, la contrainte effective augmente d'autant, et l'argile se comprime : le sol tasse. En écrivant que l'eau qui quitte une tranche égale la diminution de volume de cette tranche, avec la loi de Darcy pour l'eau et une compressibilité $`m_v`$ pour le squelette (la diminution relative de volume par unité d'augmentation de la contrainte effective), on obtient l'**équation de Terzaghi** :

```math
\frac{\partial u}{\partial t} = c_v \cdot \frac{\partial^2 u}{\partial z^2}, \qquad c_v = \frac{k}{m_v \cdot \gamma_w}
```

$`c_v`$ est le **coefficient de consolidation**, en m²/s. L'exemple utilise directement sa valeur, $`c_v`$ = 1 m²/an ($3{,}169 \cdot 10^{-8}$ m²/s, avec l'année julienne de 365,25 jours), sans séparer $k$ et $`m_v`$. Ici, $u$ désigne la seule surpression interstitielle.

**La configuration.** Une couche d'argile de 4 m d'épaisseur est comprise entre deux couches de sable qui drainent librement : sur les deux faces, la surpression est nulle. À $t$ = 0, une charge de 100 kPa est appliquée, donc $u$ = 100 kPa partout dans la couche. L'eau s'évacue vers le haut et vers le bas, chaque moitié de la couche vers sa face la plus proche : le **chemin de drainage** vaut $`H_{dr}`$ = 2 m. Par symétrie, aucune eau ne traverse le plan médian, qui se comporte comme une limite imperméable : la moitié supérieure de ce calcul est aussi la consolidation d'une couche de 2 m drainée seulement en haut et reposant sur une base imperméable.

**La solution en série de Terzaghi.** Le temps se mesure par le **facteur temps** $`T_v = c_v \cdot t / H_{dr}^2`$, sans dimension : ici, $`T_v`$ = 1 correspond à 4 ans. Avec $z$ compté depuis la face supérieure et $`M_m = \pi \cdot (2 m + 1) / 2`$ :

```math
u(z, t) = \sum_{m \ge 0} \frac{2 \cdot u_0}{M_m} \cdot \sin\left(\frac{M_m \cdot z}{H_{dr}}\right) \cdot \exp\left(-M_m^2 \cdot T_v\right)
```

Comme pour l'équation de la chaleur, chaque terme est un mode qui décroît à sa propre vitesse ; le plus lent, $m = 0$, règle la fin de la consolidation. Les courbes de $u$ en fonction de la profondeur à des instants donnés s'appellent des **isochrones**. Le **degré moyen de consolidation** $U$ mesure l'avancement de la consolidation. On prend la moyenne $\bar{u}$ de la surpression sur toute l'épaisseur de la couche, on la divise par la surpression initiale $`u_0`$, et on retranche ce rapport de 1 : $`U = 1 - \bar{u} / u_0`$. $U$ vaut 0 au moment du chargement, quand toute la surpression est encore là, et tend vers 1 à mesure qu'elle disparaît. Comme le tassement suit la contrainte effective, qui reprend la pression perdue par l'eau, $U$ est aussi la fraction du tassement final déjà atteinte. Pour la solution en série :

```math
U(T_v) = 1 - \sum_{m \ge 0} \frac{2}{M_m^2} \cdot \exp\left(-M_m^2 \cdot T_v\right)
```

Les deux séries sont infinies ; l'exemple arrête chacune quand une borne de tout ce qui est laissé de côté passe sous $10^{-12}$ kPa pour $u$ et $10^{-14}$ pour $U$ : les valeurs de référence sont exactes bien en deçà des écarts calculés.

## Le problème numérique

**L'espace.** 101 nœuds sur les 4 m, $\Delta z$ = 4 cm. Le modèle lit une seule valeur de contexte, le laplacien centré à trois points de la pression, d'ordre 2, et la multiplie par $`c_v`$. Les deux faces sont tenues à zéro par des conditions `Dirichlet` ([Conditions aux limites](Boundary-conditions#French)).

**La base imperméable sans condition.** Le calcul est symétrique par rapport à $z$ = 2 m : le nœud du plan médian a donc, de part et d'autre, des voisins de même valeur. C'est la forme miroir, d'ordre 2, d'une condition de flux nul. La moitié supérieure du calcul donne donc le cas d'une couche sur base imperméable, à l'ordre 2, sans condition aux limites dédiée : le crate ne fournit pas de condition de flux nul de cet ordre sur les régions de bord (sa condition de gradient nul, `DanckwertsOutlet`, est d'ordre 1). L'exemple rapporte l'écart de l'état calculé à la symétrie.

**Le temps.** Les données initiales sont discontinues aux faces : 100 kPa juste à l'intérieur, 0 sur la face. Ce saut excite les modes les plus rapides, les plus raides, de la grille. BDF2 est L-stable et les amortit en quelques pas ([Intégration temporelle](Temporal-integration#French)). Le pas vaut $`\Delta T_v`$ = 0,005, environ 7,3 jours, pour lequel $`c_v \cdot \Delta t / \Delta z^2`$ = 12,5 : 25 fois la limite explicite. Le problème est linéaire, et à cette valeur une seule correction de Newton converge ; le solveur garde donc son budget par défaut d'une itération. Le calcul va jusqu'à $`T_v`$ = 1, quatre ans.

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `Consolidation1D`, défini dans `rsc/models/consolidation_1d.rs` | renvoie $`c_v \cdot u''`$ en chaque nœud ; son état initial vaut 100 kPa |
| Maillage | une `UniformGrid1D` de 101 nœuds sur 4 m | les nœuds |
| Conditions aux limites | deux `Dirichlet::constant(…, 0.0)`, sur les faces inférieure et supérieure | les faces drainées |
| Domaine et scénario | `Domain::new("clay", …).with_boundary_conditions(…)`, puis `Scenario::multi` | un domaine avec ses conditions |
| Calculateur | `FDLaplacianCalculator` | fournit $u''$ comme variable de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), IntegratorKind::BDF2)`, plus le calculateur | temps final, pas fixe, états sauvegardés |
| Solveur | `BDF2Solver::new().solve(&scenario, &config)` | fait avancer le calcul |

```mermaid
flowchart TD
    M["Consolidation1D\ncv, pression initiale 100 kPa"] --> D["Domaine clay\ndeux conditions Dirichlet à 0"]
    G["UniformGrid1D\n101 nœuds sur 4 m"] --> D
    D --> S["Scenario::multi"]
    C["FDLaplacianCalculator"] --> K["SolverConfiguration\npas de 7,3 jours, BDF2"]
    S --> R["BDF2Solver::solve"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Vérifications\nisochrones, degré de consolidation, symétrie"]
```

## Résultat et comparaison avec la solution exacte

**Isochrones**, plus grande différence sur les nœuds entre la pression calculée et celle de la série ; vérifiées à partir de $`T_v`$ = 0,1 avec une tolérance de $3 \cdot 10^{-2}$ kPa :

| $`T_v`$ | Instant | Écart | Écart à la symétrie (rapporté) |
|---|---|---|---|
| 0,05 (rapporté) | 0,2 an | $1{,}15 \cdot 10^{-1}$ kPa | |
| 0,1 | 0,4 an | $1{,}31 \cdot 10^{-2}$ kPa | $4{,}3 \cdot 10^{-7}$ kPa |
| 0,2 | 0,8 an | $7{,}38 \cdot 10^{-3}$ kPa | $1{,}3 \cdot 10^{-7}$ kPa |
| 0,5 | 2 ans | $2{,}66 \cdot 10^{-3}$ kPa | $1{,}5 \cdot 10^{-7}$ kPa |
| 1 | 4 ans | $1{,}18 \cdot 10^{-3}$ kPa | $3{,}0 \cdot 10^{-9}$ kPa |

Aux premiers instants, l'écart de profil est dominé par la discontinuité aux faces, que la grille ne peut pas représenter ; à $`T_v`$ = 0,05, il est rapporté, pas vérifié. Il diminue ensuite régulièrement, et converge à l'ordre 2 en espace (mesuré sur 51, 101 et 201 nœuds à $`T_v`$ = 0,1 et 0,5).

![Isochrones : surpression interstitielle dans la couche de 4 m à Tv = 0,05, 0,1, 0,2, 0,5 et 1, profondeur vers le bas, la série de Terzaghi en traits et BDF2 en points, l'état initial en gris et le plan médian en pointillés](consolidation_1d_isochrones.svg)

Les points de BDF2 tombent sur la série à chaque facteur temps tracé. Chaque isochrone est symétrique par rapport au plan médian en pointillés et le traverse verticalement : le gradient de pression, donc l'écoulement de l'eau, y est nul, et c'est pourquoi la moitié supérieure du calcul décrit aussi une couche de 2 m sur base imperméable. La pression baisse d'abord près des faces drainées, où l'isochrone à $`T_v`$ = 0,05 est encore raide, et le plan médian, le plus éloigné des drains, est le dernier à perdre sa pression : il y reste environ un dixième de la charge au bout de quatre ans.

**Degré moyen de consolidation**, calculé par la méthode des trapèzes sur la couche ; tolérance $10^{-4}$ :

| $`T_v`$ | Calculé | Série | Écart |
|---|---|---|---|
| 0,05 | 0,252291 | 0,252313 | $2{,}2 \cdot 10^{-5}$ |
| 0,1 | 0,356858 | 0,356823 | $3{,}4 \cdot 10^{-5}$ |
| 0,2 | 0,504113 | 0,504088 | $2{,}6 \cdot 10^{-5}$ |
| 0,5 | 0,763953 | 0,763950 | $2{,}7 \cdot 10^{-6}$ |
| 1 | 0,931258 | 0,931260 | $1{,}9 \cdot 10^{-6}$ |

Le degré de consolidation est une moyenne : il est précis dès $`T_v`$ = 0,05, quand le profil lui-même ne l'est pas encore, car l'écart aux faces est local et se compense en grande partie dans la moyenne. La moitié du tassement est atteinte vers $`T_v`$ = 0,2, soit 0,8 an, et 93 % au bout de quatre ans.

![Degré moyen de consolidation U en fonction du facteur temps Tv sur un axe logarithmique, U vers le bas, la série de Terzaghi en trait et les valeurs calculées en points](consolidation_1d_degree.svg)

La figure suit la convention de la mécanique des sols : $`T_v`$ sur un axe logarithmique et $U$ croissant vers le bas. Les points viennent du même calcul sauvegardé à chaque pas, $`T_v`$ tous les 0,005. Ils tombent sur la série, sauf au premier pas, où le point est nettement au-dessus de la courbe : un pas après la mise en charge, la moyenne calculée porte encore le saut aux faces. Cet écart se résorbe en quelques pas, et à partir de $`T_v`$ = 0,05 l'écart est celui du tableau.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#écoulement-en-milieu-poreux) — l'écoulement en milieu poreux parmi les autres domaines, et les sols non saturés
- [Intégration temporelle](Temporal-integration#French) — L-stabilité et problèmes raides
- [Conditions aux limites](Boundary-conditions#French) — les faces drainées
