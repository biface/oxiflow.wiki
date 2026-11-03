<a name="English"></a>
# Example: competitive frontal analysis

🇬🇧 English | [🇫🇷 Français](#French)

A chromatography column, clean at the start, is fed continuously with a mixture of two solutes that compete for the same adsorption sites. Each solute leaves the column behind its own concentration front, and between the two fronts the less retained solute comes out *above* its feed concentration. The example computes this with oxiflow and checks it against the exact solution of the equilibrium theory.

Source: `examples/competitive_frontal_analysis.rs` in the repository, with its model in `rsc/models/langmuir_multi.rs`. Run it with `cargo run --example competitive_frontal_analysis`; it exits with an error if a check exceeds its tolerance.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source and from the model file, the results from its output.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![A packed column fed with two solutes, and the concentrations along it at t = 300 s](example-competitive-frontal-analysis-column.svg)

**The column.** A tube 0.25 m long is packed with porous grains. A liquid flows through the spaces between the grains; the fraction of the volume it occupies, the **porosity** $\varepsilon$, is 0.4. The flow rate per unit cross-section is $v$ = 1 mm/s, so the liquid itself moves between the grains at $`u_e = v / \varepsilon`$ = 2.5 mm/s and would cross the column in $`L / u_e`$ = 100 s.

**Adsorption.** Each solute sticks to the grains and comes off again. At equilibrium, the amount $`q_i`$ held on the grains depends on the concentrations $`c_1`$ and $`c_2`$ in the liquid through the **isotherm**:

```math
q_i = \lambda \cdot c_i + \frac{\bar{N} \cdot K_i \cdot c_i}{1 + K_1 \cdot c_1 + K_2 \cdot c_2}
```

The second term is the competitive Langmuir isotherm: there are $\bar{N}$ = 1.2 mol/L of sites, solute $i$ occupies them with an affinity $`K_i`$ (1.1 L/mol for solute 1, 1.7 L/mol for solute 2), and the denominator expresses the competition: the more sites one solute takes, the fewer remain for the other. The first term, with $\lambda$ = 1, is a linear part, the same for both solutes.

**The experiment.** At $t$ = 0 the column holds no solute. From then on, the inlet is fed with 0.1 mol/L of each solute, and the concentrations are recorded at the outlet. This is a **frontal analysis**: the feed is a step, not a pulse.

**What happens.** Solute 2, which has the higher affinity, is slowed down more and arrives last. Solute 1 runs ahead and, in the region the slower solute has not yet reached, occupies sites that solute 2 will later take from it. When solute 2 arrives, it displaces solute 1 from those sites back into the liquid, which then carries more solute 1 than the feed contains. At the outlet, solute 1 appears first at a concentration of 0.1286 mol/L, about 29 % above its feed; it drops back to 0.1 mol/L when solute 2 arrives. This overshoot is called the **roll-up**.

**The exact solution.** Without dispersion, and with the phases always at equilibrium (the *ideal* model), the solution is known exactly: it is made of two jumps, the **shocks**, that travel at constant speeds. A shock across which the concentrations change by $\Delta c$ and the adsorbed amounts by $\Delta q$ travels at

```math
\text{speed} = \frac{u_e}{1 + F_e \cdot \Delta q / \Delta c}, \qquad F_e = \frac{1 - \varepsilon}{\varepsilon} = 1.5
```

the same for both solutes that jump across it (the Rankine–Hugoniot condition, the conservation law written across a jump). The more a solute adsorbs per unit of concentration, the slower its front. Writing that the second shock carries both solutes at the same speed gives the height of the plateau, $`c_1^*`$ = 0.12861 mol/L, as the root of a quadratic equation, and the outlet arrival times follow:

| | Carries | Arrival at the outlet |
|---|---|---|
| Shock 1 | solute 1, from 0 to the plateau $`c_1^*`$ | 423.46 s |
| Shock 2 | solute 2 from 0 to 0.1, solute 1 from $`c_1^*`$ down to 0.1 | 489.06 s |

Without competition (very dilute solutes, where the denominator of the isotherm stays close to 1), the fronts would arrive at 448.0 s and 556.0 s with no plateau above the feed. The competition makes both fronts faster and produces the roll-up.

## The numerical problem

**The equation.** For each solute, the conserved quantity is what the liquid carries plus what the grains hold; only the liquid moves:

```math
\frac{\partial c_i}{\partial t} + F_e \cdot \frac{\partial q_i}{\partial t} + u_e \cdot \frac{\partial c_i}{\partial z} = 0, \qquad 0 \lt z \lt L
```

**From adsorbed amounts back to concentrations.** The state the model advances is the pair of concentrations $`(c_1, c_2)`$. Since each $`q_i`$ depends on both, its rate of change involves both rates of change, by the chain rule:

```math
\frac{\partial q_i}{\partial t} = \frac{\partial q_i}{\partial c_1} \cdot \frac{\partial c_1}{\partial t} + \frac{\partial q_i}{\partial c_2} \cdot \frac{\partial c_2}{\partial t}
```

At each node, the two equations are therefore two linear equations in the two unknown rates $`\partial c_1 / \partial t`$ and $`\partial c_2 / \partial t`$, with coefficients $`1 + F_e \cdot \partial q_i / \partial c_i`$ on the diagonal and $`F_e \cdot \partial q_i / \partial c_j`$ off it. The model computes the four derivatives of the isotherm from its formula and solves that small system at every node, at every evaluation.

**Space.** The slope $`\partial c_i / \partial z`$ is approximated by a first-order **upwind** difference, $`(c_{i,k} - c_{i,k-1}) / \Delta z`$ at node $k$, which looks only at the side the liquid comes from. It is monotone, so the shocks produce no oscillations; its price is a numerical diffusion that slightly smears them ([Spatial integrators](Spatial-integrators#monotonicity-and-godunovs-theorem)). At the inlet node, the missing upstream neighbour is the feed concentration.

Although the equation is written in the concentrations, the scheme conserves the solutes exactly: the flux $`u_e \cdot c_i`$ is linear, the small system above gives the exact rate of change of $`c_i + F_e \cdot q_i`$ at each node, and the upwind differences cancel in pairs when summed over the column. This is why the computed fronts travel at the speeds of the exact shocks.

**Grid and time.** 401 nodes, so $\Delta z$ = 0.625 mm. The fastest wave in the solution moves at 0.65 mm/s, which gives a Courant number of 0.52 for a step of 0.5 s: RK4 is well within its stability limit ([Numerical stability](Physical-equations#numerical-stability)). The run goes to $t$ = 600 s, and every step is saved.

## Organisation with oxiflow

The example follows the WHAT/HOW separation of oxiflow: the **scenario** says what is solved, the **solver configuration** how.

| Part | In the example | Role |
|---|---|---|
| Model | `LangmuirMulti`, built by `ascorbic_erythorbic` with a `TemporalInjection::SustainedStep` feed | returns $`d\mathbf{c}/dt`$ at every node: isotherm, two-by-two system, upwind slopes |
| Mesh | `column_grid(401)`, a `UniformGrid1D` from 0 to 0.25 m | the nodes and their spacing |
| Scenario | `Scenario::single(model, mesh)` | one domain, no coupling |
| Calculators | `gradient_calculators`: one `FDGradientCalculator` per solute, `FDScheme::Backward`, one column of the state each | provide the upwind slopes as context variables |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(600.0, StepControl::Fixed { dt: 0.5 }), IntegratorKind::RK4)`, plus the calculators | end time, fixed step, integrator |
| Solver | `RK4Solver.solve(&scenario, &config)` | returns a `SimulationResult` with every saved state |

The state is a `VectorField` with one column per solute. The boundary conditions of the crate apply to scalar states only, so the inlet is closed by the model itself: it uses the feed profile as the value upstream of node 0, at the current time. No condition is needed at the outlet, since with the upwind scheme nothing there depends on what lies downstream.

```mermaid
flowchart TD
    A["LangmuirMulti\nisotherm, porosity, velocity, feed profile"] --> S["Scenario::single"]
    B["column_grid\n401 nodes on 0.25 m"] --> S
    C["FDGradientCalculator, one per solute\nupwind, FDScheme::Backward"] --> K["SolverConfiguration\nt end 600 s, fixed step 0.5 s, RK4"]
    S --> R["RK4Solver::solve"]
    K --> R
    R --> T["SimulationResult\nevery saved state"]
    T --> V["Checks\nfront times, plateau, mass balance"]
```

At each evaluation, the solver runs the two gradient calculators on the current state, then calls the model, which for every node evaluates the isotherm and its derivatives, solves the two-by-two system and returns the two rates of change.

## Result and comparison with the exact solution

The example reads the outlet concentrations from the saved states and compares them with the exact solution:

| Check | Exact | Computed | Error | Tolerance |
|---|---|---|---|---|
| Time at which solute 1 reaches half of $`c_1^*`$ at the outlet | 423.46 s | 424.41 s | +0.96 s | 2 s |
| Time at which solute 2 reaches half of its feed at the outlet | 489.06 s | 490.09 s | +1.03 s | 2 s |
| Highest concentration of solute 1 at the outlet (the roll-up) | 0.12861 mol/L | 0.12705 mol/L | −1.2 % | 2.5 % |
| Mass balance of each solute: fed = held in the column + eluted | 0 | | $`-4.1 \cdot 10^{-7}`$, $`-3.9 \cdot 10^{-7}`$ (relative) | $10^{-6}$ |

The front times are found by linear interpolation between saved states. The mass balance sums what the column holds at 600 s (liquid and grains, over the cells of the grid) and what has left through the outlet (the outlet flux integrated over the saved states by the trapezoidal rule), and compares it with what was fed.

**Where the errors come from.** The fronts arrive about one second late and the plateau is 1.2 % short. Both come from the numerical diffusion of the upwind scheme, which rounds the corners of the shocks: a smeared front reaches half its height a little later, and a rounded plateau does not quite reach its top. On 801 nodes, the front errors halve (+0.46 s and +0.54 s), as expected from a first-order scheme, and the plateau deficit drops to $5 \cdot 10^{-4}$. The time step does not show: with $\Delta t$ = 0.25 s, the front times change by less than $10^{-3}$ s. The mass balance, at a few $10^{-7}$, measures only the time integration and the trapezoidal sum, since the scheme itself conserves exactly.

## Where to go next

- [Physical domains and equations](Physical-equations#chromatographic-transport) — chromatographic transport among the other domains
- [Spatial integrators](Spatial-integrators#English) — the upwind scheme and its numerical diffusion
- [Boundary conditions](Boundary-conditions#English) — why the inlet of a vector state is closed by the model

---

<a name="French"></a>
# Exemple : analyse frontale compétitive

[🇬🇧 English](#English) | 🇫🇷 Français

Une colonne de chromatographie, propre au départ, est alimentée en continu par un mélange de deux solutés qui se disputent les mêmes sites d'adsorption. Chaque soluté sort de la colonne derrière son propre front de concentration, et entre les deux fronts le soluté le moins retenu sort *au-dessus* de sa concentration d'alimentation. L'exemple calcule ce phénomène avec oxiflow et le compare à la solution exacte de la théorie de l'équilibre.

Source : `examples/competitive_frontal_analysis.rs` dans le dépôt, son modèle dans `rsc/models/langmuir_multi.rs`. Il se lance par `cargo run --example competitive_frontal_analysis` et se termine en erreur si une vérification dépasse sa tolérance.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source et du fichier du modèle, les résultats de sa sortie.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![Une colonne garnie alimentée par deux solutés, et les concentrations le long de la colonne à t = 300 s](example-competitive-frontal-analysis-column.svg)

**La colonne.** Un tube de 0,25 m de long est rempli de grains poreux. Un liquide s'écoule dans les espaces entre les grains ; la fraction du volume qu'il occupe, la **porosité** $\varepsilon$, vaut 0,4. Le débit par unité de section est $v$ = 1 mm/s : le liquide lui-même avance entre les grains à $`u_e = v / \varepsilon`$ = 2,5 mm/s et traverserait la colonne en $`L / u_e`$ = 100 s.

**L'adsorption.** Chaque soluté se fixe sur les grains puis s'en détache. À l'équilibre, la quantité $`q_i`$ retenue sur les grains dépend des concentrations $`c_1`$ et $`c_2`$ dans le liquide par l'**isotherme** :

```math
q_i = \lambda \cdot c_i + \frac{\bar{N} \cdot K_i \cdot c_i}{1 + K_1 \cdot c_1 + K_2 \cdot c_2}
```

Le second terme est l'isotherme de Langmuir compétitive : il y a $\bar{N}$ = 1,2 mol/L de sites, le soluté $i$ les occupe avec une affinité $`K_i`$ (1,1 L/mol pour le soluté 1, 1,7 L/mol pour le soluté 2), et le dénominateur exprime la compétition : plus un soluté prend de sites, moins il en reste pour l'autre. Le premier terme, avec $\lambda$ = 1, est une part linéaire, la même pour les deux solutés.

**L'expérience.** À $t$ = 0, la colonne ne contient aucun soluté. Dès lors, l'entrée est alimentée par 0,1 mol/L de chaque soluté, et l'on enregistre les concentrations à la sortie. C'est une **analyse frontale** : l'alimentation est un échelon, pas une impulsion.

**Ce qui se passe.** Le soluté 2, d'affinité plus forte, est davantage ralenti et arrive en dernier. Le soluté 1 prend de l'avance et, dans la région que le soluté le plus lent n'a pas encore atteinte, occupe des sites que le soluté 2 lui reprendra plus tard. Quand le soluté 2 arrive, il déplace le soluté 1 de ces sites vers le liquide, qui transporte alors plus de soluté 1 que l'alimentation n'en contient. À la sortie, le soluté 1 apparaît d'abord à une concentration de 0,1286 mol/L, environ 29 % au-dessus de son alimentation ; il redescend à 0,1 mol/L quand le soluté 2 arrive. Ce dépassement s'appelle le **roll-up**.

**La solution exacte.** Sans dispersion, et avec des phases toujours à l'équilibre (le modèle *idéal*), la solution est connue exactement : elle est faite de deux sauts, les **chocs**, qui avancent à vitesse constante. Un choc à travers lequel les concentrations varient de $\Delta c$ et les quantités adsorbées de $\Delta q$ avance à

```math
\text{vitesse} = \frac{u_e}{1 + F_e \cdot \Delta q / \Delta c}, \qquad F_e = \frac{1 - \varepsilon}{\varepsilon} = 1{,}5
```

la même pour les deux solutés qui le traversent (la condition de Rankine–Hugoniot, la loi de conservation écrite à travers un saut). Plus un soluté s'adsorbe par unité de concentration, plus son front est lent. En écrivant que le second choc transporte les deux solutés à la même vitesse, on obtient la hauteur du plateau, $`c_1^*`$ = 0,12861 mol/L, comme racine d'une équation du second degré, puis les temps d'arrivée à la sortie :

| | Transporte | Arrivée à la sortie |
|---|---|---|
| Choc 1 | le soluté 1, de 0 au plateau $`c_1^*`$ | 423,46 s |
| Choc 2 | le soluté 2 de 0 à 0,1, le soluté 1 de $`c_1^*`$ à 0,1 | 489,06 s |

Sans compétition (solutés très dilués, pour lesquels le dénominateur de l'isotherme reste proche de 1), les fronts arriveraient à 448,0 s et 556,0 s, sans plateau au-dessus de l'alimentation. La compétition accélère les deux fronts et produit le roll-up.

## Le problème numérique

**L'équation.** Pour chaque soluté, la quantité conservée est ce que transporte le liquide plus ce que retiennent les grains ; seul le liquide se déplace :

```math
\frac{\partial c_i}{\partial t} + F_e \cdot \frac{\partial q_i}{\partial t} + u_e \cdot \frac{\partial c_i}{\partial z} = 0, \qquad 0 \lt z \lt L
```

**Des quantités adsorbées aux concentrations.** L'état que le modèle fait avancer est le couple des concentrations $`(c_1, c_2)`$. Comme chaque $`q_i`$ dépend des deux, sa vitesse de variation fait intervenir les deux vitesses de variation, par la règle de dérivation en chaîne :

```math
\frac{\partial q_i}{\partial t} = \frac{\partial q_i}{\partial c_1} \cdot \frac{\partial c_1}{\partial t} + \frac{\partial q_i}{\partial c_2} \cdot \frac{\partial c_2}{\partial t}
```

En chaque nœud, les deux équations sont donc deux équations linéaires en les deux vitesses inconnues $`\partial c_1 / \partial t`$ et $`\partial c_2 / \partial t`$, avec les coefficients $`1 + F_e \cdot \partial q_i / \partial c_i`$ sur la diagonale et $`F_e \cdot \partial q_i / \partial c_j`$ en dehors. Le modèle calcule les quatre dérivées de l'isotherme à partir de sa formule et résout ce petit système en chaque nœud, à chaque évaluation.

**L'espace.** La pente $`\partial c_i / \partial z`$ est approchée par une différence **amont** d'ordre 1, $`(c_{i,k} - c_{i,k-1}) / \Delta z`$ au nœud $k$, qui ne regarde que le côté d'où vient le liquide. Elle est monotone : les chocs ne produisent pas d'oscillations ; son prix est une diffusion numérique qui les étale légèrement ([Intégrateurs spatiaux](Spatial-integrators#monotonie-et-théorème-de-godunov)). Au nœud d'entrée, le voisin amont manquant est la concentration d'alimentation.

Bien que l'équation soit écrite en concentrations, le schéma conserve exactement les solutés : le flux $`u_e \cdot c_i`$ est linéaire, le petit système ci-dessus donne la vitesse de variation exacte de $`c_i + F_e \cdot q_i`$ en chaque nœud, et les différences amont s'annulent deux à deux quand on les somme sur la colonne. C'est pourquoi les fronts calculés avancent aux vitesses des chocs exacts.

**Grille et temps.** 401 nœuds, soit $\Delta z$ = 0,625 mm. L'onde la plus rapide de la solution avance à 0,65 mm/s, ce qui donne un nombre de Courant de 0,52 pour un pas de 0,5 s : RK4 est largement dans sa limite de stabilité ([Stabilité numérique](Physical-equations#stabilité-numérique)). Le calcul va jusqu'à $t$ = 600 s, et chaque pas est sauvegardé.

## Organisation avec oxiflow

L'exemple suit la séparation QUOI/COMMENT d'oxiflow : le **scénario** dit ce qui est résolu, la **configuration du solveur** comment.

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `LangmuirMulti`, construit par `ascorbic_erythorbic` avec une alimentation `TemporalInjection::SustainedStep` | renvoie $`d\mathbf{c}/dt`$ en chaque nœud : isotherme, système deux par deux, pentes amont |
| Maillage | `column_grid(401)`, une `UniformGrid1D` de 0 à 0,25 m | les nœuds et leur espacement |
| Scénario | `Scenario::single(model, mesh)` | un seul domaine, sans couplage |
| Calculateurs | `gradient_calculators` : un `FDGradientCalculator` par soluté, `FDScheme::Backward`, chacun sur une colonne de l'état | fournissent les pentes amont comme variables de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(600.0, StepControl::Fixed { dt: 0.5 }), IntegratorKind::RK4)`, plus les calculateurs | temps final, pas fixe, intégrateur |
| Solveur | `RK4Solver.solve(&scenario, &config)` | renvoie un `SimulationResult` avec chaque état sauvegardé |

L'état est un `VectorField` à une colonne par soluté. Les conditions aux limites du crate ne s'appliquent qu'aux états scalaires ; l'entrée est donc fermée par le modèle lui-même, qui utilise le profil d'alimentation comme valeur en amont du nœud 0, au temps courant. Aucune condition n'est nécessaire à la sortie : avec le schéma amont, rien n'y dépend de ce qui se trouve en aval.

```mermaid
flowchart TD
    A["LangmuirMulti\nisotherme, porosité, vitesse, profil d'alimentation"] --> S["Scenario::single"]
    B["column_grid\n401 nœuds sur 0,25 m"] --> S
    C["FDGradientCalculator, un par soluté\namont, FDScheme::Backward"] --> K["SolverConfiguration\nt final 600 s, pas fixe 0,5 s, RK4"]
    S --> R["RK4Solver::solve"]
    K --> R
    R --> T["SimulationResult\nchaque état sauvegardé"]
    T --> V["Vérifications\ntemps des fronts, plateau, bilan de masse"]
```

À chaque évaluation, le solveur exécute les deux calculateurs de gradient sur l'état courant, puis appelle le modèle, qui pour chaque nœud évalue l'isotherme et ses dérivées, résout le système deux par deux et renvoie les deux vitesses de variation.

## Résultat et comparaison avec la solution exacte

L'exemple lit les concentrations de sortie dans les états sauvegardés et les compare à la solution exacte :

| Vérification | Exact | Calculé | Écart | Tolérance |
|---|---|---|---|---|
| Instant où le soluté 1 atteint la moitié de $`c_1^*`$ à la sortie | 423,46 s | 424,41 s | +0,96 s | 2 s |
| Instant où le soluté 2 atteint la moitié de son alimentation à la sortie | 489,06 s | 490,09 s | +1,03 s | 2 s |
| Concentration maximale du soluté 1 à la sortie (le roll-up) | 0,12861 mol/L | 0,12705 mol/L | −1,2 % | 2,5 % |
| Bilan de masse de chaque soluté : alimenté = retenu dans la colonne + élué | 0 | | $`-4{,}1 \cdot 10^{-7}`$, $`-3{,}9 \cdot 10^{-7}`$ (relatif) | $10^{-6}$ |

Les temps des fronts sont trouvés par interpolation linéaire entre états sauvegardés. Le bilan de masse additionne ce que contient la colonne à 600 s (liquide et grains, sur les cellules de la grille) et ce qui est sorti (le flux de sortie intégré sur les états sauvegardés par la méthode des trapèzes), et le compare à ce qui a été alimenté.

**D'où viennent les écarts.** Les fronts arrivent environ une seconde en retard et le plateau est 1,2 % trop bas. Les deux viennent de la diffusion numérique du schéma amont, qui arrondit les angles des chocs : un front étalé atteint sa mi-hauteur un peu plus tard, et un plateau arrondi n'atteint pas tout à fait son sommet. Sur 801 nœuds, les écarts des fronts sont divisés par deux (+0,46 s et +0,54 s), comme on l'attend d'un schéma d'ordre 1, et le déficit du plateau tombe à $5 \cdot 10^{-4}$. Le pas de temps ne se voit pas : avec $\Delta t$ = 0,25 s, les temps des fronts changent de moins de $10^{-3}$ s. Le bilan de masse, à quelques $10^{-7}$, ne mesure que l'intégration en temps et la somme des trapèzes, puisque le schéma lui-même conserve exactement.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#transport-chromatographique) — le transport chromatographique parmi les autres domaines
- [Intégrateurs spatiaux](Spatial-integrators#French) — le schéma amont et sa diffusion numérique
- [Conditions aux limites](Boundary-conditions#French) — pourquoi l'entrée d'un état vectoriel est fermée par le modèle
