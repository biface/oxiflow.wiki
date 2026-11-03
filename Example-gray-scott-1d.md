<a name="English"></a>
# Example: Gray–Scott reaction–diffusion

🇬🇧 English | [🇫🇷 Français](#French)

Two chemical species react and diffuse on a ring. Depending on two rates, the same equations either turn a uniform state into a regular wave pattern, or turn a small local perturbation into pulses that split again and again until they fill the ring. The example computes both with oxiflow and checks them against the exact linear theory and against the known pulse counts.

Source: `examples/gray_scott_1d.rs` in the repository; the model is defined in that file. Run it with `cargo run --example gray_scott_1d`; it exits with an error if a check exceeds its tolerance.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source, the results from its output. The growth-rate curve and the dispersion values are computed from the same formulas as the example's exact solution.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![The ring, the growth rate of each mode in the Turing case, and a sketch of the pulse splitting](example-gray-scott-1d.svg)

**The reactions.** A substance $U$ is fed continuously into a reactor and converted by an **autocatalyst** $V$, a species that speeds up its own production: one molecule of $U$ meeting two of $V$ gives three of $V$ ($U + 2V \to 3V$). $V$ is removed in turn ($V \to P$, an inert product). This is the Gray–Scott model (Gray and Scott, 1983), a model system with no particular material behind it, studied because simple equations produce rich patterns.

**The equations.** In dimensionless form (all quantities without units, the scales of Pearson, 1993), with $u$ and $v$ the concentrations of $U$ and $V$:

```math
\frac{\partial u}{\partial t} = D_u \cdot \frac{\partial^2 u}{\partial x^2} - u \cdot v^2 + F \cdot (1 - u), \qquad \frac{\partial v}{\partial t} = D_v \cdot \frac{\partial^2 v}{\partial x^2} + u \cdot v^2 - (F + k) \cdot v
```

- $`D_u = 2 \cdot 10^{-5}`$ and $`D_v = 10^{-5}`$ are the diffusivities: $U$ spreads twice as fast as $V$;
- $u \cdot v^2$ is the rate of the reaction $U + 2V \to 3V$: it consumes $u$ and produces $v$;
- $F \cdot (1 - u)$ is the feed, which brings $u$ back towards 1; $F$ also flushes $V$ out;
- $k$ is the removal rate of $V$, on top of the flushing.

The domain is a **ring** of length 2.5: going past one end brings you back to the other, so there is no boundary.

**Case 1: Turing instability.** With $F$ = 0.066 and $k$ = 0.06245, there is a uniform state, the same everywhere, in which feed, reaction and removal balance: $`u^* = 0.49699`$, $`v^* = 0.25846`$. Without diffusion, that state is stable: a small uniform disturbance dies out. Diffusion alone would also smooth any disturbance. Yet together, because the two species diffuse at different rates, they make the uniform state unstable to wavy disturbances of certain wavelengths, which grow into a regular pattern. This is the **Turing instability** (Turing, 1952), proposed as an explanation of the spots and stripes of animal coats.

A wavy disturbance of the ring is a sum of **modes**, $\cos(2 \pi \cdot m \cdot x / 2.5)$, where $m$ is the number of waves around the ring. Each mode, laid with a tiny amplitude on the uniform state, grows or decays like $\exp(\sigma \cdot t)$ at a rate $\sigma$ that the linear theory gives exactly. The figure shows $\sigma$ against $m$: positive, so growing, from $m$ = 4 to 31 (the **Turing band**), largest at $m$ = 16.

**Case 2: self-replicating pulses.** With $F$ = 0.04 and $k$ = 0.06, the trivial state $u = 1$, $v = 0$ (only feed, no autocatalyst) is stable. A local perturbation in the middle of the ring ($u = 1/2$, $v = 1/4$ over a width of 0.1) grows into a pulse of $V$ that splits in two; at each cycle, the two outermost pulses split again, until the ring is filled with a regular array of pulses (Reynolds, Pearson and Ponce-Dawson, 1994).

## The numerical problem

**Discretisation.** The ring carries $n$ nodes spaced $\Delta x = 2.5 / n$ apart, node $n - 1$ being followed by node 0. At every node the state holds both $u$ and $v$. The second derivatives come from the centred three-point Laplacian, of second order, and the reaction terms are evaluated at the node.

**The linear theory, exactly as on the grid.** Near the uniform state, write $`u = u^* + \delta u`$ and $`v = v^* + \delta v`$ with small $\delta u$ and $\delta v$, and keep only the terms proportional to them. The reaction terms then become linear: $`\delta(\partial u / \partial t) = (-v^{*2} - F) \cdot \delta u - 2 \cdot u^* \cdot v^* \cdot \delta v`$ and $`\delta(\partial v / \partial t) = v^{*2} \cdot \delta u + (2 \cdot u^* \cdot v^* - F - k) \cdot \delta v`$, plus the diffusion terms. These four coefficients form the **Jacobian** of the reactions: how each rate responds to a small change of each concentration.

On the grid, the discrete Laplacian of the mode $m$ is that same mode multiplied by $-q^2$, with

```math
q^2 = \frac{4}{\Delta x^2} \cdot \sin^2\left(\frac{\pi \cdot m}{n}\right)
```

instead of the continuous value $(2 \pi \cdot m / 2.5)^2$. A mode therefore stays a mode: substituting it in the linearised equations leaves a system of two equations for its two amplitudes, in $\delta u$ and $\delta v$. That system admits a solution growing as $\exp(\sigma \cdot t)$ for two values of $\sigma$, its **eigenvalues**, obtained from a quadratic equation; the larger one sets the growth of the mode. Using the discrete $q^2$ gives the exact rate *of the discretised equations*: the comparison then measures the time integration and the implementation, not the spatial error of the grid. Modes 0 to 3 are left out: their two rates are complex numbers, which means damped oscillations rather than pure growth or decay.

**Time.** Both cases use RK4. Case 1: 256 nodes, $\Delta t$ = 1, up to $t$ = 300, each mode started with an amplitude of $10^{-7}$. The measured rate is $`\ln(A(300) / A(0)) / 300`$, where $A$ is the projection of $`v - v^*`$ on the mode. Case 2: 512 nodes, $\Delta t$ = 0.5, up to $t$ = 2500, a state saved every 100 time units. A **pulse** is a run of consecutive nodes where $v$ exceeds 0.2 (the peaks stay between 0.31 and 0.35). The diffusion limit of the explicit step is far away: $`D_u \cdot \Delta t / \Delta x^2`$ is 0.21 in case 1.

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `GrayScott`, defined in the example, with its `initial_state` | returns $(\partial u / \partial t, \partial v / \partial t)$ at every node |
| State | `VectorField` with two columns, $u$ and $v$ | both fields on one grid |
| Mesh | `ring(n)`, a `UniformGrid1D` of $n$ nodes over one period | the nodes of the ring |
| Scenario | `Scenario::single(model, mesh)` | one domain, no boundary condition |
| Calculators | two `FDLaplacianCalculator`, each `.with_component(c)` for column $c$ | the Laplacian of $u$ and of $v$ as context variables |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), IntegratorKind::RK4)`, plus the calculators | end time, fixed step, saved states |
| Solver | `RK4Solver.solve(&scenario, &config)` | advances both cases |

**Closing the ring.** oxiflow has no periodic condition for finite differences, and its boundary conditions apply to scalar states only. The ring is therefore a property of the model: the calculator takes one-sided stencils at the two end nodes, and the model replaces those two values with the centred stencil across the closure, $`(u_{n-1} - 2 \cdot u_0 + u_1) / \Delta x^2`$ at node 0 and $`(u_{n-2} - 2 \cdot u_{n-1} + u_0) / \Delta x^2`$ at node $n - 1$, and likewise for $v$.

```mermaid
flowchart TD
    M["GrayScott\nF, k, Du, Dv, initial state"] --> S["Scenario::single"]
    G["ring\nn nodes over one period"] --> S
    C["Two FDLaplacianCalculator\none per column, u and v"] --> K["SolverConfiguration\nfixed step, saved states, RK4"]
    S --> R["RK4Solver::solve"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Checks\ngrowth rates, pulse counts, symmetry"]
```

At each evaluation, the two calculators compute the Laplacians of both columns; the model replaces the two end values with the closure stencil, then returns the reaction–diffusion rates at every node.

## Result and comparison with the exact solution

**Case 1: growth rates.** Tolerance $10^{-7}$ on the relative error:

| Mode | Computed | Exact, discrete | Relative error | Continuous equations (reported) |
|---|---|---|---|---|
| 5 | $+5.88641885 \cdot 10^{-3}$ | $+5.88641882 \cdot 10^{-3}$ | $5.0 \cdot 10^{-9}$ | $+5.896 \cdot 10^{-3}$ |
| 16 | $+1.91682954 \cdot 10^{-2}$ | $+1.91682954 \cdot 10^{-2}$ | $4.3 \cdot 10^{-9}$ | $+1.917 \cdot 10^{-2}$ |
| 31 | $+2.14207664 \cdot 10^{-3}$ | $+2.14207664 \cdot 10^{-3}$ | $-1.4 \cdot 10^{-10}$ | $+3.27 \cdot 10^{-4}$ |
| 40 | $-2.26130013 \cdot 10^{-2}$ | $-2.26130006 \cdot 10^{-2}$ | $2.8 \cdot 10^{-8}$ | $-2.864 \cdot 10^{-2}$ |

The computed rates match those of the discretised equations to eight or nine digits. The errors do not depend on the time step ($\Delta t$ = 0.5 gives the same values): they come from the nonlinear terms, which the linear theory neglects and which grow with the square of the amplitude (an amplitude of $10^{-6}$ gives $5.6 \cdot 10^{-7}$ for mode 16), and, for the decaying mode 40, from rounding, its amplitude ending near $8 \cdot 10^{-11}$.

The last column shows why the discrete $q^2$ is used. Near the edge of the band, at $m$ = 31, the grid changes the rate by a factor of about six and a half: a mode with 31 waves around 256 nodes has only about 8 nodes per wave, and the discrete Laplacian sees it as smoother than it is. Compared with the continuous equations, the check would measure that spatial error instead of the computation.

**Case 2: pulse counts.** Checked at $t$ = 600, 1500 and 2500, in the middle of the plateaus between splittings:

| Times | Pulses |
|---|---|
| 0 | 1 (the initial perturbation) |
| 100 to 800 | 2 |
| 900 to 1900 | 4 |
| 2000 to 2500 | 6 |

The counts at the three checked times, 2, 4 and 6, are the same on 256, 512 and 1024 nodes, and with a threshold of 0.1 or 0.2; the splitting times themselves move with the grid by a few tens of time units, so they are not checked. The initial state and the ring are symmetric about the middle node, so the solution must stay symmetric: the largest asymmetry of $u$ and $v$ over the saved states is $3.4 \cdot 10^{-15}$, at the level of rounding, for a tolerance of $10^{-12}$.

## Where to go next

- [Physical domains and equations](Physical-equations#reactiondiffusion-systems) — reaction–diffusion among the other domains
- [Spatial integrators](Spatial-integrators#finite-differences-consistency-and-order) — the centred Laplacian and its order
- [Temporal integration](Temporal-integration#English) — RK4 and its stability

---

<a name="French"></a>
# Exemple : réaction–diffusion de Gray–Scott

[🇬🇧 English](#English) | 🇫🇷 Français

Deux espèces chimiques réagissent et diffusent sur un anneau. Selon deux vitesses de réaction, les mêmes équations transforment soit un état uniforme en un motif d'ondes régulier, soit une petite perturbation locale en impulsions qui se divisent encore et encore jusqu'à remplir l'anneau. L'exemple calcule les deux avec oxiflow et les compare à la théorie linéaire exacte et aux nombres d'impulsions connus.

Source : `examples/gray_scott_1d.rs` dans le dépôt ; le modèle est défini dans ce fichier. Il se lance par `cargo run --example gray_scott_1d` et se termine en erreur si une vérification dépasse sa tolérance.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source, les résultats de sa sortie. La courbe des taux de croissance est calculée avec les mêmes formules que la solution exacte de l'exemple.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![L'anneau, le taux de croissance de chaque mode dans le cas de Turing, et une esquisse de la division des impulsions](example-gray-scott-1d.svg)

**Les réactions.** Une substance $U$ est apportée en continu dans un réacteur et transformée par un **autocatalyseur** $V$, une espèce qui accélère sa propre production : une molécule de $U$ rencontrant deux molécules de $V$ donne trois molécules de $V$ ($U + 2V \to 3V$). $V$ est à son tour éliminée ($V \to P$, un produit inerte). C'est le modèle de Gray–Scott (Gray et Scott, 1983), un système modèle sans matériau particulier derrière, étudié parce que des équations simples y produisent des motifs riches.

**Les équations.** Sous forme adimensionnée (toutes les grandeurs sans unités, aux échelles de Pearson, 1993), avec $u$ et $v$ les concentrations de $U$ et de $V$ :

```math
\frac{\partial u}{\partial t} = D_u \cdot \frac{\partial^2 u}{\partial x^2} - u \cdot v^2 + F \cdot (1 - u), \qquad \frac{\partial v}{\partial t} = D_v \cdot \frac{\partial^2 v}{\partial x^2} + u \cdot v^2 - (F + k) \cdot v
```

- $`D_u = 2 \cdot 10^{-5}`$ et $`D_v = 10^{-5}`$ sont les diffusivités : $U$ s'étale deux fois plus vite que $V$ ;
- $u \cdot v^2$ est la vitesse de la réaction $U + 2V \to 3V$ : elle consomme $u$ et produit $v$ ;
- $F \cdot (1 - u)$ est l'apport, qui ramène $u$ vers 1 ; $F$ évacue aussi $V$ ;
- $k$ est la vitesse d'élimination de $V$, en plus de l'évacuation.

Le domaine est un **anneau** de longueur 2,5 : dépasser une extrémité ramène à l'autre, il n'y a donc pas de bord.

**Cas 1 : instabilité de Turing.** Avec $F$ = 0,066 et $k$ = 0,06245, il existe un état uniforme, le même partout, où apport, réaction et élimination s'équilibrent : $`u^* = 0{,}49699`$, $`v^* = 0{,}25846`$. Sans diffusion, cet état est stable : une petite perturbation uniforme s'éteint. La diffusion seule lisserait aussi toute perturbation. Pourtant, ensemble, parce que les deux espèces diffusent à des vitesses différentes, elles rendent l'état uniforme instable vis-à-vis de perturbations ondulées de certaines longueurs d'onde, qui croissent en un motif régulier. C'est l'**instabilité de Turing** (Turing, 1952), proposée pour expliquer les taches et les rayures du pelage des animaux.

Une perturbation ondulée de l'anneau est une somme de **modes**, $\cos(2 \pi \cdot m \cdot x / 2{,}5)$, où $m$ est le nombre d'ondes sur le tour de l'anneau. Chaque mode, posé avec une amplitude minuscule sur l'état uniforme, croît ou décroît comme $\exp(\sigma \cdot t)$, à un taux $\sigma$ que la théorie linéaire donne exactement. La figure montre $\sigma$ en fonction de $m$ : positif, donc croissant, de $m$ = 4 à 31 (la **bande de Turing**), maximal en $m$ = 16.

**Cas 2 : impulsions auto-réplicantes.** Avec $F$ = 0,04 et $k$ = 0,06, l'état trivial $u = 1$, $v = 0$ (seulement l'apport, pas d'autocatalyseur) est stable. Une perturbation locale au milieu de l'anneau ($u = 1/2$, $v = 1/4$ sur une largeur de 0,1) croît en une impulsion de $V$ qui se divise en deux ; à chaque cycle, les deux impulsions extérieures se divisent à nouveau, jusqu'à ce que l'anneau soit rempli d'un réseau régulier d'impulsions (Reynolds, Pearson et Ponce-Dawson, 1994).

## Le problème numérique

**Discrétisation.** L'anneau porte $n$ nœuds espacés de $\Delta x = 2{,}5 / n$, le nœud $n - 1$ étant suivi du nœud 0. En chaque nœud, l'état contient $u$ et $v$. Les dérivées secondes viennent du laplacien centré à trois points, d'ordre 2, et les termes de réaction sont évalués au nœud.

**La théorie linéaire, exactement comme sur la grille.** Près de l'état uniforme, écrivons $`u = u^* + \delta u`$ et $`v = v^* + \delta v`$ avec $\delta u$ et $\delta v$ petits, et ne gardons que les termes qui leur sont proportionnels. Les termes de réaction deviennent alors linéaires : $`\delta(\partial u / \partial t) = (-v^{*2} - F) \cdot \delta u - 2 \cdot u^* \cdot v^* \cdot \delta v`$ et $`\delta(\partial v / \partial t) = v^{*2} \cdot \delta u + (2 \cdot u^* \cdot v^* - F - k) \cdot \delta v`$, plus les termes de diffusion. Ces quatre coefficients forment le **jacobien** des réactions : la façon dont chaque vitesse répond à une petite variation de chaque concentration.

Sur la grille, le laplacien discret du mode $m$ est ce même mode multiplié par $-q^2$, avec

```math
q^2 = \frac{4}{\Delta x^2} \cdot \sin^2\left(\frac{\pi \cdot m}{n}\right)
```

au lieu de la valeur continue $(2 \pi \cdot m / 2{,}5)^2$. Un mode reste donc un mode : en le substituant dans les équations linéarisées, il reste un système de deux équations pour ses deux amplitudes, en $\delta u$ et $\delta v$. Ce système admet une solution croissant comme $\exp(\sigma \cdot t)$ pour deux valeurs de $\sigma$, ses **valeurs propres**, obtenues par une équation du second degré ; la plus grande fixe la croissance du mode. Utiliser le $q^2$ discret donne le taux exact *des équations discrétisées* : la comparaison mesure alors l'intégration en temps et l'implémentation, pas l'erreur spatiale de la grille. Les modes 0 à 3 sont laissés de côté : leurs deux taux sont des nombres complexes, ce qui signifie des oscillations amorties plutôt qu'une croissance ou une décroissance pures.

**Le temps.** Les deux cas utilisent RK4. Cas 1 : 256 nœuds, $\Delta t$ = 1, jusqu'à $t$ = 300, chaque mode partant d'une amplitude de $10^{-7}$. Le taux mesuré est $`\ln(A(300) / A(0)) / 300`$, où $A$ est la projection de $`v - v^*`$ sur le mode. Cas 2 : 512 nœuds, $\Delta t$ = 0,5, jusqu'à $t$ = 2500, un état sauvegardé toutes les 100 unités de temps. Une **impulsion** est une suite de nœuds consécutifs où $v$ dépasse 0,2 (les sommets restent entre 0,31 et 0,35). La limite diffusive du pas explicite est loin : $`D_u \cdot \Delta t / \Delta x^2`$ vaut 0,21 dans le cas 1.

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `GrayScott`, défini dans l'exemple, avec son `initial_state` | renvoie $(\partial u / \partial t, \partial v / \partial t)$ en chaque nœud |
| État | `VectorField` à deux colonnes, $u$ et $v$ | les deux champs sur une même grille |
| Maillage | `ring(n)`, une `UniformGrid1D` de $n$ nœuds sur une période | les nœuds de l'anneau |
| Scénario | `Scenario::single(model, mesh)` | un domaine, sans condition aux limites |
| Calculateurs | deux `FDLaplacianCalculator`, chacun `.with_component(c)` pour la colonne $c$ | le laplacien de $u$ et celui de $v$ comme variables de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt }).saving_every(n), IntegratorKind::RK4)`, plus les calculateurs | temps final, pas fixe, états sauvegardés |
| Solveur | `RK4Solver.solve(&scenario, &config)` | fait avancer les deux cas |

**Refermer l'anneau.** oxiflow n'a pas de condition périodique pour les différences finies, et ses conditions aux limites ne s'appliquent qu'aux états scalaires. L'anneau est donc une propriété du modèle : le calculateur prend des stencils décentrés aux deux nœuds d'extrémité, et le modèle remplace ces deux valeurs par le stencil centré à travers la fermeture, $`(u_{n-1} - 2 \cdot u_0 + u_1) / \Delta x^2`$ au nœud 0 et $`(u_{n-2} - 2 \cdot u_{n-1} + u_0) / \Delta x^2`$ au nœud $n - 1$, et de même pour $v$.

```mermaid
flowchart TD
    M["GrayScott\nF, k, Du, Dv, état initial"] --> S["Scenario::single"]
    G["ring\nn nœuds sur une période"] --> S
    C["Deux FDLaplacianCalculator\nun par colonne, u et v"] --> K["SolverConfiguration\npas fixe, états sauvegardés, RK4"]
    S --> R["RK4Solver::solve"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Vérifications\ntaux de croissance, nombres d'impulsions, symétrie"]
```

À chaque évaluation, les deux calculateurs calculent les laplaciens des deux colonnes ; le modèle remplace les deux valeurs d'extrémité par le stencil de fermeture, puis renvoie les vitesses de réaction–diffusion en chaque nœud.

## Résultat et comparaison avec la solution exacte

**Cas 1 : taux de croissance.** Tolérance de $10^{-7}$ sur l'écart relatif :

| Mode | Calculé | Exact, discret | Écart relatif | Équations continues (rapporté) |
|---|---|---|---|---|
| 5 | $+5{,}88641885 \cdot 10^{-3}$ | $+5{,}88641882 \cdot 10^{-3}$ | $5{,}0 \cdot 10^{-9}$ | $+5{,}896 \cdot 10^{-3}$ |
| 16 | $+1{,}91682954 \cdot 10^{-2}$ | $+1{,}91682954 \cdot 10^{-2}$ | $4{,}3 \cdot 10^{-9}$ | $+1{,}917 \cdot 10^{-2}$ |
| 31 | $+2{,}14207664 \cdot 10^{-3}$ | $+2{,}14207664 \cdot 10^{-3}$ | $-1{,}4 \cdot 10^{-10}$ | $+3{,}27 \cdot 10^{-4}$ |
| 40 | $-2{,}26130013 \cdot 10^{-2}$ | $-2{,}26130006 \cdot 10^{-2}$ | $2{,}8 \cdot 10^{-8}$ | $-2{,}864 \cdot 10^{-2}$ |

Les taux calculés coïncident avec ceux des équations discrétisées à huit ou neuf chiffres. Les écarts ne dépendent pas du pas de temps ($\Delta t$ = 0,5 donne les mêmes valeurs) : ils viennent des termes non linéaires, que la théorie linéaire néglige et qui croissent avec le carré de l'amplitude (une amplitude de $10^{-6}$ donne $5{,}6 \cdot 10^{-7}$ pour le mode 16), et, pour le mode décroissant 40, de l'arrondi, son amplitude finissant vers $8 \cdot 10^{-11}$.

La dernière colonne montre pourquoi on utilise le $q^2$ discret. Près du bord de la bande, en $m$ = 31, la grille change le taux d'un facteur six et demi environ : un mode à 31 ondes sur 256 nœuds n'a qu'environ 8 nœuds par onde, et le laplacien discret le voit plus lisse qu'il n'est. Comparée aux équations continues, la vérification mesurerait cette erreur spatiale au lieu du calcul.

**Cas 2 : nombres d'impulsions.** Vérifiés à $t$ = 600, 1500 et 2500, au milieu des paliers entre divisions :

| Instants | Impulsions |
|---|---|
| 0 | 1 (la perturbation initiale) |
| 100 à 800 | 2 |
| 900 à 1900 | 4 |
| 2000 à 2500 | 6 |

Les nombres aux trois instants vérifiés, 2, 4 et 6, sont les mêmes sur 256, 512 et 1024 nœuds, et avec un seuil de 0,1 ou de 0,2 ; les instants de division eux-mêmes se déplacent avec la grille de quelques dizaines d'unités de temps, et ne sont donc pas vérifiés. L'état initial et l'anneau sont symétriques par rapport au nœud du milieu ; la solution doit donc rester symétrique : la plus grande asymétrie de $u$ et de $v$ sur les états sauvegardés vaut $3{,}4 \cdot 10^{-15}$, au niveau de l'arrondi, pour une tolérance de $10^{-12}$.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#systèmes-de-réactiondiffusion) — la réaction–diffusion parmi les autres domaines
- [Intégrateurs spatiaux](Spatial-integrators#différences-finies--consistance-et-ordre) — le laplacien centré et son ordre
- [Intégration temporelle](Temporal-integration#French) — RK4 et sa stabilité
