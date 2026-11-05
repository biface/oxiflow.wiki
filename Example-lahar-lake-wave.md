<a name="English"></a>
# Example: a lahar flowing into a lake

🇬🇧 English | [🇫🇷 Français](#French)

A lahar, a flow of water loaded with volcanic debris, runs down a 4 km channel and pours over a lip into a lake 15 m deep. Its inflow raises a **bore**, a moving step of the water surface: a front that runs across the lake. As long as the lahar feeds it, the lake stays raised behind the front, so what crosses the lake is a front, not a wave that would leave the inlet behind. Channel and lake are two domains on their own grids, advanced together by oxiflow and coupled only at the lip. The example checks that the lake stays exactly at rest until the lahar reaches it, that mass and solids pass from one grid to the other without loss, and that the bore obeys the jump conditions of the conservation laws.

Source: `examples/lahar_lake_wave.rs` in the repository, with the scenario in `rsc/models/lahar_outfall.rs` and the lahar model in `rsc/models/lahar_physics.rs`, `lahar_flux.rs` and `lahar_source.rs`. Run it with `cargo run --example lahar_lake_wave`; it exits with an error if a check exceeds its tolerance. `examples/lahar_lake_wave_simul.rs` replays the same run as an animation, `cargo run --release --example lahar_lake_wave_simul`.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source and from the model files, the results from its output. The charts produced by `lahar_multifield_plot` show another experiment, the validation case of the model on its own, and are not used here.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![A lahar down a channel into a lake, and the bore in the lake at t = 600 s](example-lahar-lake-wave.svg)

**A layer averaged over its depth.** A lahar is much thinner than it is long: a few metres deep over kilometres. Its velocity and its composition can therefore be averaged over the depth, and the flow described along the channel axis $x$ by a few fields: the depth $h$, the depth-averaged velocity $u$, and the **solids fraction** $\psi$, the share of the volume occupied by grains. This is the same reduction as the shallow-water equations ([Physical domains](Physical-equations#free-surface-flow-shallow-water)). The mixture has a **bulk density**, between that of water, $`\rho_f`$ = 1000 kg/m³, and that of the grains, $`\rho_s`$ = 2650 kg/m³ (quartz), weighted by the share of each:

```math
\bar{\rho} = \rho_f \cdot (1 - \psi) + \rho_s \cdot \psi
```

**The model.** The example uses the one-dimensional reduction of the model of Woodhouse, Hogg and Phillips ([DQ-032](https://github.com/biface/oxiflow/issues/85)). It conserves four quantities per unit width: the mass, the momentum, the solids volume, and the bed elevation $b$, which changes when grains settle or are eroded:

```math
m = \bar{\rho} \cdot h, \qquad p = \bar{\rho} \cdot h \cdot u, \qquad s = h \cdot \psi, \qquad b
```

They obey four equations, one per conserved quantity:

```math
\left\{
\begin{aligned}
\frac{\partial m}{\partial t} + \frac{\partial (m \cdot u)}{\partial x} &= -\rho_b \cdot \frac{\partial b}{\partial t} + Q \\
\frac{\partial p}{\partial t} + \frac{\partial}{\partial x}\left(p \cdot u + \frac{1}{2} \cdot \bar{\rho} \cdot g \cdot h^2\right) &= -\bar{\rho} \cdot g \cdot h \cdot \frac{\partial b}{\partial x} - \tau \\
\frac{\partial s}{\partial t} + \frac{\partial (s \cdot u)}{\partial x} &= -(D - E) + \psi_{src} \cdot Q \\
\frac{\partial b}{\partial t} &= \frac{D - E}{\psi_b}
\end{aligned}
\right.
```

- each flux is a quantity carried at the velocity $u$; the momentum flux adds the push of the hydrostatic pressure, $`\bar{\rho} \cdot g \cdot h^2 / 2`$, with $g$ = 9.81 m/s²;
- $Q$ is the source of the lahar, spread over the strip from 50 to 150 m: 20 m²/s with a solids fraction $`\psi_{src}`$ = 0.2, a **hyperconcentrated** flow;
- $D$ and $E$ are the rates of deposition and erosion of grains; a deposited layer packs at $`\psi_b`$ = 0.6, with density $`\rho_b`$;
- $`-\bar{\rho} \cdot g \cdot h \cdot \partial b / \partial x`$ is the drive of the bed slope, and $\tau$ the drag of the bed on the flow. The full momentum equation carries one more term, the momentum exchanged with the bed as material deposits or erodes; it is written out in `examples/lahar_multifield.rs`.

**The choices of the example.** The grains are coarse silt, 0.05 mm in diameter; they settle everywhere, but slowly enough that about three quarters of them reach the lake. The channel bed does not erode ($E = 0$): the erosion efficiency of the original benchmark would strip some 3 m of bed per second at 10 m/s, far beyond what a lahar erodes. The granular friction of dense flows, also part of the model, is switched off. The drag is the **Chézy** law of a dilute turbulent flow, opposed to the motion and growing with the square of the velocity:

```math
\tau = C_d \cdot \bar{\rho} \cdot u \cdot \lvert u \rvert, \qquad C_d = 0.01
```

The value of $`C_d`$ corresponds to a Manning coefficient of about 0.04 for a depth of 2 m.

**The lake** is the same model with other parameters: pure water at rest, 15 m deep and 3000 m long, on a flat bed, closed at the far shore. The channel ends at a lip above the lake surface, the front of a delta: the lake cannot flow back up, and the exchange goes one way.

**The bore and its exact jump conditions.** The water entering the lake raises a step, the front, that runs across it. Across a moving step, the integral form of the conservation laws ([Spatial integrators](Spatial-integrators#conservation-laws)) still holds even though the derivatives do not exist: what enters the moving step must leave it. Written for the mass and the momentum of water in still water of depth $`h_0`$, with $`h_1`$ the depth behind the step and $`u_1`$ the velocity there, these **Rankine–Hugoniot conditions** give the speed $c$ of the bore and the velocity behind it:

```math
c = \sqrt{\frac{g \cdot h_1 \cdot (h_1 + h_0)}{2 \cdot h_0}}, \qquad u_1 = c \cdot \left(1 - \frac{h_0}{h_1}\right)
```

A bore of finite height runs faster than a small wave, whose speed in still water of depth $`h_0`$ is

```math
\sqrt{g \cdot h_0} = 12.13 \text{ m/s} \quad \text{for } h_0 = 15 \text{ m}
```

The bore runs into pure water, and the solids of the lahar follow it at $`u_1`$, slower than $c$: the relations hold whatever the density of the inflow.

## The numerical problem

**Space.** Both domains use a conservative finite-volume scheme, `ShallowLayerFlux`, defined with the model: a **Rusanov flux** on a reconstruction limited by MinMod ([Spatial integrators](Spatial-integrators#total-variation-and-limiters)). At each face, the reconstruction gives a state on the left, $`U_L`$, and one on the right, $`U_R`$ (each made of the three transported quantities $m$, $p$ and $s$; the bed $b$ has no flux). The Rusanov flux takes the average of the physical fluxes of the two states, minus a dissipation proportional to the jump between them:

```math
F_{face} = \frac{F(U_L) + F(U_R)}{2} - \frac{a}{2} \cdot (U_R - U_L), \qquad a = \max\left(\lvert u \rvert + \sqrt{g \cdot h}\right)
```

where $a$, the largest of the local wave speeds on the two sides, sets the strength of the dissipation. The scheme is simple, robust on bores and dry fronts, and more diffusive than exact Riemann solvers. The two grids share the spacing $\Delta x$ = 5 m: 801 nodes in the channel, 601 in the lake. The spacing must be the same on both, because the bed-slope gradient is computed by a single chain of calculators for every domain.

**Time.** Explicit Euler with $\Delta t$ = 0.1 s, the integrator for which the guards of the source term against overshoots were written. The largest wave speed times $\Delta t / \Delta x$ is about 0.3, within the Courant–Friedrichs–Lewy limit ([Numerical stability](Physical-equations#numerical-stability)). A state is saved every 5 s up to $t$ = 600 s, before the bore reaches the far shore.

**The coupling across the lip.** Each grid knows only its own domain (invariant INV-3): the two are coupled only through `CouplingOperator`s, which the orchestrator runs between steps.

- On the channel side, the outer face of the last cell carries no flux of its own (`EdgeTreatment::Exchanged`); on the lake side, the inlet is a wall (`EdgeTreatment::Wall`), which holds the lake's own hydrostatic pressure. The upper end of the channel and the far shore of the lake are walls too.
- Two coupling operators carry the outflow of the channel, the physical flux $F$ of its last cell, across the lip: the first adds $\Delta t \cdot F / \Delta x$ to the first cell of the lake; the second takes the same amount from the last cell of the channel. An operator writes only its target domain, so the exchange needs two of them. Both read the channel state, which the first leaves untouched, so they compute the same flux: what the channel loses, the lake gains, to rounding. Their order matters, gain first.
- Mass and solids are exchanged exactly. The momentum the channel loses enters the lake, but the reaction of the lip is not followed, so momentum is not conserved across the interface.
- The exchange follows the step of each domain (**operator splitting**). The saved state of the last channel cell is therefore the state after the exchange, 0.4 m shallower than the flow through the lip at $\Delta t$ = 0.1 s: the example reads the outflow at the node before it.

**The source.** The source injects the bulk mass of the inflow over the 21 nodes of its strip; on that grid the discrete rate is 21 m²/s rather than 20.

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `LaharPhysics` with `LaharSource` and `ShallowLayerFlux`, from `rsc/models/` | returns the rates of change of $(m, p, s, b)$ at every node |
| Domains | `Domain::new(channel_id(), …)` and `Domain::new(lake_id(), …)`, each with its `UniformGrid1D` | channel with the source, lake of still water |
| Edges | `EdgeTreatment::Wall` and `EdgeTreatment::Exchanged` at the channel ends, `Wall` at both lake ends | the walls and the lip |
| Scenario | `Scenario::multi(vec![channel, lake])` with two `.with_coupling(OutfallExchange { … })` | the two domains and the two halves of the exchange |
| Orchestrator | `MultiDomainOrchestrator::new()`, with `.with_domain(id, ForwardEulerSolver, …)` for each domain | advances both domains and runs the couplings |
| Run | `orchestrator().run(&scenario, &config)`, $\Delta t$ = 0.1 s, a state every 5 s up to 600 s | returns the saved states of both domains |

The scenario (constants, grids, initial states, models, coupling) is defined once in `rsc/models/lahar_outfall.rs`, with $\Delta x$ as a parameter; the example file holds the run settings, the diagnostics and the checks.

```mermaid
flowchart TD
    C["Channel domain\nlahar model, source, 801 nodes"] --> S["Scenario::multi"]
    L["Lake domain\nstill water, 601 nodes"] --> S
    X["Two OutfallExchange couplings\nlake gain, then channel loss"] --> S
    S --> O["MultiDomainOrchestrator::run\nForward Euler per domain, step 0.1 s"]
    O --> P["Each step\nadvance channel, advance lake, run the couplings"]
    P --> O
    O --> R["Saved states of both domains"]
    R --> V["Checks\nlake at rest, exchange, Rankine–Hugoniot"]
```

## Result and comparison with the exact solution

![Animation: depth of the lahar along the channel, then free surface of the lake above its level at rest, from 0 to 600 s](lahar_lake_wave_simul.svg)

The animation shows one saved state every 5 s, from 0 to 600 s: at the top, the depth of the lahar along the channel; at the bottom, the free surface of the lake above its level at rest. It plays where the SVG is shown as an image, on this wiki or in a browser; a viewer that does not play SVG animations shows the first frame, the lake at rest.

**The flow at the lip.** The lahar wets the channel outlet between 300 and 400 s. At the outlet it runs at about 10 m/s over a depth of 1.9 m, with a solids fraction of 0.165 and a discharge of 19 m²/s, against 0.2 and 21 m²/s at the source: settling has removed about a quarter of the solids on the way. Its **Froude number**, the ratio of the flow speed to the speed of small surface waves,

```math
\text{Fr} = \frac{u}{\sqrt{g \cdot h}}
```

is 2.34: the flow is supercritical, faster than the waves, as expected on a 3° slope.

**The checks.**

| Check | Measured | Tolerance |
|---|---|---|
| Lake bitwise at rest until the outlet is wet | every saved lake state up to 400 s equals the initial one | exact |
| Exchange, mass: channel loss against lake gain, relative to the injected mass | $1.6 \cdot 10^{-14}$ | $10^{-13}$ |
| Exchange, solids, relative to the injected solids | $3.3 \cdot 10^{-14}$ | $10^{-13}$ |
| Bore celerity, $`\lvert c - c_{RH} \rvert / c_{RH}`$ | $1.15 \cdot 10^{-3}$ | $2.5 \cdot 10^{-3}$ |
| Mass relation, $`\lvert u_1 - c \cdot (1 - h_0 / h_1) \rvert / u_1`$ | $2.11 \cdot 10^{-3}$ | $4 \cdot 10^{-3}$ |

The inventories of the exchange count the layer and the deposit, per unit length, each node as a cell of width $\Delta x$:

```math
\text{mass: } m + \rho_b \cdot b, \qquad \text{solids: } s + \psi_b \cdot b
```

Their differences are rounding errors. For the bore, the example locates the toe at each saved state from 500 s, where the depth crosses the mean of the two depths,

```math
h(x_f) = \frac{h_0 + h_1}{2}
```

averages $`h_1`$ and $`u_1`$ over the nodes 40 to 100 m behind it, and derives the celerity from centred differences of the toe position between saved states, over 19 states. At 600 s the toe is at 6620 m, 2620 m into the lake, with $`h_1`$ = 16.55 m and $`u_1`$ = 1.22 m/s; the Rankine–Hugoniot speed is then 13.1 m/s, above the 12.13 m/s of a small wave.

**What the lake holds behind the front.** At 600 s the front stands about 1.7 m above the level at rest, over pure water. Over the first 150 m of the lake, the lahar itself fills the layer, with a solids fraction between 0.162 and 0.164, almost that of the outflow; it thins out between 150 and 350 m. This layer is denser than the water ahead and stands about 0.12 m *below* the level at rest, yet it weighs more on the bed: its mass per unit area $`\bar{\rho} \cdot h`$ is about 18,830 kg/m², against 16,740 kg/m² for the pure water behind the front. Pressure in a shallow layer is hydrostatic, so a denser mixture balances the flow with less depth.

The model averages the flow over its depth, so the lahar fills the whole water column near the inlet. A real flow denser than the lake would plunge and run along the bed as a turbidity current under clear water. Representing that needs a model with two superposed layers, each with its own depth, velocity and density, coupled by the pressure and the friction at their interface. Such a model is not implemented; it will be added to oxiflow if a case needs it.

**Where the bore errors come from.** They depend neither on $\Delta x$ (2.5 and 1.25 m give the same), nor on $\Delta t$ (0.05 s), nor on the integrator (RK4): they come from averaging $`h_1`$ behind a front that friction slowly reshapes. Averaged 100 to 300 m behind the toe, $`h_1`$ gives errors up to $6 \cdot 10^{-3}$ on the mass relation; without friction in the lake, both errors stay under $3 \cdot 10^{-3}$ in both windows.

## Where to go next

- [Physical domains and equations](Physical-equations#free-surface-flow-shallow-water) — free-surface flow among the other domains
- [Spatial integrators](Spatial-integrators#English) — conservative schemes, limiters and Riemann problems
- [Temporal integration](Temporal-integration#English) — multi-domain coupling and operator splitting

---

<a name="French"></a>
# Exemple : un lahar qui se jette dans un lac

[🇬🇧 English](#English) | 🇫🇷 Français

Un lahar, un écoulement d'eau chargée de débris volcaniques, descend un chenal de 4 km et se déverse par-dessus une lèvre dans un lac de 15 m de profondeur. Son arrivée soulève un **ressaut**, une marche mobile de la surface de l'eau : un front qui traverse le lac. Tant que le lahar l'alimente, le lac reste surélevé derrière le front ; ce qui traverse le lac est donc un front, et non une onde qui laisserait l'entrée derrière elle. Le chenal et le lac sont deux domaines sur leurs propres grilles, avancés ensemble par oxiflow et couplés seulement à la lèvre. L'exemple vérifie que le lac reste exactement au repos jusqu'à l'arrivée du lahar, que la masse et les solides passent d'une grille à l'autre sans perte, et que le ressaut respecte les conditions de saut des lois de conservation.

Source : `examples/lahar_lake_wave.rs` dans le dépôt, le scénario dans `rsc/models/lahar_outfall.rs` et le modèle de lahar dans `rsc/models/lahar_physics.rs`, `lahar_flux.rs` et `lahar_source.rs`. Il se lance par `cargo run --example lahar_lake_wave` et se termine en erreur si une vérification dépasse sa tolérance. `examples/lahar_lake_wave_simul.rs` rejoue le même calcul sous forme d'animation, `cargo run --release --example lahar_lake_wave_simul`.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source et des fichiers du modèle, les résultats de sa sortie. Les graphiques produits par `lahar_multifield_plot` montrent une autre expérience, le cas de validation du modèle seul ; ils ne sont pas repris ici.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![Un lahar qui descend un chenal jusqu'à un lac, et le ressaut dans le lac à t = 600 s](example-lahar-lake-wave.svg)

**Une couche moyennée sur sa hauteur.** Un lahar est bien plus mince que long : quelques mètres de hauteur sur des kilomètres. On peut donc moyenner sa vitesse et sa composition sur la hauteur, et décrire l'écoulement le long de l'axe $x$ du chenal par quelques champs : la hauteur $h$, la vitesse moyennée sur la hauteur $u$, et la **fraction solide** $\psi$, la part du volume occupée par les grains. C'est la même réduction que pour les équations en eaux peu profondes ([Domaines physiques](Physical-equations#écoulement-à-surface-libre-eaux-peu-profondes)). Le mélange a une **masse volumique apparente**, comprise entre celle de l'eau, $`\rho_f`$ = 1000 kg/m³, et celle des grains, $`\rho_s`$ = 2650 kg/m³ (quartz), pondérées par la part de chacun :

```math
\bar{\rho} = \rho_f \cdot (1 - \psi) + \rho_s \cdot \psi
```

**Le modèle.** L'exemple utilise la réduction à une dimension du modèle de Woodhouse, Hogg et Phillips ([DQ-032](https://github.com/biface/oxiflow/issues/85)). Il conserve quatre grandeurs par unité de largeur : la masse, la quantité de mouvement, le volume de solides, et la cote du fond $b$, qui change quand des grains se déposent ou sont érodés :

```math
m = \bar{\rho} \cdot h, \qquad p = \bar{\rho} \cdot h \cdot u, \qquad s = h \cdot \psi, \qquad b
```

Elles obéissent à quatre équations, une par grandeur conservée :

```math
\left\{
\begin{aligned}
\frac{\partial m}{\partial t} + \frac{\partial (m \cdot u)}{\partial x} &= -\rho_b \cdot \frac{\partial b}{\partial t} + Q \\
\frac{\partial p}{\partial t} + \frac{\partial}{\partial x}\left(p \cdot u + \frac{1}{2} \cdot \bar{\rho} \cdot g \cdot h^2\right) &= -\bar{\rho} \cdot g \cdot h \cdot \frac{\partial b}{\partial x} - \tau \\
\frac{\partial s}{\partial t} + \frac{\partial (s \cdot u)}{\partial x} &= -(D - E) + \psi_{src} \cdot Q \\
\frac{\partial b}{\partial t} &= \frac{D - E}{\psi_b}
\end{aligned}
\right.
```

- chaque flux est une grandeur transportée à la vitesse $u$ ; le flux de quantité de mouvement ajoute la poussée de la pression hydrostatique, $`\bar{\rho} \cdot g \cdot h^2 / 2`$, avec $g$ = 9,81 m/s² ;
- $Q$ est la source du lahar, répartie sur la bande de 50 à 150 m : 20 m²/s avec une fraction solide $`\psi_{src}`$ = 0,2, un écoulement **hyperconcentré** ;
- $D$ et $E$ sont les débits de dépôt et d'érosion des grains ; une couche déposée se tasse à $`\psi_b`$ = 0,6, avec la masse volumique $`\rho_b`$ ;
- $`-\bar{\rho} \cdot g \cdot h \cdot \partial b / \partial x`$ est l'entraînement par la pente du fond, et $\tau$ le frottement du fond sur l'écoulement. L'équation complète de la quantité de mouvement porte un terme de plus, la quantité de mouvement échangée avec le fond quand des matériaux se déposent ou sont érodés ; il est écrit dans `examples/lahar_multifield.rs`.

**Les choix de l'exemple.** Les grains sont des silts grossiers (sorte de limons), de 0,05 mm de diamètre ; ils se déposent partout, mais assez lentement pour qu'environ les trois quarts atteignent le lac. Le fond du chenal ne s'érode pas ($E = 0$) : l'efficacité d'érosion du cas de référence d'origine arracherait quelque 3 m de fond par seconde à 10 m/s, bien au-delà de ce qu'érode un lahar. Le frottement granulaire des écoulements denses, qui fait aussi partie du modèle, est désactivé. Le frottement est la loi de **Chézy** d'un écoulement turbulent dilué, opposée au mouvement et croissant avec le carré de la vitesse :

```math
\tau = C_d \cdot \bar{\rho} \cdot u \cdot \lvert u \rvert, \qquad C_d = 0{,}01
```

Cette valeur de $`C_d`$ correspond à un coefficient de Manning d'environ 0,04 pour une hauteur de 2 m.

**Le lac** est le même modèle avec d'autres paramètres : de l'eau pure au repos, de 15 m de profondeur et de 3000 m de long, sur un fond plat, fermé sur la rive opposée. Le chenal se termine par une lèvre au-dessus de la surface du lac, le front d'un delta : le lac ne peut pas remonter, et l'échange se fait dans un seul sens.

**Le ressaut et ses conditions de saut exactes.** L'eau qui entre dans le lac soulève une marche, le front, qui le traverse. À travers une marche mobile, la forme intégrale des lois de conservation ([Intégrateurs spatiaux](Spatial-integrators#lois-de-conservation)) reste valable même si les dérivées n'existent pas : ce qui entre dans la marche mobile doit en sortir. Écrites pour la masse et la quantité de mouvement de l'eau dans une eau calme de hauteur $`h_0`$, avec $`h_1`$ la hauteur derrière la marche et $`u_1`$ la vitesse à cet endroit, ces **conditions de Rankine–Hugoniot** donnent la vitesse $c$ du ressaut et la vitesse derrière lui :

```math
c = \sqrt{\frac{g \cdot h_1 \cdot (h_1 + h_0)}{2 \cdot h_0}}, \qquad u_1 = c \cdot \left(1 - \frac{h_0}{h_1}\right)
```

Un ressaut de hauteur finie va plus vite qu'une petite onde, dont la vitesse dans une eau calme de hauteur $`h_0`$ vaut

```math
\sqrt{g \cdot h_0} = 12{,}13 \text{ m/s} \quad \text{pour } h_0 = 15 \text{ m}
```

Le ressaut avance dans de l'eau pure, et les solides du lahar le suivent à $`u_1`$, moins vite que $c$ : les relations valent quelle que soit la masse volumique de l'écoulement entrant.

## Le problème numérique

**L'espace.** Les deux domaines utilisent un schéma de volumes finis conservatif, `ShallowLayerFlux`, défini avec le modèle : un **flux de Rusanov** sur une reconstruction limitée par MinMod ([Intégrateurs spatiaux](Spatial-integrators#variation-totale-et-limiteurs)). À chaque face, la reconstruction donne un état à gauche, $`U_L`$, et un à droite, $`U_R`$ (chacun formé des trois grandeurs transportées $m$, $p$ et $s$ ; le fond $b$ n'a pas de flux). Le flux de Rusanov prend la moyenne des flux physiques des deux états, moins une dissipation proportionnelle au saut entre eux :

```math
F_{face} = \frac{F(U_L) + F(U_R)}{2} - \frac{a}{2} \cdot (U_R - U_L), \qquad a = \max\left(\lvert u \rvert + \sqrt{g \cdot h}\right)
```

où $a$, la plus grande des vitesses d'onde locales des deux côtés, règle l'intensité de la dissipation. Le schéma est simple, robuste sur les ressauts et les fronts secs, et plus diffusif que les solveurs de Riemann exacts. Les deux grilles partagent le pas $\Delta x$ = 5 m : 801 nœuds dans le chenal, 601 dans le lac. Le pas doit être le même sur les deux, car le gradient de la pente du fond est calculé par une seule chaîne de calculateurs pour tous les domaines.

**Le temps.** Euler explicite avec $\Delta t$ = 0,1 s, l'intégrateur pour lequel ont été écrites les gardes du terme source contre les dépassements. La plus grande vitesse d'onde multipliée par $\Delta t / \Delta x$ vaut environ 0,3, dans la limite de Courant–Friedrichs–Lewy ([Stabilité numérique](Physical-equations#stabilité-numérique)). Un état est sauvegardé toutes les 5 s jusqu'à $t$ = 600 s, avant que le ressaut n'atteigne la rive opposée.

**Le couplage à travers la lèvre.** Chaque grille ne connaît que son propre domaine (invariant INV-3) : les deux ne sont couplées que par des `CouplingOperator`, que l'orchestrateur exécute entre les pas.

- Côté chenal, la face extérieure de la dernière cellule ne porte pas de flux propre (`EdgeTreatment::Exchanged`) ; côté lac, l'entrée est une paroi (`EdgeTreatment::Wall`), qui retient la pression hydrostatique propre du lac. L'extrémité amont du chenal et la rive opposée du lac sont aussi des parois.
- Deux opérateurs de couplage font passer le débit sortant du chenal, le flux physique $F$ de sa dernière cellule, par-dessus la lèvre : le premier ajoute $\Delta t \cdot F / \Delta x$ à la première cellule du lac ; le second retire la même quantité de la dernière cellule du chenal. Un opérateur n'écrit que dans son domaine cible ; l'échange en demande donc deux. Les deux lisent l'état du chenal, que le premier laisse intact : ils calculent le même flux, et ce que perd le chenal, le lac le gagne, à l'arrondi près. Leur ordre compte : le gain d'abord.
- La masse et les solides sont échangés exactement. La quantité de mouvement que perd le chenal entre dans le lac, mais la réaction de la lèvre n'est pas suivie : la quantité de mouvement n'est donc pas conservée à travers l'interface.
- L'échange suit le pas de chaque domaine (**séparation d'opérateurs**). L'état sauvegardé de la dernière cellule du chenal est donc l'état après l'échange, plus bas de 0,4 m que l'écoulement qui franchit la lèvre à $\Delta t$ = 0,1 s : l'exemple lit le débit sortant au nœud précédent.

**La source.** La source injecte la masse apparente de l'écoulement entrant sur les 21 nœuds de sa bande ; sur cette grille, le débit discret vaut 21 m²/s plutôt que 20.

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `LaharPhysics` avec `LaharSource` et `ShallowLayerFlux`, de `rsc/models/` | renvoie les vitesses de variation de $(m, p, s, b)$ en chaque nœud |
| Domaines | `Domain::new(channel_id(), …)` et `Domain::new(lake_id(), …)`, chacun avec sa `UniformGrid1D` | le chenal avec la source, le lac d'eau calme |
| Bords | `EdgeTreatment::Wall` et `EdgeTreatment::Exchanged` aux extrémités du chenal, `Wall` aux deux extrémités du lac | les parois et la lèvre |
| Scénario | `Scenario::multi(vec![channel, lake])` avec deux `.with_coupling(OutfallExchange { … })` | les deux domaines et les deux moitiés de l'échange |
| Orchestrateur | `MultiDomainOrchestrator::new()`, avec `.with_domain(id, ForwardEulerSolver, …)` pour chaque domaine | fait avancer les deux domaines et exécute les couplages |
| Exécution | `orchestrator().run(&scenario, &config)`, $\Delta t$ = 0,1 s, un état toutes les 5 s jusqu'à 600 s | renvoie les états sauvegardés des deux domaines |

Le scénario (constantes, grilles, états initiaux, modèles, couplage) est défini une seule fois dans `rsc/models/lahar_outfall.rs`, avec $\Delta x$ en paramètre ; le fichier de l'exemple contient les réglages du calcul, les diagnostics et les vérifications.

```mermaid
flowchart TD
    C["Domaine chenal\nmodèle de lahar, source, 801 nœuds"] --> S["Scenario::multi"]
    L["Domaine lac\neau calme, 601 nœuds"] --> S
    X["Deux couplages OutfallExchange\ngain du lac, puis perte du chenal"] --> S
    S --> O["MultiDomainOrchestrator::run\nEuler explicite par domaine, pas de 0,1 s"]
    O --> P["Chaque pas\navancer le chenal, avancer le lac, exécuter les couplages"]
    P --> O
    O --> R["États sauvegardés des deux domaines"]
    R --> V["Vérifications\nlac au repos, échange, Rankine–Hugoniot"]
```

## Résultat et comparaison avec la solution exacte

![Animation : hauteur du lahar le long du chenal, puis surface libre du lac au-dessus de son niveau au repos, de 0 à 600 s](lahar_lake_wave_simul.svg)

L'animation montre un état sauvegardé toutes les 5 s, de 0 à 600 s : en haut, la hauteur du lahar le long du chenal ; en bas, la surface libre du lac au-dessus de son niveau au repos. Elle se joue là où le SVG est affiché comme une image, sur ce wiki ou dans un navigateur ; une visionneuse qui ne joue pas les animations SVG montre la première image, le lac au repos.

**L'écoulement à la lèvre.** Le lahar mouille la sortie du chenal entre 300 et 400 s. À la sortie, il avance à environ 10 m/s sur une hauteur de 1,9 m, avec une fraction solide de 0,165 et un débit de 19 m²/s, contre 0,2 et 21 m²/s à la source : le dépôt a retiré environ un quart des solides en chemin. Son **nombre de Froude**, le rapport de la vitesse de l'écoulement à celle des petites ondes de surface,

```math
\text{Fr} = \frac{u}{\sqrt{g \cdot h}}
```

vaut 2,34 : l'écoulement est torrentiel, plus rapide que les ondes, comme on l'attend sur une pente de 3°.

**Les vérifications.**

| Vérification | Mesuré | Tolérance |
|---|---|---|
| Lac au repos, bit à bit, jusqu'à ce que la sortie soit mouillée | chaque état sauvegardé du lac jusqu'à 400 s égale l'état initial | exacte |
| Échange, masse : perte du chenal face au gain du lac, rapportée à la masse injectée | $1{,}6 \cdot 10^{-14}$ | $10^{-13}$ |
| Échange, solides, rapporté aux solides injectés | $3{,}3 \cdot 10^{-14}$ | $10^{-13}$ |
| Célérité du ressaut, $`\lvert c - c_{RH} \rvert / c_{RH}`$ | $1{,}15 \cdot 10^{-3}$ | $2{,}5 \cdot 10^{-3}$ |
| Relation de masse, $`\lvert u_1 - c \cdot (1 - h_0 / h_1) \rvert / u_1`$ | $2{,}11 \cdot 10^{-3}$ | $4 \cdot 10^{-3}$ |

Les inventaires de l'échange comptent la couche et le dépôt, par unité de longueur, chaque nœud comme une cellule de largeur $\Delta x$ :

```math
\text{masse : } m + \rho_b \cdot b, \qquad \text{solides : } s + \psi_b \cdot b
```

Leurs différences sont des erreurs d'arrondi. Pour le ressaut, l'exemple repère le pied à chaque état sauvegardé à partir de 500 s, là où la hauteur franchit la moyenne des deux hauteurs,

```math
h(x_f) = \frac{h_0 + h_1}{2}
```

moyenne $`h_1`$ et $`u_1`$ sur les nœuds situés de 40 à 100 m derrière lui, et tire la célérité de différences centrées de la position du pied entre états sauvegardés, sur 19 états. À 600 s, le pied est à 6620 m, 2620 m à l'intérieur du lac, avec $`h_1`$ = 16,55 m et $`u_1`$ = 1,22 m/s ; la vitesse de Rankine–Hugoniot vaut alors 13,1 m/s, au-dessus des 12,13 m/s d'une petite onde.

**Ce que le lac contient derrière le front.** À 600 s, le front se tient à environ 1,7 m au-dessus du niveau au repos, sur de l'eau pure. Sur les 150 premiers mètres du lac, c'est le lahar lui-même qui remplit la couche, avec une fraction solide comprise entre 0,162 et 0,164, presque celle de l'écoulement sortant ; elle s'amincit entre 150 et 350 m. Cette couche est plus dense que l'eau qui la précède et se tient à environ 0,12 m *sous* le niveau au repos, et pourtant elle pèse plus sur le fond : sa masse par unité de surface $`\bar{\rho} \cdot h`$ vaut environ 18 830 kg/m², contre 16 740 kg/m² pour l'eau pure derrière le front. La pression dans une couche mince est hydrostatique : un mélange plus dense équilibre l'écoulement avec une hauteur moindre.

Le modèle moyenne l'écoulement sur sa hauteur, si bien que le lahar remplit toute la colonne d'eau près de l'entrée. Un écoulement réel plus dense que le lac plongerait et courrait le long du fond en courant de turbidité, sous une eau claire. Le représenter demande un modèle à deux couches superposées, chacune avec sa hauteur, sa vitesse et sa masse volumique, couplées par la pression et le frottement à leur interface. Un tel modèle n'est pas implémenté ; il sera ajouté à oxiflow si un cas en a besoin.

**D'où viennent les écarts du ressaut.** Ils ne dépendent ni de $\Delta x$ (2,5 et 1,25 m donnent les mêmes), ni de $\Delta t$ (0,05 s), ni de l'intégrateur (RK4) : ils viennent de la moyenne de $`h_1`$ derrière un front que le frottement remodèle lentement. Moyennée de 100 à 300 m derrière le pied, $`h_1`$ donne des écarts allant jusqu'à $6 \cdot 10^{-3}$ sur la relation de masse ; sans frottement dans le lac, les deux écarts restent sous $3 \cdot 10^{-3}$ dans les deux fenêtres.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#écoulement-à-surface-libre-eaux-peu-profondes) — l'écoulement à surface libre parmi les autres domaines
- [Intégrateurs spatiaux](Spatial-integrators#French) — schémas conservatifs, limiteurs et problèmes de Riemann
- [Intégration temporelle](Temporal-integration#French) — couplage multi-domaines et séparation d'opérateurs
