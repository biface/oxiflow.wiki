<a name="English"></a>
# Example: magnetic diffusion into a conductor

🇬🇧 English | [🇫🇷 Français](#French)

A uniform magnetic field is switched on next to the flat surface of a thick metal plate that held no field before. The field does not enter the metal at once: it creeps in, over a depth that grows like the square root of time. The example follows this diffusion in copper and in aluminium, in physical units, with oxiflow, and checks it against the exact solution and against the scaling of the penetration depth.

Source: `examples/magnetic_diffusion_1d.rs` in the repository; the model is defined in that file. Run it with `cargo run --example magnetic_diffusion_1d`; it exits with an error if a check exceeds its tolerance.

Every number on this page, the parameters of the model as well as the results, comes from that example as it is coded in oxiflow: the parameters from its source, the results from its output. The profiles of the diagram are drawn from the exact solution the example uses.

- [The physical problem](#the-physical-problem)
- [The numerical problem](#the-numerical-problem)
- [Organisation with oxiflow](#organisation-with-oxiflow)
- [Result and comparison with the exact solution](#result-and-comparison-with-the-exact-solution)

---

## The physical problem

![A field switched on at the surface of a metal plate, and the exact field profiles in copper and aluminium](example-magnetic-diffusion-1d.svg)

**Why the field does not enter at once.** A magnetic field $B$ is measured in tesla. When it starts to change inside a conductor, it induces an electric field (Faraday's law of induction), which drives electric currents in the metal (Ohm's law: the current density is the electric field times the **electrical conductivity** $\sigma$). Those currents create a magnetic field of their own (Ampère's law), which opposes the change (Lenz's rule). The applied field therefore has to push its way in against the currents it induces, and the better the conductor, the stronger those currents and the slower the penetration.

**The equation.** Combining the three laws, for the component of the field parallel to the surface, $B(x, t)$, at depth $x$ below it:

```math
\frac{\partial B}{\partial t} = \eta \cdot \frac{\partial^2 B}{\partial x^2}, \qquad \eta = \frac{1}{\mu_0 \cdot \sigma}
```

- $\sigma$ is the electrical conductivity, in siemens per metre: $5.96 \cdot 10^7$ S/m for copper, $3.77 \cdot 10^7$ S/m for aluminium (typical values at 20 °C);
- $`\mu_0`$ is the magnetic permeability of vacuum, taken as $4 \pi \cdot 10^{-7}$ H/m (since the 2019 revision of the SI it is a measured constant, which differs from that value by $5.4 \cdot 10^{-10}$ in relative terms, far below anything the example resolves);
- $\eta$ is the **magnetic diffusivity**, in m²/s: $1.335 \cdot 10^{-2}$ m²/s for copper, $2.111 \cdot 10^{-2}$ m²/s for aluminium.

It is the same diffusion equation as for heat ([Physical domains](Physical-equations#resistive-magnetic-diffusion)), with the field in place of the temperature. One approximation is made: Ampère's law is used without the **displacement current**, the term through which a changing electric field also creates a magnetic field. In a good conductor that term is negligible compared with the conduction currents, except at frequencies far beyond those considered here. This is therefore not a solver of Maxwell's equations, only of their diffusive regime.

**The setup.** A plate $L$ = 3 cm thick holds no field at $t$ = 0. From then on, the field at its surface is held at $`B_0`$ = 0.1 T, and its far face is held field-free.

**The exact solution.** For a conductor of infinite thickness (a **half-space**), the solution is

```math
B(x, t) = B_0 \cdot \text{erfc}\left(\frac{x}{2 \cdot \sqrt{\eta \cdot t}}\right)
```

$\text{erfc}$, the **complementary error function**, is a fixed function of one variable that equals 1 at 0 and falls smoothly to 0 as its argument grows. It is defined from the **error function** $\text{erf}$, an integral of the bell curve $`e^{-s^2}`$:

```math
\text{erf}(z) = \frac{2}{\sqrt{\pi}} \cdot \int_0^z e^{-s^2} \, ds, \qquad \text{erfc}(z) = 1 - \text{erf}(z)
```

$\text{erf}$ goes from 0 at $z = 0$ to 1 for large $z$; the factor $2 / \sqrt{\pi}$ makes that limit exactly 1. The solution depends on $x$ and $t$ only through the combination $x / \sqrt{\eta \cdot t}$: the profile keeps its shape and stretches with the square root of time, so the field needs four times longer to reach twice as deep.

The plate is finite, with its far face held at zero. The method of images, which builds the plate's solution from mirrored copies of the half-space one, bounds the difference between the two over the whole plate:

```math
\left\lvert B_{\text{plate}} - B_{\text{half-space}} \right\rvert \le B_0 \cdot \text{erfc}\left(\frac{L}{2 \cdot \sqrt{\eta \cdot t}}\right)
```

At the last time compared, $t$ = 1 ms, that bound is $`6.4 \cdot 10^{-9} \cdot B_0`$ in copper and $`3.9 \cdot 10^{-6} \cdot B_0`$ in aluminium, more than ten times below the tolerance. The half-space solution can therefore serve as the reference. The example computes $\text{erfc}$ with a classical Chebyshev approximation, accurate to $8.3 \cdot 10^{-8}$.

**The penetration depth.** The depth $`\delta_{1/2}`$ at which the field has reached half its surface value follows from $\text{erfc}(z) = 1/2$:

```math
\delta_{1/2}(t) = 2 \cdot \text{erfc}^{-1}(1/2) \cdot \sqrt{\eta \cdot t} \approx 0.953873 \cdot \sqrt{\eta \cdot t}
```

where $`\text{erfc}^{-1}`$ is the inverse function. Since $\eta$ is inversely proportional to $\sigma$, the depths in aluminium and in copper at the same time stand in the ratio

```math
\frac{\delta_{1/2, Al}}{\delta_{1/2, Cu}} = \sqrt{\frac{\eta_{Al}}{\eta_{Cu}}} = \sqrt{\frac{\sigma_{Cu}}{\sigma_{Al}}} \approx 1.257
```

the field going deeper in the poorer conductor.

## The numerical problem

**Space.** 121 nodes over the 3 cm, $\Delta x$ = 0.25 mm. The model reads one context value, the centred three-point Laplacian of the field, of second order, and multiplies it by $\eta$. The surface and the far face are held by `Dirichlet` conditions ([Boundary conditions](Boundary-conditions#English)).

**Time.** The initial data are discontinuous at the surface: 0 inside, $`B_0`$ on the face. BDF2 is L-stable and damps the stiffest modes that jump excites ([Temporal integration](Temporal-integration#English)). The step is $\Delta t = 10^{-5}$ s. An explicit step would have to stay below the diffusive limit, in copper

```math
\frac{\Delta x^2}{2 \cdot \eta} \approx 2.3 \cdot 10^{-6} \text{ s}
```

Here $`\eta \cdot \Delta t / \Delta x^2`$ is about 2.1 in copper and 3.4 in aluminium. At those values one Newton correction converges on this linear problem, and the solver keeps its default budget of one iteration, unlike the [heat-transfer example](Example-heat-transfer-1d#English), where that ratio reaches 690.

**Measuring the depth.** On the computed field, $`\delta_{1/2}`$ is located by linear interpolation between the two nodes that bracket $`B_0 / 2`$. The example checks the ratio $`\delta_{1/2} / \sqrt{\eta \cdot t}`$, which should take the same value at every time and in both metals.

## Organisation with oxiflow

| Part | In the example | Role |
|---|---|---|
| Model | `MagneticDiffusion1D`, defined in the example, one instance per metal | returns $\eta \cdot B''$ at every node; its initial state is 0 |
| Mesh | a `UniformGrid1D` of 121 nodes over 3 cm | the nodes |
| Boundary conditions | `Dirichlet::constant(…, 0.1)` on the lower face (the surface), `Dirichlet::constant(…, 0.0)` on the upper face | the applied field and the field-free far face |
| Domain and scenario | `Domain::new(…).with_boundary_conditions(…)`, then `Scenario::multi` | one domain with its conditions |
| Calculator | `FDLaplacianCalculator` | provides $B''$ as a context variable |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt: 1e-5 }).saving_every(n), IntegratorKind::BDF2)`, plus the calculator | end time, fixed step, saved states |
| Solver | `BDF2Solver::new().solve(&scenario, &config)`, once per metal | advances the run |

```mermaid
flowchart TD
    M["MagneticDiffusion1D\nη of copper or aluminium, no initial field"] --> D["Domain\nDirichlet 0.1 T at the surface, 0 at the far face"]
    G["UniformGrid1D\n121 nodes over 3 cm"] --> D
    D --> S["Scenario::multi"]
    C["FDLaplacianCalculator"] --> K["SolverConfiguration\nstep 10 µs, BDF2"]
    S --> R["BDF2Solver::solve\nonce per metal"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Checks\nprofile against erfc, depth against √(η·t)"]
```

## Result and comparison with the exact solution

Checked at 0.25, 0.5 and 1 ms. The profile error is the largest difference over the nodes between the computed field and $`B_0 \cdot \text{erfc}`$, with a tolerance of $5 \cdot 10^{-5}$ T ($`5 \cdot 10^{-4} \cdot B_0`$); the depth ratio is compared with 0.9538725, with a relative tolerance of $10^{-3}$:

| Metal | Time | Profile error | $`\delta_{1/2}`$ | $`\delta_{1/2} / \sqrt{\eta \cdot t}`$ | Relative error |
|---|---|---|---|---|---|
| Copper | 0.25 ms | $2.27 \cdot 10^{-5}$ T | 1.7425 mm | 0.953763 | $1.2 \cdot 10^{-4}$ |
| Copper | 0.5 ms | $1.13 \cdot 10^{-5}$ T | 2.4650 mm | 0.954026 | $1.6 \cdot 10^{-4}$ |
| Copper | 1 ms | $5.92 \cdot 10^{-6}$ T | 3.4855 mm | 0.953879 | $7.1 \cdot 10^{-6}$ |
| Aluminium | 0.25 ms | $1.56 \cdot 10^{-5}$ T | 2.1920 mm | 0.954209 | $3.5 \cdot 10^{-4}$ |
| Aluminium | 0.5 ms | $7.04 \cdot 10^{-6}$ T | 3.0997 mm | 0.954138 | $2.8 \cdot 10^{-4}$ |
| Aluminium | 1 ms | $3.63 \cdot 10^{-6}$ T | 4.3831 mm | 0.954013 | $1.5 \cdot 10^{-4}$ |

The profile error halves each time $t$ doubles: it comes mostly from the jump at the surface, which fades as the field profile widens over more nodes. It converges at second order in space (measured on 61, 121 and 241 nodes, aluminium, at 0.25 ms). The depth ratio is the same at every time and in both metals to within $3.5 \cdot 10^{-4}$, which confirms the $\sqrt{t}$ growth and the dependence on the conductivity through $\eta$ alone.

The ratio of the depths in aluminium and copper, reported without being checked, is 1.2579 at 0.25 ms and 1.2575 at 0.5 and 1 ms, for an expected $`\sqrt{\sigma_{Cu} / \sigma_{Al}}`$ = 1.2573.

## Where to go next

- [Physical domains and equations](Physical-equations#resistive-magnetic-diffusion) — magnetic diffusion among the other domains
- [Heat-transfer example](Example-heat-transfer-1d#English) — the same equation for temperature, with a much stiffer step
- [Temporal integration](Temporal-integration#English) — L-stability and the initial jump

---

<a name="French"></a>
# Exemple : diffusion magnétique dans un conducteur

[🇬🇧 English](#English) | 🇫🇷 Français

Un champ magnétique uniforme est établi près de la surface plane d'une plaque métallique épaisse qui ne contenait aucun champ. Le champ n'entre pas d'un coup dans le métal : il y pénètre progressivement, sur une profondeur qui croît comme la racine carrée du temps. L'exemple suit cette diffusion dans le cuivre et dans l'aluminium, en unités physiques, avec oxiflow, et la compare à la solution exacte et à la loi d'échelle de la profondeur de pénétration.

Source : `examples/magnetic_diffusion_1d.rs` dans le dépôt ; le modèle est défini dans ce fichier. Il se lance par `cargo run --example magnetic_diffusion_1d` et se termine en erreur si une vérification dépasse sa tolérance.

Toutes les valeurs chiffrées de cette page, paramètres du modèle comme résultats, viennent de cet exemple tel qu'il est codé dans oxiflow : les paramètres de sa source, les résultats de sa sortie. Les profils du schéma sont tracés à partir de la solution exacte qu'utilise l'exemple.

- [Le problème physique](#le-problème-physique)
- [Le problème numérique](#le-problème-numérique)
- [Organisation avec oxiflow](#organisation-avec-oxiflow)
- [Résultat et comparaison avec la solution exacte](#résultat-et-comparaison-avec-la-solution-exacte)

---

## Le problème physique

![Un champ établi à la surface d'une plaque métallique, et les profils de champ exacts dans le cuivre et l'aluminium](example-magnetic-diffusion-1d.svg)

**Pourquoi le champ n'entre pas d'un coup.** Un champ magnétique $B$ se mesure en tesla. Quand il commence à varier dans un conducteur, il induit un champ électrique (loi de l'induction de Faraday), qui met en mouvement des courants électriques dans le métal (loi d'Ohm : la densité de courant vaut le champ électrique multiplié par la **conductivité électrique** $\sigma$). Ces courants créent leur propre champ magnétique (loi d'Ampère), qui s'oppose au changement (règle de Lenz). Le champ appliqué doit donc se frayer un chemin contre les courants qu'il induit ; et plus le conducteur est bon, plus ces courants sont forts et plus la pénétration est lente.

**L'équation.** En combinant les trois lois, pour la composante du champ parallèle à la surface, $B(x, t)$, à la profondeur $x$ sous celle-ci :

```math
\frac{\partial B}{\partial t} = \eta \cdot \frac{\partial^2 B}{\partial x^2}, \qquad \eta = \frac{1}{\mu_0 \cdot \sigma}
```

- $\sigma$ est la conductivité électrique, en siemens par mètre : $5{,}96 \cdot 10^7$ S/m pour le cuivre, $3{,}77 \cdot 10^7$ S/m pour l'aluminium (valeurs usuelles à 20 °C) ;
- $`\mu_0`$ est la perméabilité magnétique du vide, prise égale à $4 \pi \cdot 10^{-7}$ H/m (depuis la révision du SI de 2019, c'est une constante mesurée, qui diffère de cette valeur de $5{,}4 \cdot 10^{-10}$ en relatif, très en deçà de ce que l'exemple résout) ;
- $\eta$ est la **diffusivité magnétique**, en m²/s : $1{,}335 \cdot 10^{-2}$ m²/s pour le cuivre, $2{,}111 \cdot 10^{-2}$ m²/s pour l'aluminium.

C'est la même équation de diffusion que pour la chaleur ([Domaines physiques](Physical-equations#diffusion-magnétique-résistive)), avec le champ à la place de la température. Une approximation est faite : la loi d'Ampère est utilisée sans le **courant de déplacement**, le terme par lequel un champ électrique variable crée lui aussi un champ magnétique. Dans un bon conducteur, ce terme est négligeable devant les courants de conduction, sauf à des fréquences bien au-delà de celles considérées ici. Ce n'est donc pas un solveur des équations de Maxwell, seulement de leur régime diffusif.

**La configuration.** Une plaque d'épaisseur $L$ = 3 cm ne contient aucun champ à $t$ = 0. Dès lors, le champ à sa surface est tenu à $`B_0`$ = 0,1 T, et sa face opposée est tenue sans champ.

**La solution exacte.** Pour un conducteur d'épaisseur infinie (un **demi-espace**), la solution est

```math
B(x, t) = B_0 \cdot \text{erfc}\left(\frac{x}{2 \cdot \sqrt{\eta \cdot t}}\right)
```

$\text{erfc}$, la **fonction d'erreur complémentaire**, est une fonction fixe d'une variable, qui vaut 1 en 0 et décroît régulièrement vers 0 quand son argument grandit. Elle se définit à partir de la **fonction d'erreur** $\text{erf}$, une intégrale de la courbe en cloche $`e^{-s^2}`$ :

```math
\text{erf}(z) = \frac{2}{\sqrt{\pi}} \cdot \int_0^z e^{-s^2} \, ds, \qquad \text{erfc}(z) = 1 - \text{erf}(z)
```

$\text{erf}$ va de 0 en $z = 0$ à 1 pour $z$ grand ; le facteur $2 / \sqrt{\pi}$ rend cette limite exactement égale à 1. La solution ne dépend de $x$ et de $t$ qu'à travers la combinaison $x / \sqrt{\eta \cdot t}$ : le profil garde sa forme et s'étire comme la racine carrée du temps ; le champ met donc quatre fois plus de temps pour aller deux fois plus profond.

La plaque est finie, sa face opposée tenue à zéro. La méthode des images, qui construit la solution de la plaque à partir de copies réfléchies de celle du demi-espace, borne l'écart entre les deux sur toute la plaque :

```math
\left\lvert B_{\text{plaque}} - B_{\text{demi-espace}} \right\rvert \le B_0 \cdot \text{erfc}\left(\frac{L}{2 \cdot \sqrt{\eta \cdot t}}\right)
```

Au dernier instant comparé, $t$ = 1 ms, cette borne vaut $`6{,}4 \cdot 10^{-9} \cdot B_0`$ dans le cuivre et $`3{,}9 \cdot 10^{-6} \cdot B_0`$ dans l'aluminium, plus de dix fois sous la tolérance. La solution du demi-espace peut donc servir de référence. L'exemple calcule $\text{erfc}$ par une approximation de Tchebychev classique, précise à $8{,}3 \cdot 10^{-8}$.

**La profondeur de pénétration.** La profondeur $`\delta_{1/2}`$ où le champ atteint la moitié de sa valeur de surface découle de $\text{erfc}(z) = 1/2$ :

```math
\delta_{1/2}(t) = 2 \cdot \text{erfc}^{-1}(1/2) \cdot \sqrt{\eta \cdot t} \approx 0{,}953873 \cdot \sqrt{\eta \cdot t}
```

où $`\text{erfc}^{-1}`$ est la fonction réciproque. Comme $\eta$ est inversement proportionnelle à $\sigma$, les profondeurs dans l'aluminium et dans le cuivre au même instant sont dans le rapport

```math
\frac{\delta_{1/2, Al}}{\delta_{1/2, Cu}} = \sqrt{\frac{\eta_{Al}}{\eta_{Cu}}} = \sqrt{\frac{\sigma_{Cu}}{\sigma_{Al}}} \approx 1{,}257
```

le champ allant plus profond dans le moins bon conducteur.

## Le problème numérique

**L'espace.** 121 nœuds sur les 3 cm, $\Delta x$ = 0,25 mm. Le modèle lit une seule valeur de contexte, le laplacien centré à trois points du champ, d'ordre 2, et la multiplie par $\eta$. La surface et la face opposée sont tenues par des conditions `Dirichlet` ([Conditions aux limites](Boundary-conditions#French)).

**Le temps.** Les données initiales sont discontinues à la surface : 0 à l'intérieur, $`B_0`$ sur la face. BDF2 est L-stable et amortit les modes les plus raides qu'excite ce saut ([Intégration temporelle](Temporal-integration#French)). Le pas vaut $\Delta t = 10^{-5}$ s. Un pas explicite devrait rester sous la limite diffusive, dans le cuivre

```math
\frac{\Delta x^2}{2 \cdot \eta} \approx 2{,}3 \cdot 10^{-6} \text{ s}
```

Ici, $`\eta \cdot \Delta t / \Delta x^2`$ vaut environ 2,1 dans le cuivre et 3,4 dans l'aluminium. À ces valeurs, une seule correction de Newton converge sur ce problème linéaire, et le solveur garde son budget par défaut d'une itération, contrairement à l'[exemple de transfert thermique](Example-heat-transfer-1d#French), où ce rapport atteint 690.

**Mesurer la profondeur.** Sur le champ calculé, $`\delta_{1/2}`$ est localisée par interpolation linéaire entre les deux nœuds qui encadrent $`B_0 / 2`$. L'exemple vérifie le rapport $`\delta_{1/2} / \sqrt{\eta \cdot t}`$, qui doit prendre la même valeur à chaque instant et dans les deux métaux.

## Organisation avec oxiflow

| Partie | Dans l'exemple | Rôle |
|---|---|---|
| Modèle | `MagneticDiffusion1D`, défini dans l'exemple, une instance par métal | renvoie $\eta \cdot B''$ en chaque nœud ; son état initial est nul |
| Maillage | une `UniformGrid1D` de 121 nœuds sur 3 cm | les nœuds |
| Conditions aux limites | `Dirichlet::constant(…, 0.1)` sur la face inférieure (la surface), `Dirichlet::constant(…, 0.0)` sur la face supérieure | le champ appliqué et la face opposée sans champ |
| Domaine et scénario | `Domain::new(…).with_boundary_conditions(…)`, puis `Scenario::multi` | un domaine avec ses conditions |
| Calculateur | `FDLaplacianCalculator` | fournit $B''$ comme variable de contexte |
| Configuration | `SolverConfiguration::new(TimeConfiguration::new(end, StepControl::Fixed { dt: 1e-5 }).saving_every(n), IntegratorKind::BDF2)`, plus le calculateur | temps final, pas fixe, états sauvegardés |
| Solveur | `BDF2Solver::new().solve(&scenario, &config)`, une fois par métal | fait avancer le calcul |

```mermaid
flowchart TD
    M["MagneticDiffusion1D\nη du cuivre ou de l'aluminium, pas de champ initial"] --> D["Domaine\nDirichlet 0,1 T à la surface, 0 à la face opposée"]
    G["UniformGrid1D\n121 nœuds sur 3 cm"] --> D
    D --> S["Scenario::multi"]
    C["FDLaplacianCalculator"] --> K["SolverConfiguration\npas de 10 µs, BDF2"]
    S --> R["BDF2Solver::solve\nune fois par métal"]
    K --> R
    R --> T["SimulationResult"]
    T --> V["Vérifications\nprofil face à erfc, profondeur face à √(η·t)"]
```

## Résultat et comparaison avec la solution exacte

Vérifié à 0,25, 0,5 et 1 ms. L'écart de profil est la plus grande différence sur les nœuds entre le champ calculé et $`B_0 \cdot \text{erfc}`$, avec une tolérance de $5 \cdot 10^{-5}$ T ($`5 \cdot 10^{-4} \cdot B_0`$) ; le rapport de profondeur est comparé à 0,9538725, avec une tolérance relative de $10^{-3}$ :

| Métal | Instant | Écart de profil | $`\delta_{1/2}`$ | $`\delta_{1/2} / \sqrt{\eta \cdot t}`$ | Écart relatif |
|---|---|---|---|---|---|
| Cuivre | 0,25 ms | $2{,}27 \cdot 10^{-5}$ T | 1,7425 mm | 0,953763 | $1{,}2 \cdot 10^{-4}$ |
| Cuivre | 0,5 ms | $1{,}13 \cdot 10^{-5}$ T | 2,4650 mm | 0,954026 | $1{,}6 \cdot 10^{-4}$ |
| Cuivre | 1 ms | $5{,}92 \cdot 10^{-6}$ T | 3,4855 mm | 0,953879 | $7{,}1 \cdot 10^{-6}$ |
| Aluminium | 0,25 ms | $1{,}56 \cdot 10^{-5}$ T | 2,1920 mm | 0,954209 | $3{,}5 \cdot 10^{-4}$ |
| Aluminium | 0,5 ms | $7{,}04 \cdot 10^{-6}$ T | 3,0997 mm | 0,954138 | $2{,}8 \cdot 10^{-4}$ |
| Aluminium | 1 ms | $3{,}63 \cdot 10^{-6}$ T | 4,3831 mm | 0,954013 | $1{,}5 \cdot 10^{-4}$ |

L'écart de profil est divisé par deux chaque fois que $t$ double : il vient surtout du saut à la surface, qui s'estompe à mesure que le profil du champ s'élargit sur davantage de nœuds. Il converge à l'ordre 2 en espace (mesuré sur 61, 121 et 241 nœuds, aluminium, à 0,25 ms). Le rapport de profondeur est le même à chaque instant et dans les deux métaux à $3{,}5 \cdot 10^{-4}$ près, ce qui confirme la croissance en $\sqrt{t}$ et la dépendance à la conductivité par $\eta$ seule.

Le rapport des profondeurs dans l'aluminium et dans le cuivre, rapporté sans être vérifié, vaut 1,2579 à 0,25 ms et 1,2575 à 0,5 et 1 ms, pour une valeur attendue $`\sqrt{\sigma_{Cu} / \sigma_{Al}}`$ = 1,2573.

## Pour aller plus loin

- [Domaines physiques et équations](Physical-equations#diffusion-magnétique-résistive) — la diffusion magnétique parmi les autres domaines
- [Exemple de transfert thermique](Example-heat-transfer-1d#French) — la même équation pour la température, avec un pas bien plus raide
- [Intégration temporelle](Temporal-integration#French) — L-stabilité et saut initial
