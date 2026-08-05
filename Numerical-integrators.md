<a name="English"></a>
# Numerical integrators & solvers — overview

🇬🇧 English | [🇫🇷 Français](#French)

Every oxiflow solver sits at the intersection of three orthogonal choices — *when* to evaluate the physics in time, *how* to discretise space, and, if the time choice is implicit, *how* to solve the resulting algebraic system. Nothing in the code restricts which choices can be combined — every trait is orthogonal, so any pairing compiles and runs. But two distinct numerical-analysis principles, not architectural rules, make some pairings more sensible than others:

- **Explicit integrators are picked for accuracy, so their spatial partner should match their own order.** The overall error is capped by whichever of the two orders is lower — pairing 1st-order Euler with 5th-order WENO wastes the spatial scheme's accuracy on a temporal error that already dominates. Higher-order explicit integrators (RK4, DoPri45) reach further across the spatial schemes for exactly this reason: the orders stay comparable, and nothing is wasted.
- **Implicit integrators are picked for stability, not accuracy — so this reasoning doesn't apply to them.** Backward Euler, Crank-Nicolson, and BDF2 exist to hold a large time step on a stiff problem; once that stability is secured, there is no accuracy-based reason to prefer one spatial scheme over another, so all three pair naturally with any of them — including the adaptive WENO/limiter blend, precisely the case (strong advection *and* a sharp front) where the implicit solver's stability is needed most.

The two diagrams below make this concrete: what a single step actually does to a physical volume, and how far each integrator reasonably reaches across the spatial schemes.

![Where the integrator and the solver actually act, between two instants](control-volume-two-instants.svg)

![How far each integrator reaches across spatial schemes](solver-reach-3d.svg)

## Documents

- [Explicit solvers](Explicit-solvers#English)
- [Implicit solvers](Implicit-solvers#English)
- [Solving machinery](Solving-machinery#English)
- [Temporal integration](Temporal-integration#English)
- [Spatial integrators](Spatial-integrators#English)

---

<a name="French"></a>
# Intégration et solveurs numériques — vue d'ensemble

[🇬🇧 English](#English) | 🇫🇷 Français

Chaque solveur d'oxiflow se situe à l'intersection de trois choix orthogonaux — *quand* évaluer la physique dans le temps, *comment* discrétiser l'espace, et, si le choix temporel est implicite, *comment* résoudre le système algébrique qui en résulte. Rien dans le code ne restreint les combinaisons possibles — chaque trait est orthogonal, donc n'importe quel appariement compile et tourne. Mais deux principes d'analyse numérique distincts, pas des règles architecturales, rendent certains appariements plus judicieux que d'autres :

- **Les intégrateurs explicites sont choisis pour leur précision, donc leur partenaire spatial doit correspondre à leur propre ordre.** L'erreur globale est plafonnée par le plus faible des deux ordres — associer Euler (1er ordre) à WENO (5e ordre) gaspille la précision du schéma spatial sur une erreur temporelle qui domine déjà tout. Les intégrateurs explicites d'ordre plus élevé (RK4, DoPri45) vont plus loin parmi les schémas spatiaux exactement pour cette raison : les ordres restent comparables, rien n'est gaspillé.
- **Les intégrateurs implicites sont choisis pour leur stabilité, pas leur précision — ce raisonnement ne s'applique donc pas à eux.** Backward Euler, Crank-Nicolson et BDF2 existent pour tenir un grand pas de temps sur un problème raide ; une fois cette stabilité acquise, il n'y a aucune raison liée à la précision de préférer un schéma spatial à un autre, donc les trois s'associent naturellement à n'importe lequel — y compris le mélange adaptatif WENO/limiteur, précisément le cas (forte advection *et* front raide) où la stabilité du solveur implicite est le plus nécessaire.

Les deux schémas ci-dessous rendent cela concret : ce qu'un seul pas fait réellement à un volume physique, et jusqu'où chaque intégrateur va raisonnablement parmi les schémas spatiaux.

![Où l'intégrateur et le solveur agissent réellement, entre deux instants](control-volume-two-instants.svg)

![Jusqu'où chaque intégrateur va parmi les schémas spatiaux](solver-reach-3d.svg)

## Documents

- [Solveurs explicites](Explicit-solvers#French)
- [Solveurs implicites](Implicit-solvers#French)
- [Machinerie de résolution](Solving-machinery#French)
- [Intégration temporelle](Temporal-integration#French)
- [Intégrateurs spatiaux](Spatial-integrators#French)
