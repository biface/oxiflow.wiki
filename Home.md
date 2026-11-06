# 🇬🇧 Explanatory notes on Oxiflow

## Canonical form
Oxiflow is a generic engine and framework for solving differential equations related to transport, reaction, and diffusion problems.

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

## Documents

- [Architecture](Architecture#English) — the structure of the engine, its contracts, and a map of the pages below

_**Engine**_

- [Context calculators](Context-calculators#English) — what a model reads besides its state: coefficients, tabulated series, integrals, derivatives
- [Multi-domain runs and coupling](Multi-domain-coupling#English) — several domains in one run, and the operators that couple them
- [Persistence and configuration](Persistence-and-configuration#English) — snapshots, resuming a run, VTK export, domains described in a file
- [Vector fields and GPU readiness](Vector-fields-and-GPU#English) — several unknowns per node, and what the data must look like for a GPU

_**Physics**_

- [Physical domains & equations](Physical-equations#English)

_**Numerical methods**_

- [Numerical integrators & solvers](Numerical-integrators#English) — overview, general reasoning, and links to the 5 detailed pages
- [Boundary conditions](Boundary-conditions#English)

_**Examples**_

- [Reference examples](Reference-examples#English) — worked cases, each checked against an answer known independently

_**Performance**_

- [Dispatch abaques](Dispatch-abaques#English) — sizing the sequential/parallel dispatch thresholds from measured charts

**Versioning note:**

> Public API stability (1.0.0, [DQ-016](https://github.com/biface/oxiflow/issues/16)) is not tied, for now, to the milestones currently in progress. The freeze will be evaluated regularly but will not be reached before version v0.30.0, once the numerical core is judged "exhaustive". However, `cargo-semver-checks` runs in the release pipeline from version [v0.10.0](https://github.com/biface/oxiflow/milestone/18) onward, applying Cargo's `0.x` compatibility rules (a `0.x` minor bump is an allowed breaking change) until version 1.0.0 is actually declared. Development is not chaotic, however: API stability is systematically assessed at every development step and every enrichment of this library's interface. — @biface, September 2026

# 🇫🇷 Note d'introduction et d'explication sur Oxiflow

## Forme canonique

_Oxiflow est un moteur et un framework génériques pour la résolution des équations différentielles relatives aux problèmes de transport, réaction et diffusion_

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

## Documents

- [Architecture](Architecture#French) — la structure du moteur, ses contrats, et une carte des pages ci-dessous

_**Moteur**_

- [Calculateurs de contexte](Context-calculators#French) — ce qu'un modèle lit en plus de son état : coefficients, séries tabulées, intégrales, dérivées
- [Calculs multi-domaines et couplage](Multi-domain-coupling#French) — plusieurs domaines dans un même calcul, et les opérateurs qui les couplent
- [Persistance et configuration](Persistence-and-configuration#French) — instantanés, reprise d'un calcul, export VTK, domaines décrits dans un fichier
- [Champs vectoriels et préparation au GPU](Vector-fields-and-GPU#French) — plusieurs inconnues par nœud, et la forme que doivent avoir les données pour un GPU

_**Physique**_

- [Équations et domaines physiques](Physical-equations#French)

_**Méthodes numériques**_

- [Intégration et solveurs numériques](Numerical-integrators#French) — vue d'ensemble, raisonnement général, et liens vers les 5 pages détaillées
- [Conditions aux limites](Boundary-conditions#French)

_**Exemples**_

- [Exemples de référence](Reference-examples#French) — des cas traités, chacun contrôlé par une réponse connue indépendamment

_**Performance**_

- [Abaques de dispatch](Dispatch-abaques#French) — dimensionner les seuils de répartition séquentiel/parallèle à partir de graphiques mesurés

**Note de versionnement :**

> la stabilité de l'API publique (1.0.0, [DQ-016](https://github.com/biface/oxiflow/issues/16)) n'est pas liée pour le moment aux développements en cours. Le gel sera évalué régulièrement mais ne sera pas atteint avant la version v0.30.0 où le noyau numérique est jugé « exhaustif ». Cependant, `cargo-semver-checks` s'exécute dans le pipeline de publication à partir de la version [v0.10.0](https://github.com/biface/oxiflow/milestone/18), en appliquant les règles de compatibilité `0.x` de Cargo (une mise à jour mineure `0.x` est un changement de compatibilité autorisé) jusqu'à ce que la version 1.0.0 soit effectivement déclarée. Les développements ne sont cependant pas chaotiques : la stabilité de l'API est systématiquement évaluée à chaque pas de développement et d'enrichissement de l'interface de cette bibliothèque. — @biface, septembre 2026

---

## Quick links

- 📦 [crates.io](https://crates.io/crates/oxiflow)
- 📖 [docs.rs](https://docs.rs/oxiflow)
