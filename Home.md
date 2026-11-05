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

# 🇫🇷 Note d'introduction et d'explication sur Oxiflow

## forme canonique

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

_**Methodes numériques**_

- [Intégration et solveurs numériques](Numerical-integrators#French) — vue d'ensemble, raisonnement général, et liens vers les 5 pages détaillées
- [Conditions aux limites](Boundary-conditions#French)

_**Exemples**_

- [Exemples de référence](Reference-examples#French) — des cas traités, chacun contrôlé par une réponse connue indépendamment

_**Performance**_

- [Abaques de dispatch](Dispatch-abaques#French) — dimensionner les seuils de répartition séquentiel/parallèle à partir de graphiques mesurés
 
---
 
## Quick links
 
- 📦 [crates.io](https://crates.io/crates/oxiflow)
- 📖 [docs.rs](https://docs.rs/oxiflow)
