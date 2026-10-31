# 🇬🇧 Explanatory notes on Oxiflow

## Canonical form
Oxiflow is a generic engine and framework for solving differential equations related to transport, reaction, and diffusion problems.

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

## Documents

- [Architecture](Architecture#English)
- [Physical domains & equations](Physical-equations#English)
- [Numerical integrators & solvers](Numerical-integrators#English) — overview, general reasoning, and links to the 5 detailed pages
- [Dispatch abaques](Dispatch-abaques#English) — sizing the sequential/parallel dispatch thresholds from measured charts

# 🇫🇷 Note d'introduction et d'explication sur Oxiflow

## forme canonique

_Oxiflow est un moteur et un framework génériques pour la résolution des équations différentielles relatives aux problèmes de transport, réaction et diffusion_

$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$

## Documents

- [Architecture](Architecture#French)
- [Équations et domaines physiques](Physical-equations#French)
- [Intégration et solveurs numériques](Numerical-integrators#French) — vue d'ensemble, raisonnement général, et liens vers les 5 pages détaillées
- [Abaques de dispatch](Dispatch-abaques#French) — dimensionner les seuils de répartition séquentiel/parallèle à partir de graphiques mesurés
 
---
 
## Quick links
 
- 📦 [crates.io](https://crates.io/crates/oxiflow)
- 📖 [docs.rs](https://docs.rs/oxiflow)
