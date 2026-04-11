# Principes d'architecture
 
[🇬🇧 English](Architecture-EN) | 🇫🇷 Français
 
---
 
## Séparation : Quoi et comment...
 
oxiflow impose une séparation stricte en trois pôles :
 
```mermaid
graph TD
    PM["PhysicalModel\n(déclare)"]
    CC["ContextCalculator\n(calcule)"]
    SV["Solver\n(orchestre)"]
    SC["Scenario\n— pôle WHAT —"]
    CF["SolverConfiguration\n— pôle HOW —"]
    SR["SimulationResult"]
 
    PM -->|contient| SC
    CC -->|contient| CF
    SV -->|reçoit| SC
    SV -->|reçoit| CF
    SV -->|produit| SR
```
 
| Pôle | Type | Responsabilité |
|---|---|---|
| Quoi | `Scenario` | Déclaration du problème : modèle, maillage, CL, domaines |
| Comment | `SolverConfiguration` | Configuration : intégrateur, pas de temps, calculateurs |
| Exécution | `Solver` | Orchestre la boucle temporelle |
 
---
 
## Cinq composants

```mermaid
graph TD
    subgraph "Objets partagés - les contextes et erreurs"
        CV["ContextVariable\nHash+Eq key\n#[non_exhaustive]"]
        CVL["ContextValue\n6 active variants\n#[non_exhaustive]"]
        ERR["OxiflowError\n7 typed variants"]
        RC["RequiresContext\ntrait"]
    end
 
    subgraph "Actions"
        PM["PhysicalModel\ncalule · etat physique"]
        CALC["ContextCalculator\nfourni · contexte"]
        SOL["Solver\norchestre"]
    end
 
    subgraph "Quoi — Scenario"
        DOM["Domain\nid · modèle · maillage"]
        SCEN["Scenario\nVec<Domain>"]
    end
 
    subgraph "Comment — SolverConfiguration"
        TC["TimeConfiguration\nt_end · Contrôle des pas de calcul"]
        CFG["SolverConfiguration\ntime · solveurs · operations"]
    end
 
    PM -->|RequiresContext| SCEN
    CALC -->|Vec<Box<dyn>>| CFG
    SOL -->|solve| SCEN
    SOL -->|solve| CFG
```
 
Le moteur repose sur 5 composants aux rôles clairement séparés :
 
1. **`ContextVariable`** — vocabulaire commun (clé `Hash+Eq`)
2. **`PhysicalModel`** — déclare les besoins, calcule `du/dt`
3. **`ContextCalculator`** — fournit une variable de contexte
4. **`Scenario`** — valide la cohérence du problème
5. **`SolverConfiguration`** — configure la résolution
 
Le **Solver** orchestre ces cinq composants sans appartenir à aucun d'eux.
 
---
 
## Ordre d'exécution contractuel
 
À chaque pas de temps, l'ordre suivant est imposé. Le déroger produit des résultats silencieusement incorrects :
 
```mermaid
sequenceDiagram
    participant S as Solver
    participant CTX as ComputeContext
    participant BC as Conditions aux limites (J2)
    participant M as PhysicalModel
    participant I as Intégrateur
 
    loop chaque pas dt
        S->>CTX: calculateurs → ordre topologique
        S->>BC: apply(u, ctx)
        S->>M: compute_physics(u, ctx) → du/dt
        S->>I: integrate(du/dt, dt) → u_next
    end
```
 
---
 
## Maillage — INV-1 et hiérarchie de modules
 
```
src/mesh/
├── mod.rs              ← trait Mesh + re-exports publics
├── structured/
│   └── mod.rs          ← UniformGrid1D (J1)
└── unstructured/       ← RÉSERVÉ J7 (FEM)
```
 
Aucune API publique n'expose `dx`, `nx` ou des indices bruts.
Toute référence spatiale passe par le trait `Mesh` ([Interface d'abstraction du maillage](https://github.com/biface/oxiflow/issues/7), [organisation du module de maillage](https://github.com/biface/oxiflow/issues/56)).
 
---
 
## ContextValue — deux axes orthogonaux
 
| Axe | Variant | Actif |
|---|---|---|
| Objet ponctuel rang 0 | `Scalar(f64)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Flag logique | `Boolean(bool)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Objet ponctuel rang 1 | `Vector(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Tenseur ponctuel rang 2 | `Matrix(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Champ nodal scalaire | `ScalarField(DVector)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Champ nodal vectoriel | `VectorField(DMatrix)` | [Core architecture](https://github.com/biface/oxiflow/milestone/12) |
| Tenseur rang 4 | `Tensor4` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
| Champ de tenseurs | `TensorField` | [Finite Element Methods](https://github.com/biface/oxiflow/milestone/19) |
 
Les tenseurs de rang supérieur à 4 ne sont pas dans périmètre des travaux. Cependant, ils peuvent faire l'objet d'un apport en tierce partie des cadres d'exécution.
 
La sémantique de transformation covariante (`D'_ij = J_ik · D_kl · J_jl^T`)
appartient à `DiscreteOperator` (INV-2, J7), pas au conteneur de données.
 
---
 
## Invariants FEM
 
| INV | Garantie | Actif depuis |
|---|---|---|
| INV-1 | Pas de `dx`/`nx` dans l'API publique | v0.1.0 |
| INV-2 | Intégrateurs découplés du schéma spatial | v0.5.0 |
| INV-3 | Couplage inter-domaines uniquement via `CouplingOperator` | v0.3.0 |
| INV-4 | Tous les traits publics sont object-safe | v2.0.0 |
 
---
 
## Index des décisions de design
 
Voir [issues GitHub — type: decision](https://github.com/biface/oxiflow/issues?q=label%3A%22type%3A+decision%22)