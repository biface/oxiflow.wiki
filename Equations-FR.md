# Domaines physiques et équations
 
[🇬🇧 English](Equations-EN) | 🇫🇷 Français
 
---
 
## Forme canonique
 
Tout problème traité par oxiflow s'écrit :
 
$$\frac{\partial u}{\partial t} + \nabla \cdot F(u, \nabla u) = S(u, \mathbf{x}, t)$$
 
où :
- $u(\mathbf{x}, t)$ — champ primaire (concentration, température, vitesse…)
- $F$ — tenseur de flux (advectif, diffusif, dispersif)
- $S$ — terme source ou de réaction
 
Dans chaque cas, $u$ change de sens physique, mais la structure numérique est identique :
- un champ discrétisé sur un maillage,
- un flux calculé aux interfaces,
- une intégration temporelle.

Les sujets ci-dessous sont des exemples explictes de la formulation physique de ce type d'équation.

---
 
## Transport chromatographique

Note : C'est le _scénario de validation du modèle_ qui a déjà été étudié dans [chomatography](https://github.com/biface/chromatography/). Le modèle est renforcé, notamment sur la question du maillage et du contexte de calul.
 
Un soluté migrant dans une colonne à garnissage sous vitesse d'écoulement $v$ :
 
$$\frac{\partial c}{\partial t} + v\frac{\partial c}{\partial z} = D_{ax}\frac{\partial^2 c}{\partial z^2} - F_{\text{ads}}(c)$$
 
| Terme | Abstraction oxiflow |
|---|---|
| $u = c(z,t)$ | `ContextValue::ScalarField` — profil de concentration |
| $D_{ax}$ | `ContextVariable::External { name: "D_ax" }` |
| $F_{\text{ads}}(c)$ | terme d'adsorption (Langmuir, SMA, Thomas) |
| Conditions aux limites | Danckwerts (Robin entrée + Neumann sortie) ou Dirichlet simplifié |
 
Nombre de Péclet : $\text{Pe} = v \cdot L / D_{ax}$.
Pour $\text{Pe} > 50$, les conditions simplifiées sont acceptables.
 
---
 
## Transfert thermique transitoire
 
Diffusion de chaleur dans un solide ou fluide :
 
$$\rho C_p \frac{\partial T}{\partial t} = \nabla \cdot (\lambda \nabla T) + Q(\mathbf{x}, t)$$
 
Conditions aux limites : Dirichlet (température imposée), Neumann (flux imposé), Robin ($$h(T - T_\infty)$$).
 
---
 
## Systèmes réaction-diffusion
 
Deux espèces couplées avec cinétique locale (motifs de Turing, Gray-Scott, FitzHugh-Nagumo) :
 
$$\frac{\partial u}{\partial t} = D_u \nabla^2 u + f(u, v), \qquad \frac{\partial v}{\partial t} = D_v \nabla^2 v + g(u, v)$$
 
État multi-composant : `ContextValue::VectorField` ($n_{\text{nœuds}} \times n_{\text{espèces}}$).
Support complet au jalon [v0.3.0](https://github.com/biface/oxiflow/milestone/14) avec `PhysicalQuantity` indexé.
 
---
 
## Écoulement en milieu poreux — Darcy / Richards
 
Écoulement saturé ou non saturé sous gradient de pression :
 
$$\frac{\partial \theta}{\partial t} = \nabla \cdot \bigl(K(\theta)\,\nabla\psi\bigr)$$
 
La conductivité non linéaire $K(\theta)$ est une variable de contexte mise à jour à chaque pas.
 
---
 
## Écoulement à surface libre — Saint-Venant
 
Équations de Saint-Venant en profondeur moyenne :
 
$$\frac{\partial h}{\partial t} + \nabla \cdot (h\mathbf{v}) = 0$$
 
$$\frac{\partial (h\mathbf{v})}{\partial t} + \nabla \cdot (h\mathbf{v} \otimes \mathbf{v}) + g h \nabla \eta = \frac{1}{\rho}\,\boldsymbol{\tau}_b$$
 
Critère de sortie au jalon [v0.3.0](https://github.com/biface/oxiflow/milestone/14) : proto lahar–lac sur grilles structurées couplées.
 
---
 
## Transport électrochimique — Nernst-Planck
 
Migration et diffusion d'espèces ioniques dans un électrolyte :
 
$$\frac{\partial c_i}{\partial t} = \nabla \cdot \!\left(D_i \nabla c_i + \frac{z_i D_i}{RT}\,c_i \nabla \varphi\right) + R_i(\mathbf{c})$$
 
---
 
## Diffusion magnétique résistive
 
Champ électromagnétique basse fréquence dans un milieu conducteur :
 
$$\frac{\partial B}{\partial t} = \frac{1}{\mu\sigma}\,\nabla^2 B$$
 
Nécessite la FEM sur maillage non structuré pour les géométries réalistes — prévu au jalon [2.0.0](https://github.com/biface/oxiflow/milestone/19) _Méthode des éléments finis_.
 
---
 
## Dynamique structurale — systèmes du second ordre
 
Vibrations et propagation d'ondes, ramenées à la forme premier ordre :
 
$$\frac{\partial^2 u}{\partial t^2} + C(\mathbf{x})\frac{\partial u}{\partial t} + Ku = F(\mathbf{x}, t)$$
 
En introduisant $v = \partial u/\partial t$ :
 
$$\frac{\partial u}{\partial t} = v, \qquad \frac{\partial v}{\partial t} = F - Cv - Ku$$
 
Intégrateurs Newmark $\beta$ et HHT $\alpha$ prévus au jalon [v0.4.0](https://github.com/biface/oxiflow/milestone/15).
 
---
 
## Stabilité numérique — condition CFL
 
Pour les intégrateurs explicites (Euler, RK4), la stabilité exige :
 
$$\text{CFL} = \frac{v\,\Delta t}{\Delta x} \leq 1$$
 
`Mesh::characteristic_length()` fournit $\Delta x$.
`TimeConfiguration::save_every` limite la taille de `SimulationResult` sur les longues simulations.