<a name="English"></a>
# Reference examples

🇬🇧 English | [🇫🇷 Français](#French)

oxiflow ships seven **reference examples**, one per physical domain it targets today. Each one solves a problem whose answer is known independently, by an exact solution, a series, a linear theory or the jump conditions of a conservation law, and compares the computed result with it. Each example exits with an error if a check exceeds its tolerance, so running it is a test of the crate on a real problem, not only a demonstration.

Run any of them with `cargo run --example <name>`. Every number quoted on the example pages, the parameters of the models as well as the results, comes from these examples as they are coded in oxiflow.

| Example | Domain | Checked against | Integrator | Page |
|---|---|---|---|---|
| `competitive_frontal_analysis` | chromatographic transport | equilibrium theory: front times, roll-up plateau; mass balance | RK4 | [Competitive frontal analysis](Example-competitive-frontal-analysis#English) |
| `heat_transfer_1d` | heat transfer | Fourier series; exact steady logarithmic profile | Crank–Nicolson, BDF2, Backward Euler | [Heat transfer in a bar](Example-heat-transfer-1d#English) |
| `gray_scott_1d` | reaction–diffusion | growth rates of the linearised discrete equations; pulse counts; symmetry | RK4 | [Gray–Scott reaction–diffusion](Example-gray-scott-1d#English) |
| `burgers_boundary_layer` | viscous Burgers equation | exact steady boundary layer and its 99 % thickness | RK4 | [Burgers boundary layer](Example-burgers-boundary-layer#English) |
| `consolidation_1d` | flow in porous media | Terzaghi's series: isochrones and degree of consolidation | BDF2 | [Terzaghi consolidation](Example-consolidation-1d#English) |
| `magnetic_diffusion_1d` | magnetic diffusion | erfc half-space solution; scaling of the penetration depth | BDF2 | [Magnetic diffusion](Example-magnetic-diffusion-1d#English) |
| `lahar_lake_wave` | free-surface flow, two coupled domains | lake at rest before arrival; exact exchange across the lip; Rankine–Hugoniot conditions | Forward Euler | [Lahar into a lake](Example-lahar-lake-wave#English) |

**What they cover together.** Explicit and implicit integrators, including both A-stable and L-stable ones; finite-difference calculators and conservative finite-volume schemes; `Dirichlet` conditions and closures written by the model; scalar and vector states; coefficient fields; one domain and two coupled domains under `MultiDomainOrchestrator`.

**How each page is organised.** The same four parts, so that the pages can be read side by side:

1. **The physical problem**: the phenomenon, the equations with every symbol explained, the exact solution and a diagram drawn from it;
2. **The numerical problem**: how space and time are discretised, and why those choices;
3. **Organisation with oxiflow**: the model, mesh, conditions, calculators, configuration and solver, as the example builds them, with a diagram of the flow;
4. **Result and comparison with the exact solution**: the measured errors, their tolerances, and where the errors come from.

The physical background of each domain is on [Physical domains and equations](Physical-equations#English).

---

<a name="French"></a>
# Exemples de référence

[🇬🇧 English](#English) | 🇫🇷 Français

oxiflow fournit sept **exemples de référence**, un par domaine physique qu'il vise aujourd'hui. Chacun résout un problème dont la réponse est connue indépendamment, par une solution exacte, une série, une théorie linéaire ou les conditions de saut d'une loi de conservation, et compare le résultat calculé à cette réponse. Chaque exemple se termine en erreur si une vérification dépasse sa tolérance : l'exécuter est donc un test du crate sur un vrai problème, pas seulement une démonstration.

Chacun se lance par `cargo run --example <nom>`. Toutes les valeurs chiffrées citées dans les pages d'exemples, paramètres des modèles comme résultats, viennent de ces exemples tels qu'ils sont codés dans oxiflow.

| Exemple | Domaine | Comparé à | Intégrateur | Page |
|---|---|---|---|---|
| `competitive_frontal_analysis` | transport chromatographique | théorie de l'équilibre : temps des fronts, plateau du roll-up ; bilan de masse | RK4 | [Analyse frontale compétitive](Example-competitive-frontal-analysis#French) |
| `heat_transfer_1d` | transfert thermique | série de Fourier ; profil stationnaire logarithmique exact | Crank–Nicolson, BDF2, Euler implicite | [Transfert thermique dans une barre](Example-heat-transfer-1d#French) |
| `gray_scott_1d` | réaction–diffusion | taux de croissance des équations discrètes linéarisées ; nombres d'impulsions ; symétrie | RK4 | [Réaction–diffusion de Gray–Scott](Example-gray-scott-1d#French) |
| `burgers_boundary_layer` | équation de Burgers visqueuse | couche limite stationnaire exacte et son épaisseur à 99 % | RK4 | [Couche limite de Burgers](Example-burgers-boundary-layer#French) |
| `consolidation_1d` | écoulement en milieu poreux | série de Terzaghi : isochrones et degré de consolidation | BDF2 | [Consolidation de Terzaghi](Example-consolidation-1d#French) |
| `magnetic_diffusion_1d` | diffusion magnétique | solution du demi-espace en erfc ; loi d'échelle de la profondeur de pénétration | BDF2 | [Diffusion magnétique](Example-magnetic-diffusion-1d#French) |
| `lahar_lake_wave` | écoulement à surface libre, deux domaines couplés | lac au repos avant l'arrivée ; échange exact à la lèvre ; conditions de Rankine–Hugoniot | Euler explicite | [Lahar dans un lac](Example-lahar-lake-wave#French) |

**Ce qu'ils couvrent ensemble.** Des intégrateurs explicites et implicites, A-stables comme L-stables ; des calculateurs de différences finies et des schémas de volumes finis conservatifs ; des conditions `Dirichlet` et des fermetures écrites par le modèle ; des états scalaires et vectoriels ; des champs de coefficients ; un domaine seul et deux domaines couplés sous `MultiDomainOrchestrator`.

**Comment chaque page est organisée.** Les mêmes quatre parties, pour que les pages se lisent côte à côte :

1. **Le problème physique** : le phénomène, les équations avec chaque symbole expliqué, la solution exacte et un schéma tracé à partir d'elle ;
2. **Le problème numérique** : comment l'espace et le temps sont discrétisés, et pourquoi ces choix ;
3. **Organisation avec oxiflow** : le modèle, le maillage, les conditions, les calculateurs, la configuration et le solveur, tels que l'exemple les construit, avec un schéma du déroulement ;
4. **Résultat et comparaison avec la solution exacte** : les écarts mesurés, leurs tolérances, et l'origine des écarts.

Le contexte physique de chaque domaine se trouve dans [Domaines physiques et équations](Physical-equations#French).
