<a name="English"></a>
# Vector fields and GPU readiness

🇬🇧 English | [🇫🇷 Français](#French)

Many models carry several unknowns per node: the concentrations of several species in a column, the depth and the discharge of a flow, two reacting chemicals. This page explains how such a state, a `VectorField`, is stored, how each family of integrators handles it, and why the order in which its unknowns are numbered decides the cost of an implicit step. The second part covers the GPU: what a graphics processor needs from the data, the invariants that keep oxiflow's data ready for it, and what the `gpu` feature provides today.

- [The subject: several unknowns per node](#the-subject-several-unknowns-per-node)
- [Mathematical formulation](#mathematical-formulation)
- [How oxiflow organises it](#how-oxiflow-organises-it)
- [How oxiflow solves it](#how-oxiflow-solves-it)
- [GPU readiness](#gpu-readiness)
- [Limits](#limits)
- [Where to go next](#where-to-go-next)

---

## The subject: several unknowns per node

A state with one unknown per node is a vector of $n$ numbers, $n$ being the number of nodes. A state with $d$ unknowns per node, called **components**, is a table of $n$ rows and $d$ columns: row $i$ holds the values at node $i$, column $a$ the values of component $a$ along the mesh. The components may be several species of the same kind (two solutes competing for a stationary phase) or different physical fields (the depth $h$ and the discharge $h \cdot u$ of a shallow flow). The number $d$ has nothing to do with the dimension of the mesh: a 1D model with two species has $d = 2$.

Three questions follow:

1. **Storage.** How the $n \cdot d$ numbers are laid out in memory.
2. **Integration.** How an integrator, written for a list of unknowns, advances a table.
3. **Numbering.** In which order the unknowns are listed when an implicit integrator builds and solves a linear system: the order changes the shape of the matrix, and with it the cost.

---

## Mathematical formulation

### Two ways to number the unknowns

Write $`u_i^{(a)}`$ for component $a$ at node $i$, with $`0 \leq i \leq n - 1`$ and $`0 \leq a \leq d - 1`$. An implicit integrator works on one flat vector of $N = n \cdot d$ unknowns, so each pair $(i, a)$ receives a position $p$ in that vector. Two numberings are natural.

**By component** (blocked): all the values of component 0, then all those of component 1, and so on:

```math
p = a \cdot n + i
```

**By node** (interleaved): the $d$ components of node 0, then those of node 1, and so on:

```math
p = i \cdot d + a
```

### The width of the band

A spatial scheme of half-width $s$ links node $i$ to the nodes $i - s$ to $i + s$; a model that makes its components react with one another links every component of a node to every other component of the same node. The Jacobian matrix, whose entry $(p, q)$ says how unknown $p$ depends on unknown $q$, is then zero beyond a certain distance from its diagonal: it is **banded**. Its half-width $k$ is the largest distance $|p - q|$ between two linked unknowns.

Numbered by node, two linked unknowns are at most $s$ nodes and $d - 1$ components apart, so

```math
k = s \cdot d + (d - 1) = d \cdot (s + 1) - 1
```

Numbered by component, component 0 of node $i$ and component $d - 1$ of the same node are already $(d - 1) \cdot n$ positions apart, so

```math
k = (d - 1) \cdot n + s
```

The cost of solving a banded system by elimination grows like $N \cdot k^2$. With the numbering by node, $k$ does not depend on the number of nodes and the cost grows linearly with the mesh; with the numbering by component, $k$ grows with $n$ and the cost with $n^3$, the cost of a dense matrix. For $n = 1000$, $d = 2$ and a three-point scheme ($s = 1$), the half-width is 3 by node and 1001 by component.

**Why the numbering by node, and the other options.** It keeps the matrix banded whatever $d$, with nothing more than the banded solver already used for scalar fields. Other options exist: the numbering by component with a **block** solver that treats the $d \times d$ coupling between components as blocks, which suits systems whose blocks have different natures (the saddle-point systems of [DT-055](https://github.com/biface/oxiflow/issues/157), at [v0.13.0](https://github.com/biface/oxiflow/milestone/28) [J13]); and **reordering algorithms** such as reverse Cuthill–McKee, which renumber the unknowns of an unstructured mesh to narrow its band, part of the numbering of degrees of freedom for finite elements ([DA-049](https://github.com/biface/oxiflow/issues/150), at [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11]). Reverse Cuthill–McKee is not implemented; it will be added to oxiflow if a development needs it.

---

## How oxiflow organises it

A state is a `ContextValue`. `ScalarField` holds one value per node (a `DVector`), `VectorField` holds $n$ rows and $d$ columns (a `DMatrix`, one row per node, one column per component). Like every `nalgebra` matrix, a `VectorField` is stored **column by column** in memory: the storage order is the numbering by component.

The numbering by node is used only where it matters, inside the implicit integrators: `StateLayout` reads and writes the unknowns of a state in interleaved order directly in the `VectorField`'s storage, without building the flat vector ([#192](https://github.com/biface/oxiflow/issues/192), [#197](https://github.com/biface/oxiflow/issues/197)). Models and calculators never see that order: they only handle `ContextValue` states. The order is a HOW detail of the solver ([INV-8](Architecture#architecture-invariants)).

| Component | How it handles a `VectorField` |
|---|---|
| Forward Euler, RK4, DoPri45, IMEX | linear combinations of whole states: every component is advanced like a scalar field; DoPri45's error norm reads every value, all components weighing the same |
| Backward Euler, Crank–Nicolson, BDF2 | Newton and the finite-difference Jacobians on the interleaved vector; banded Jacobian of half-width $d \cdot (s + 1) - 1$ |
| divergence guard | every component of every node is checked for NaN and infinities |
| context calculators | `FDLaplacianCalculator::with_component`, the `component` argument of `FDGradientCalculator`: one derivative per component |
| boundary conditions | not applied to a `VectorField`: such a domain closes its boundaries at the operator level, through ghost values |
| VTK export | one array per component, `field_0` to `field_{d-1}` |
| multi-domain state | the whole `VectorField` of a domain is stored under one `PhysicalQuantity` key |

---

## How oxiflow solves it

### Giving the band to the implicit integrators

The half-width is the value to give `with_jacobian_bandwidth` (or the `jacobian_bandwidth` field of an `IntegratorSpec`): on the sparse path, which an implicit integrator takes above `sparse_threshold` unknowns (nodes × components, 100 by default), the finite-difference Jacobian is then built from a few grouped columns instead of one column per unknown (see [Solving machinery](Solving-machinery#English)). For the two-species Langmuir model of the reference examples, a first-order upwind gradient ($s = 1$) and $d = 2$ give $k = 2 \cdot (1 + 1) - 1 = 3$:

```rust
let solver = CrankNicolsonSolver::default()
    .with_sparse_solver(Box::new(FaerSparseSolver))
    .with_jacobian_bandwidth(3);       // d·(s + 1) − 1 with d = 2, s = 1
```

A half-width that is too small drops real entries of the Jacobian: Newton then converges slowly or not at all. One that is too large costs time but stays correct. How the banded and dense paths compare is measured in [Dispatch abaques](Dispatch-abaques#jacobian).

### Writing a model on a `VectorField`

A model reads its state with `as_vector_field()`, gets column $a$ for component $a$, and returns a `VectorField` of the same shape. The lahar model (four conserved fields) and the Gray–Scott model (two species) of the reference examples are written this way; see [Physical equations](Physical-equations#English).

---

## GPU readiness

### What a GPU needs

A graphics processor runs the same small program, a **kernel**, on thousands of data at once. It pays off on uniform, data-parallel work, such as a stencil applied at every node or an element loop, and only once the data are on the device, since the transfer between the processor's memory and the GPU's memory has a cost of its own. To run a kernel on a field, the field must be:

- **contiguous**: one block of memory, copied in one transfer;
- **of known size**: the kernel cannot discover the number of nodes or components from raw bytes;
- **free of pointers**: an address in the processor's memory means nothing on the device;
- **of documented layout**: `nalgebra` stores matrices column by column, while WGSL, the shading language of `wgpu`, reads them row by row; whoever writes a kernel must know which one is in the buffer;
- **plain data**: a type whose bytes can be copied as they are (`bytemuck::Pod`).

### The optimisation invariants

These requirements are the five [optimisation invariants](Architecture#optimisation-invariants) INV-GPU-1 to INV-GPU-5 ([DA-026](https://github.com/biface/oxiflow/issues/73)), adopted at v0.3.0, long before any kernel, so that no structure published since would have to change to become transferable. Every decision that adds a numerical container or a dispatch site reviews them ([DQ-047](https://github.com/biface/oxiflow/issues/132), amendment 1). `ScalarField` and `VectorField` satisfy them: their payload is one contiguous block of `f64`, their dimensions are explicit, and their layout is documented.

### The choice of backend

Three families of GPU programming exist: **CUDA**, tied to one manufacturer's hardware; **OpenCL**, portable but in decline; and **WebGPU**, a portable interface over the native ones (Vulkan, Metal, Direct3D 12). oxiflow uses `wgpu`, the Rust implementation of WebGPU, with the Vulkan, Metal and DX12 backends ([DT-045](https://github.com/biface/oxiflow/issues/128)): one code for the three main platforms, no vendor lock-in.

### What the `gpu` feature provides

The `gpu` feature is the opt-in: there is no run-time threshold to switch between processor and GPU, unlike the `parallel` feature. It provides two things, both on the HOW side:

- **`GpuContext::new()`** acquires a high-performance adapter and its device, blocking. If none is found it returns `GpuUnavailable`; it never falls back silently to the processor, the caller chooses its own processor solver in that case.
- **`to_gpu_bytes(&value)`** reinterprets the `f64` payload of a `ContextValue` as bytes ready for a buffer upload, without copying. Only the payload is cast, never the `ContextValue` itself, whose enum tag is not plain data. A `Boolean` value has no numeric payload and is refused with `TypeMismatch`.

No kernel exists yet: this layer is the boundary that future kernels will sit behind. The first GPU dispatch carried by a milestone is that of the block systems of the saddle-point solver ([DT-055](https://github.com/biface/oxiflow/issues/157), [v0.13.0](https://github.com/biface/oxiflow/milestone/28) [J13]).

---

## Limits

- **Components weigh the same.** DoPri45's error norm, Newton's convergence test and the divergence guard treat every component alike. When components have very different scales (a depth near 1 m, a discharge near 10 m²/s), the tolerances should be chosen with the largest scale in mind, or the model written in scaled variables.
- **No boundary conditions on a `VectorField`.** A multi-field domain closes its boundaries through the ghost values of its flux operator ([Boundary conditions](Boundary-conditions#English)).
- **No GPU computation yet.** The `gpu` feature acquires a device and prepares buffers; computation stays on the processor.

## Where to go next

- [Implicit solvers](Implicit-solvers#English) and [Solving machinery](Solving-machinery#English) — the banded path and Newton
- [Physical equations](Physical-equations#English) — the multi-field reference models
- [Multi-domain runs and coupling](Multi-domain-coupling#English) — `PhysicalQuantity` and the multi-domain state
- [Architecture](Architecture#optimisation-invariants) — the optimisation invariants
- [Dispatch abaques](Dispatch-abaques#jacobian) — dense and banded Jacobians compared

---

<a name="French"></a>
# Champs vectoriels et préparation au GPU

[🇬🇧 English](#English) | 🇫🇷 Français

Beaucoup de modèles portent plusieurs inconnues par nœud : les concentrations de plusieurs espèces dans une colonne, la hauteur et le débit d'un écoulement, deux réactifs chimiques. Cette page explique comment un tel état, un `VectorField`, est rangé, comment chaque famille d'intégrateurs le traite, et pourquoi l'ordre dans lequel ses inconnues sont numérotées décide du coût d'un pas implicite. La seconde partie traite du GPU : ce qu'un processeur graphique attend des données, les invariants qui gardent les données d'oxiflow prêtes pour lui, et ce que fournit aujourd'hui la feature `gpu`.

- [Le sujet : plusieurs inconnues par nœud](#le-sujet--plusieurs-inconnues-par-nœud)
- [Formulation mathématique](#formulation-mathématique)
- [Comment oxiflow l'organise](#comment-oxiflow-lorganise)
- [Comment oxiflow le résout](#comment-oxiflow-le-résout)
- [Préparation au GPU](#préparation-au-gpu)
- [Limites](#limites)
- [Pour aller plus loin](#pour-aller-plus-loin)

---

## Le sujet : plusieurs inconnues par nœud

Un état à une inconnue par nœud est un vecteur de $n$ nombres, $n$ étant le nombre de nœuds. Un état à $d$ inconnues par nœud, appelées **composantes**, est un tableau de $n$ lignes et $d$ colonnes : la ligne $i$ contient les valeurs au nœud $i$, la colonne $a$ les valeurs de la composante $a$ le long du maillage. Les composantes peuvent être plusieurs espèces de même nature (deux solutés en compétition pour une phase stationnaire) ou des champs physiques différents (la hauteur $h$ et le débit $h \cdot u$ d'un écoulement peu profond). Le nombre $d$ n'a rien à voir avec la dimension du maillage : un modèle 1D à deux espèces a $d = 2$.

Trois questions en découlent :

1. **Rangement.** Comment les $n \cdot d$ nombres sont disposés en mémoire.
2. **Intégration.** Comment un intégrateur, écrit pour une liste d'inconnues, fait avancer un tableau.
3. **Numérotation.** Dans quel ordre les inconnues sont listées quand un intégrateur implicite construit et résout un système linéaire : l'ordre change la forme de la matrice, et avec elle le coût.

---

## Formulation mathématique

### Deux façons de numéroter les inconnues

Notons $`u_i^{(a)}`$ la composante $a$ au nœud $i$, avec $`0 \leq i \leq n - 1`$ et $`0 \leq a \leq d - 1`$. Un intégrateur implicite travaille sur un seul vecteur plat de $N = n \cdot d$ inconnues : chaque couple $(i, a)$ reçoit donc une position $p$ dans ce vecteur. Deux numérotations sont naturelles.

**Par composante** (en blocs) : toutes les valeurs de la composante 0, puis toutes celles de la composante 1, et ainsi de suite :

```math
p = a \cdot n + i
```

**Par nœud** (entrelacée) : les $d$ composantes du nœud 0, puis celles du nœud 1, et ainsi de suite :

```math
p = i \cdot d + a
```

### La largeur de la bande

Un schéma spatial de demi-largeur $s$ relie le nœud $i$ aux nœuds $i - s$ à $i + s$ ; un modèle qui fait réagir ses composantes entre elles relie chaque composante d'un nœud à toutes les autres composantes du même nœud. La matrice jacobienne, dont le terme $(p, q)$ dit comment l'inconnue $p$ dépend de l'inconnue $q$, est alors nulle au-delà d'une certaine distance de sa diagonale : elle est **en bande**. Sa demi-largeur $k$ est la plus grande distance $|p - q|$ entre deux inconnues reliées.

Numérotées par nœud, deux inconnues reliées sont au plus à $s$ nœuds et $d - 1$ composantes l'une de l'autre, donc

```math
k = s \cdot d + (d - 1) = d \cdot (s + 1) - 1
```

Numérotées par composante, la composante 0 du nœud $i$ et la composante $d - 1$ du même nœud sont déjà à $(d - 1) \cdot n$ positions l'une de l'autre, donc

```math
k = (d - 1) \cdot n + s
```

Le coût de la résolution d'un système en bande par élimination croît comme $N \cdot k^2$. Avec la numérotation par nœud, $k$ ne dépend pas du nombre de nœuds et le coût croît linéairement avec le maillage ; avec la numérotation par composante, $k$ croît avec $n$ et le coût avec $n^3$, celui d'une matrice pleine. Pour $n = 1000$, $d = 2$ et un schéma à trois points ($s = 1$), la demi-largeur vaut 3 par nœud et 1001 par composante.

**Pourquoi la numérotation par nœud, et les autres options.** Elle garde la matrice en bande quel que soit $d$, avec rien de plus que le solveur en bande déjà utilisé pour les champs scalaires. D'autres options existent : la numérotation par composante avec un solveur **par blocs** qui traite le couplage $d \times d$ entre composantes comme des blocs, adapté aux systèmes dont les blocs sont de natures différentes (les systèmes de point-selle de [DT-055](https://github.com/biface/oxiflow/issues/157), à [v0.13.0](https://github.com/biface/oxiflow/milestone/28) [J13]) ; et les **algorithmes de renumérotation** comme Cuthill–McKee inverse, qui renumérotent les inconnues d'un maillage non structuré pour resserrer sa bande, partie de la numérotation des degrés de liberté des éléments finis ([DA-049](https://github.com/biface/oxiflow/issues/150), à [v0.11.0](https://github.com/biface/oxiflow/milestone/26) [J11]). Cuthill–McKee inverse n'est pas implémenté ; il sera ajouté à oxiflow si un développement en a besoin.

---

## Comment oxiflow l'organise

Un état est une `ContextValue`. `ScalarField` contient une valeur par nœud (un `DVector`), `VectorField` contient $n$ lignes et $d$ colonnes (une `DMatrix`, une ligne par nœud, une colonne par composante). Comme toute matrice `nalgebra`, un `VectorField` est rangé en mémoire **colonne par colonne** : l'ordre de rangement est la numérotation par composante.

La numérotation par nœud n'est utilisée que là où elle compte, dans les intégrateurs implicites : `StateLayout` lit et écrit les inconnues d'un état dans l'ordre entrelacé directement dans le stockage du `VectorField`, sans construire le vecteur plat ([#192](https://github.com/biface/oxiflow/issues/192), [#197](https://github.com/biface/oxiflow/issues/197)). Les modèles et les calculateurs ne voient jamais cet ordre : ils ne manipulent que des états `ContextValue`. L'ordre est un détail HOW du solveur ([INV-8](Architecture#invariants-architecture)).

| Composant | Comment il traite un `VectorField` |
|---|---|
| Euler explicite, RK4, DoPri45, IMEX | combinaisons linéaires d'états entiers : chaque composante avance comme un champ scalaire ; la norme d'erreur de DoPri45 lit toutes les valeurs, toutes les composantes pesant autant |
| Euler implicite, Crank–Nicolson, BDF2 | Newton et jacobiens par différences finies sur le vecteur entrelacé ; jacobien en bande de demi-largeur $d \cdot (s + 1) - 1$ |
| garde de divergence | chaque composante de chaque nœud est contrôlée contre les NaN et les infinis |
| calculateurs de contexte | `FDLaplacianCalculator::with_component`, l'argument `component` de `FDGradientCalculator` : une dérivée par composante |
| conditions aux limites | non appliquées à un `VectorField` : un tel domaine ferme ses bords au niveau de l'opérateur, par des valeurs fantômes |
| export VTK | un tableau par composante, de `field_0` à `field_{d-1}` |
| état multi-domaines | tout le `VectorField` d'un domaine est rangé sous une seule clé `PhysicalQuantity` |

---

## Comment oxiflow le résout

### Donner la bande aux intégrateurs implicites

La demi-largeur est la valeur à donner à `with_jacobian_bandwidth` (ou au champ `jacobian_bandwidth` d'une `IntegratorSpec`) : sur le chemin creux, qu'un intégrateur implicite prend au-delà de `sparse_threshold` inconnues (nœuds × composantes, 100 par défaut), le jacobien par différences finies se construit alors à partir de quelques colonnes groupées au lieu d'une colonne par inconnue (voir [Machinerie de résolution](Solving-machinery#French)). Pour le modèle de Langmuir à deux espèces des exemples de référence, un gradient décentré amont d'ordre un ($s = 1$) et $d = 2$ donnent $k = 2 \cdot (1 + 1) - 1 = 3$ :

```rust
let solver = CrankNicolsonSolver::default()
    .with_sparse_solver(Box::new(FaerSparseSolver))
    .with_jacobian_bandwidth(3);       // d·(s + 1) − 1 avec d = 2, s = 1
```

Une demi-largeur trop petite fait perdre de vrais termes du jacobien : Newton converge alors lentement, ou pas du tout. Une demi-largeur trop grande coûte du temps mais reste juste. La comparaison des chemins en bande et dense est mesurée dans les [Abaques de dispatch](Dispatch-abaques#jacobian-1).

### Écrire un modèle sur un `VectorField`

Un modèle lit son état par `as_vector_field()`, prend la colonne $a$ pour la composante $a$, et renvoie un `VectorField` de même forme. Le modèle du lahar (quatre champs conservés) et celui de Gray–Scott (deux espèces) des exemples de référence sont écrits ainsi ; voir [Domaines physiques et équations](Physical-equations#French).

---

## Préparation au GPU

### Ce dont un GPU a besoin

Un processeur graphique exécute le même petit programme, un **noyau** (kernel), sur des milliers de données à la fois. Il est rentable sur un travail uniforme et parallèle par données, comme un stencil appliqué à chaque nœud ou une boucle sur les éléments, et seulement une fois les données sur le périphérique, car le transfert entre la mémoire du processeur et celle du GPU a son propre coût. Pour qu'un noyau s'exécute sur un champ, le champ doit être :

- **contigu** : un seul bloc de mémoire, copié en un transfert ;
- **de taille connue** : le noyau ne peut pas déduire le nombre de nœuds ou de composantes d'octets bruts ;
- **sans pointeurs** : une adresse dans la mémoire du processeur ne veut rien dire sur le périphérique ;
- **de rangement documenté** : `nalgebra` range les matrices colonne par colonne, alors que WGSL, le langage de shaders de `wgpu`, les lit ligne par ligne ; qui écrit un noyau doit savoir lequel est dans le tampon ;
- **de données simples** : un type dont les octets se copient tels quels (`bytemuck::Pod`).

### Les invariants d'optimisation

Ces exigences sont les cinq [invariants d'optimisation](Architecture#invariants-optimisation) INV-GPU-1 à INV-GPU-5 ([DA-026](https://github.com/biface/oxiflow/issues/73)), adoptés à v0.3.0, bien avant tout noyau, pour qu'aucune structure publiée depuis n'ait à changer pour devenir transférable. Chaque décision qui ajoute un conteneur numérique ou un site de dispatch les passe en revue ([DQ-047](https://github.com/biface/oxiflow/issues/132), amendement 1). `ScalarField` et `VectorField` les respectent : leur contenu est un seul bloc contigu de `f64`, leurs dimensions sont explicites, et leur rangement est documenté.

### Le choix du backend

Trois familles de programmation GPU existent : **CUDA**, liée au matériel d'un constructeur ; **OpenCL**, portable mais en déclin ; et **WebGPU**, une interface portable au-dessus des interfaces natives (Vulkan, Metal, Direct3D 12). oxiflow utilise `wgpu`, l'implémentation Rust de WebGPU, avec les backends Vulkan, Metal et DX12 ([DT-045](https://github.com/biface/oxiflow/issues/128)) : un seul code pour les trois grandes plateformes, sans dépendance à un constructeur.

### Ce que fournit la feature `gpu`

La feature `gpu` est le choix explicite : contrairement à la feature `parallel`, il n'y a pas de seuil à l'exécution pour basculer entre processeur et GPU. Elle fournit deux choses, toutes deux côté HOW :

- **`GpuContext::new()`** acquiert un adaptateur haute performance et son périphérique, de façon bloquante. S'il n'en trouve pas, il renvoie `GpuUnavailable` ; il ne se replie jamais en silence sur le processeur, l'appelant choisit alors son propre solveur sur processeur.
- **`to_gpu_bytes(&value)`** réinterprète le contenu `f64` d'une `ContextValue` en octets prêts pour un transfert vers un tampon, sans copie. Seul le contenu est converti, jamais la `ContextValue` elle-même, dont l'étiquette d'énumération n'est pas une donnée simple. Une valeur `Boolean` n'a pas de contenu numérique et est refusée par `TypeMismatch`.

Aucun noyau n'existe encore : cette couche est la frontière derrière laquelle viendront les noyaux. Le premier dispatch GPU porté par un jalon est celui des systèmes par blocs du solveur de point-selle ([DT-055](https://github.com/biface/oxiflow/issues/157), [v0.13.0](https://github.com/biface/oxiflow/milestone/28) [J13]).

---

## Limites

- **Les composantes pèsent autant.** La norme d'erreur de DoPri45, le test de convergence de Newton et la garde de divergence traitent toutes les composantes de la même façon. Quand les composantes ont des échelles très différentes (une hauteur proche de 1 m, un débit proche de 10 m²/s), les tolérances se choisissent en pensant à la plus grande échelle, ou le modèle s'écrit en variables adimensionnées.
- **Pas de conditions aux limites sur un `VectorField`.** Un domaine à plusieurs champs ferme ses bords par les valeurs fantômes de son opérateur de flux ([Conditions aux limites](Boundary-conditions#French)).
- **Pas encore de calcul sur GPU.** La feature `gpu` acquiert un périphérique et prépare des tampons ; le calcul reste sur le processeur.

## Pour aller plus loin

- [Solveurs implicites](Implicit-solvers#French) et [Machinerie de résolution](Solving-machinery#French) — le chemin en bande et Newton
- [Domaines physiques et équations](Physical-equations#French) — les modèles de référence à plusieurs champs
- [Calculs multi-domaines et couplage](Multi-domain-coupling#French) — `PhysicalQuantity` et l'état multi-domaines
- [Architecture](Architecture#invariants-optimisation) — les invariants d'optimisation
- [Abaques de dispatch](Dispatch-abaques#jacobian-1) — jacobiens dense et en bande comparés
