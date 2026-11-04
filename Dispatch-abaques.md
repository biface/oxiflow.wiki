<a name="English"></a>
# Dispatch abaques

🇬🇧 English | [🇫🇷 Français](#French)

With the `parallel` feature, oxiflow hands some loops to the Rayon thread pool once their size reaches a threshold: the finite-difference calculators, `CoefficientField`, the Jacobian assembly of the implicit solvers, the domains of `MultiDomainOrchestrator`, and the per-node loops of the models used by the reference examples. Each threshold belongs to its instance and can be changed at run time ([DA-048](https://github.com/biface/oxiflow/issues/140)). The defaults are starting points: the right value depends on the cost of one item, on what runs around the loop in a time step, and on the machine.

This page gathers the charts and tables of one reference run of the `oxiflow_parallel` benchmarks, measured for v0.10.0 ([#214](https://github.com/biface/oxiflow/issues/214)). They help you decide where to switch a site to parallel on your own workload; they do not decide for you. The rustdoc of `solver::parallel` (section *Sizing a threshold*) and of each threshold gives the short version.

## Documents

- [Reading an abaque](#reading)
- [Reference run](#reference-run)
- [Per call: one chart for every loop](#per-call)
- [Finite-difference calculators](#fd-calculators)
- [`CoefficientField`](#coefficient-field)
- [Jacobian assembly of the implicit solvers](#jacobian)
- [Models of the reference examples](#reference-models)
- [`MultiDomainOrchestrator`](#orchestrator)
- [Limits](#limits)
- [Regenerating the abaques](#regenerating)

---

<a name="reading"></a>
## Reading an abaque

Every case is timed twice in the same run, with its threshold forced to `usize::MAX` (sequential) and to `1` (parallel). An abaque plots the ratio of the two times:

- below 1, parallel is faster; above 1, it is slower; the black line marks 1;
- both axes are logarithmic, so a ratio of 0.5 (twice as fast) sits as far from the line as a ratio of 2 (twice as slow);
- in the tables, a ratio marked `~` has overlapping confidence intervals: the run does not separate the two times.

The abscissa of a site's own chart is its size (nodes, unknowns or columns, as named in the section). A size alone, however, says nothing without the cost of one item: 10,000 nodes of a stencil and 10,000 Langmuir rows are not the same amount of work. The [per-call chart](#per-call) therefore puts the sequential time of one call of the dispatched loop on the abscissa. That time is the number of items times the cost of one item, so it compares loops of different models on one scale.

To size a threshold on your workload:

1. time one call of the loop, sequentially, at the size you run;
2. read the per-call chart at that time, then the chart of the site, if it is listed here;
3. set the threshold on the instance (`with_parallel_threshold` at construction, `set_parallel_threshold` afterwards), then check the effect on a full run.

The last step matters. Inside a time step, a dispatch sits between sequential phases and costs more than in a benchmark loop that calls it back to back. Under `MultiDomainOrchestrator`, the dispatch inside each domain also competes with the dispatch across domains (see [below](#orchestrator)).

<a name="reference-run"></a>
## Reference run

| Condition | Value |
|---|---|
| Host | Intel Core i5-1335U: two performance and eight efficiency cores, 12 Rayon threads |
| Launch | from a terminal, on an otherwise idle host |
| Profile | `release` |
| Toolchain | Rust 1.97.1 |
| Command | `cargo bench --bench oxiflow_parallel --all-features` |
| Cases | 372, of which 368 take a numeric size; the four `*_full_run` benchmarks have none and are not charted |
| Times | Criterion's mean estimates |

Runs launched from an IDE are not used as references: the IDE can restrict the process.

Two defaults moved after this run, on its evidence: `CoefficientField` and the lahar flux, both from 10,000 to 100,000 nodes. The site diagnostics force their thresholds, so they do not depend on the defaults. In the orchestrator cases, neither site dispatches at either value: no grid of those scenarios reaches 10,000 nodes, and no scenario uses `CoefficientField`. The `inner_default` mode below therefore still describes the current defaults.

The lahar flux was measured again after [#228](https://github.com/biface/oxiflow/issues/228), on the same host and from a terminal: see [Lahar flux](#lahar-flux).

<a name="per-call"></a>
## Per call: one chart for every loop

![Parallel / sequential time against the sequential time of one call](per_call.svg)

Read against the sequential time of one call, the loops split in two families:

- **loops limited by arithmetic** cross early. Parallel loses while one call lasts 10 to 30 µs sequentially, and wins from about 100 µs (Langmuir rows, lahar source, the layered coefficient, the raw Rayon closure) to about 300 µs (the graded coefficient, the finite-difference gradient and Laplacian together). In item counts: about 10³ items at 100 ns each, or 10⁵ items at 3 ns each;
- **loops limited by memory bandwidth** cross much later: between 0.4 and 4 ms of sequential work for the lahar flux, around 30 ms for the finite-difference Laplacian alone, whose gain then stays under 5 %.

The two Jacobian diagnostics are left out of this chart: what they time is a whole Backward Euler step, not one call of the dispatched loop.

<a name="fd-calculators"></a>
## Finite-difference calculators

`FDLaplacianCalculator` and `FDGradientCalculator` share the default of `operators::fd`, **49,999 nodes**.

### Laplacian alone

`diffusion_1d_laplacian_dispatch` times one `compute` call of the Laplacian calculator.

![Laplacian calculator](diffusion_1d_laplacian_dispatch.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 1,000 | 670 ns | 19.5 µs | 29.11 |
| 10,000 | 6.54 µs | 34.5 µs | 5.28 |
| 100,000 | 68.2 µs | 118 µs | 1.72 |
| 1,000,000 | 908 µs | 1 ms | 1.10 |
| 3,000,000 | 3.6 ms | 3.78 ms | 1.05 |
| 10,000,000 | 31.6 ms | 31.7 ms | \~1.00 |
| 30,000,000 | 94.9 ms | 92 ms | 0.97 |
| 100,000,000 | 315 ms | 302 ms | 0.96 |

A stencil loop reads and writes more memory than it computes. Parallel is still 1.72 times slower at 10⁵ nodes, breaks even around 10⁷ and gains under 5 % at 3·10⁷ and 10⁸.

### Gradient and Laplacian together

`viscous_burgers_combined_dispatch` times a gradient call and a Laplacian call, both forced the same way, as the viscous Burgers model makes them.

![Gradient and Laplacian calculators](viscous_burgers_combined_dispatch.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 1,000 | 2.94 µs | 38.5 µs | 13.10 |
| 10,000 | 29.4 µs | 66 µs | 2.25 |
| 100,000 | 305 µs | 195 µs | 0.64 |
| 1,000,000 | 3.97 ms | 1.99 ms | 0.50 |

At 10⁵ nodes, the pair runs in 0.64 of its sequential time where the Laplacian alone loses. The pair costs about 4.5 times the Laplacian's sequential time at the same size (305 µs against 68 µs), which puts it among the arithmetic loops of the per-call chart. The default lies between the last size where the pair loses (10⁴) and the first where it wins (10⁵); for a Laplacian alone, it is far too low.

### Raw Rayon dispatch

`raw_rayon_dispatch_diagnostic` dispatches a bare closure of about 12 ns per element, with no calculator around it.

![Raw Rayon dispatch](raw_rayon_dispatch_diagnostic.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 1,000 | 11.2 µs | 21.6 µs | 1.93 |
| 10,000 | 119 µs | 50.2 µs | 0.42 |
| 100,000 | 1.2 ms | 257 µs | 0.21 |
| 1,000,000 | 12.1 ms | 2.48 ms | 0.21 |

It crosses at about 100 µs of sequential work, as the other arithmetic loops do. It shows what the pool costs on the host, not a threshold to use.

<a name="coefficient-field"></a>
## `CoefficientField`

Default: **100,000 nodes** (10,000 before this run). `heat_transfer_1d_coefficient_dispatch` times the call the solver makes at every derivative evaluation on a c(x, t) field: every node is evaluated, since each iteration runs at a new time. Two conductivity profiles bracket the cost of a closed-form function: `graded`, one multiply-add per node (the profile of the `heat_transfer_1d` example), and `layered`, one `tanh` per node.

![CoefficientField](heat_transfer_1d_coefficient_dispatch.svg)

| Variant | Size | Sequential | Parallel | Parallel / sequential |
|---|---:|---:|---:|---:|
| `graded` | 1,000 | 3.1 µs | 40 µs | 12.90 |
| `graded` | 10,000 | 30.5 µs | 71.7 µs | 2.36 |
| `graded` | 100,000 | 310 µs | 245 µs | 0.79 |
| `graded` | 1,000,000 | 3.57 ms | 2.18 ms | 0.61 |
| `graded` | 3,000,000 | 11.3 ms | 8.63 ms | 0.77 |
| `graded` | 10,000,000 | 55.8 ms | 42.3 ms | 0.76 |
| `layered` | 1,000 | 9.53 µs | 40.7 µs | 4.27 |
| `layered` | 10,000 | 94.4 µs | 83.6 µs | 0.89 |
| `layered` | 100,000 | 945 µs | 343 µs | 0.36 |
| `layered` | 1,000,000 | 9.91 ms | 3.25 ms | 0.33 |
| `layered` | 3,000,000 | 30 ms | 10.1 ms | 0.33 |
| `layered` | 10,000,000 | 119 ms | 49.5 ms | 0.41 |

With the cheapest function, parallel is 2.36 times slower at 10⁴ nodes and wins from 10⁵ (0.79). The costlier function already wins at 10⁴ (0.89) and reaches a third of the sequential time from 10⁵. The default follows the cheapest function; with a costlier one, measure it.

<a name="jacobian"></a>
## Jacobian assembly of the implicit solvers

Default: **256 unknowns**, shared by Backward Euler, Crank–Nicolson and BDF2 (second-order backward differentiation formula), which share the assembly ([DT-069](https://github.com/biface/oxiflow/issues/198), [#199](https://github.com/biface/oxiflow/issues/199)). The dispatched tasks are the columns of the Jacobian on the dense path, and its colours on the banded path (`sparse` feature): 2b + 1 colours for a half-bandwidth b. Each task is a full derivative evaluation, so the crossover depends on the model far more than on the number of unknowns.

What is timed is one full Backward Euler step: the threshold changes only the assembly, so the difference between the two times is the assembly's, while the linear solve is the same in both. Sizes are nodes; the Langmuir column has two species, hence twice as many unknowns.

### Diffusion (one field, three colours)

![Jacobian assembly, 1D diffusion](diffusion_1d_implicit_jacobian_dispatch.svg)

| Variant | Size | Sequential | Parallel | Parallel / sequential |
|---|---:|---:|---:|---:|
| `banded` | 1,000 | 226 µs | 375 µs | 1.66 |
| `banded` | 10,000 | 2.26 ms | 2.65 ms | 1.18 |
| `banded` | 100,000 | 26.8 ms | 30.5 ms | 1.14 |
| `dense` | 64 | 41.2 µs | 74.8 µs | 1.81 |
| `dense` | 128 | 216 µs | 288 µs | 1.33 |
| `dense` | 256 | 1.4 ms | 1.55 ms | 1.11 |
| `dense` | 512 | 10.9 ms | 11.6 ms | 1.06 |

### Langmuir column (two species, seven colours)

![Jacobian assembly, Langmuir column](langmuir_multi_implicit_jacobian_dispatch.svg)

| Variant | Size | Sequential | Parallel | Parallel / sequential |
|---|---:|---:|---:|---:|
| `banded` | 1,000 | 2.43 ms | 2.54 ms | \~1.05 |
| `banded` | 10,000 | 35 ms | 31.6 ms | 0.90 |
| `banded` | 50,000 | 200 ms | 172 ms | 0.86 |
| `dense` | 32 | 362 µs | 172 µs | 0.48 |
| `dense` | 64 | 1.5 ms | 732 µs | 0.49 |
| `dense` | 128 | 6.38 ms | 3.13 ms | 0.49 |
| `dense` | 256 | 30.8 ms | 15.7 ms | 0.51 |

On the dense path, a Langmuir column runs about twice as fast in parallel from 32 nodes on, while diffusion, whose derivative costs a few flops per node, is still 1.06 times slower at 512 nodes. On the banded path, at most 2b + 1 tasks keep the gain small at any size: Langmuir is neutral at 1,000 nodes and gains 10 to 14 % from 10,000; diffusion is still 1.14 times slower at 100,000. Under the orchestrator, this site made Crank–Nicolson up to 1.87 times slower at 250 nodes per domain ([below](#orchestrator)).

On the banded path, keep the assembly sequential below about 10⁴ nodes (`with_parallel_threshold(usize::MAX)` on the solver). On the dense path, measure the model.

<a name="reference-models"></a>
## Models of the reference examples

These sites belong to the models under `rsc/models/`, which the examples, tests and benchmarks of the repository share. They are not part of the crate's API: a model of your own sets its own threshold. Their defaults are measured the same way, on the model itself.

### Langmuir column rows

Default: **1,000 nodes**. `langmuir_multi_row_dispatch` times one `compute_physics` call of the multi-species Langmuir model.

![Langmuir rows](langmuir_multi_row_dispatch.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 100 | 14.4 µs | 20.5 µs | 1.42 |
| 1,000 | 135 µs | 87.8 µs | 0.65 |
| 10,000 | 1.32 ms | 465 µs | 0.35 |
| 100,000 | 13.4 ms | 4.84 ms | 0.36 |

The crossover lies between 100 and 1,000 nodes, and the gain grows past it. One call on 1,000 rows lasts about 135 µs sequentially. The default holds under the orchestrator too: with explicit Euler and the orchestrator sequential, steps on 1,000 and 4,000-node columns took 0.51 to 0.73 of the time they take with this loop forced sequential.

### Lahar source

Default: **1,000 nodes**. `lahar_multifield_source_dispatch` times one `compute_physics` call of `LaharSource` (granular friction, erosion and settling closures) on a uniform synthetic flow (h = 0.5 m, u = 2 m/s on every node).

![Lahar source](lahar_multifield_source_dispatch.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 100 | 10.7 µs | 17.7 µs | 1.66 |
| 1,000 | 105 µs | 49.2 µs | 0.47 |
| 10,000 | 1.06 ms | 323 µs | 0.30 |
| 100,000 | 10.8 ms | 3.08 ms | 0.29 |

The diagnostic gives the same profile as the Langmuir rows, but the synthetic state is a costly one. In a real run, a step of the validation scenario (Chézy regime) on 1,000 nodes lasts about 94 µs sequentially, flux included, well under the 105 µs the diagnostic measures for the source alone. Under the orchestrator, with the orchestrator sequential, this loop at its default made the steps 1.1 to 1.7 times slower than forced sequential, from 1,000 to 4,000 nodes per domain. No reference state from the literature is available yet to measure it on: measure on your own flow before relying on the default.

<a name="lahar-flux"></a>
### Lahar flux

Default: **100,000 nodes** (10,000 before this run). `lahar_multifield_flux_dispatch` times one `apply` call of `ShallowLayerFlux` (two Rusanov face evaluations per node, after MinMod reconstruction) on the same synthetic flow.

![Lahar flux](lahar_multifield_flux_dispatch.svg)

| Size | Sequential | Parallel | Parallel / sequential |
|---:|---:|---:|---:|
| 100 | 3.81 µs | 25 µs | 6.58 |
| 1,000 | 35.2 µs | 100 µs | 2.85 |
| 10,000 | 359 µs | 377 µs | 1.05 |
| 100,000 | 4.03 ms | 2.77 ms | 0.69 |
| 1,000,000 | 63.7 ms | 54.9 ms | 0.86 |

Parallel is 1.05 times slower at 10,000 nodes and wins at 100,000 (0.69). Each node reads and writes more memory than it computes, which puts the crossover well beyond the source's.

**Measured again after [#228](https://github.com/biface/oxiflow/issues/228).** `apply` no longer checks the advective stability condition, which has moved to the explicit integrators, so this case was run again on the same host, from a terminal, with `cargo bench --bench oxiflow_parallel --all-features -- lahar`. The lahar source diagnostic, whose code did not change, came within 1 % of the reference run, which makes the two runs comparable; its table above is that of the reference run. The flux is 5 to 12 % faster sequentially than in the reference run, the crossover still lies between 10,000 and 100,000 nodes, and the default is unchanged. The orchestrator cases on lahar domains, run again at the same time, stayed within 1.5 % of the reference run for forced sequential (`inner_seq`) under the sequential orchestrator; their tables below are those of the reference run.

<a name="orchestrator"></a>
## `MultiDomainOrchestrator`

Default: **5,000 nodes**, compared with the aggregate mesh volume of the scenario (the sum of the nodes of its domains). The `orchestrator_phase1` cases time ten synchronised steps of three scenarios built from the models above:

- K independent Langmuir columns, under explicit Euler and under Crank–Nicolson on the banded path, with a Newton budget of one (`cn_banded_newton1`) and two iterations (`cn_banded_newton2`);
- K independent lahar domains, from the validation scenario at t = 10 s, under explicit Euler;
- the coupled lahar channel and lake, once the bore runs in the lake (t = 500 s), under explicit Euler. The coupling exchange stays sequential; the gain read here is net of it.

Each case is timed with the orchestrator sequential and parallel, and with the dispatch sites inside a domain (model loops, calculators, Jacobian) forced sequential (`inner_seq`), left at their defaults (`inner_default`) or forced parallel (`inner_par`). Two charts per scenario:

- *inner dispatch modes*: each mode against `inner_seq`, by nodes per domain, under the sequential orchestrator (left) and the parallel one (right);
- *orchestrator dispatch*: the parallel / sequential time of the orchestrator, by aggregate volume, one line per number of domains K and inner mode.

What the run shows:

- **the orchestrator alone** (inner sequential): two cheap domains (Langmuir columns under explicit Euler, lahar) lose up to about 2,000 nodes, by up to 1.12 times, and gain from 8,000 (0.68 to 0.75); two Crank–Nicolson columns gain from 2,000 (0.66 to 0.71); the coupled lahar–lake scenario gains from 702 nodes (0.83). Four and eight domains gain from the smallest volumes measured: 0.69 to 0.85 for four domains at 1,000 to 2,000 nodes, 0.37 to 0.46 for eight domains at 2,000 to 4,000. Costly domains gain most: eight Crank–Nicolson columns run 2.3 to 3.2 times faster;
- **the dispatch inside the domains**, with the orchestrator sequential: from 1,000 nodes per domain, the defaults slow down the lahar (1.1 to 1.7 times, from the source) and Crank–Nicolson below 4,000 nodes per domain (1.58 to 1.87, from the Jacobian), and speed up the Langmuir columns under explicit Euler (0.51 to 0.73, from the rows);
- **both together**: with the inner dispatch at its defaults, the orchestrator mostly gains more than with it forced sequential, down to 0.19 of its sequential time (eight Crank–Nicolson columns of 250 nodes), and the nested dispatch is often the fastest configuration measured. At eight domains, forcing the inner dispatch parallel mostly loses against keeping it sequential, by up to 1.91 times: the domains already fill the pool.

The default, 5,000 nodes, stays clear of the losing two-domain cases and leaves the gains of four or more small domains unused. With four or more domains, or costly domains, a lower threshold pays; set it with `set_parallel_threshold` on the orchestrator. Budgets of one and two Newton iterations give close figures.

### `langmuir_multi/euler`

![langmuir_multi/euler: inner dispatch modes](orchestrator_langmuir_multi_euler_inner.svg)

*Inner dispatch modes, by nodes per domain: each mode against `inner_seq`.*

| K | Volume | Nodes per domain | Orchestrator | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | sequential | 786 µs | 1.01 | 1.76 |
| 2 | 500 | 250 | parallel | 863 µs | \~1.03 | 1.14 |
| 2 | 2,000 | 1,000 | sequential | 2.91 ms | 0.69 | 1.04 |
| 2 | 2,000 | 1,000 | parallel | 2.98 ms | 0.48 | 0.65 |
| 2 | 8,000 | 4,000 | sequential | 11.3 ms | 0.54 | 0.63 |
| 2 | 8,000 | 4,000 | parallel | 8.49 ms | 0.48 | 0.57 |
| 4 | 1,000 | 250 | sequential | 1.54 ms | 1.02 | 2.13 |
| 4 | 1,000 | 250 | parallel | 1.06 ms | \~1.00 | 1.28 |
| 4 | 4,000 | 1,000 | sequential | 5.83 ms | 0.66 | 1.03 |
| 4 | 4,000 | 1,000 | parallel | 3.53 ms | 0.74 | 0.87 |
| 4 | 16,000 | 4,000 | sequential | 22.7 ms | 0.51 | 0.63 |
| 4 | 16,000 | 4,000 | parallel | 14.8 ms | 0.54 | 0.60 |
| 8 | 2,000 | 250 | sequential | 3.06 ms | 1.01 | 2.17 |
| 8 | 2,000 | 250 | parallel | 1.14 ms | \~1.00 | 1.87 |
| 8 | 8,000 | 1,000 | sequential | 11.5 ms | 0.73 | 1.04 |
| 8 | 8,000 | 1,000 | parallel | 3.67 ms | 1.15 | 1.42 |
| 8 | 32,000 | 4,000 | sequential | 45.4 ms | 0.54 | 0.61 |
| 8 | 32,000 | 4,000 | parallel | 15.8 ms | 1.14 | 1.34 |

![langmuir_multi/euler: orchestrator dispatch](orchestrator_langmuir_multi_euler_dispatch.svg)

*Orchestrator parallel / sequential time, by aggregate volume and inner mode.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | 1.10 | 1.12 | 0.71 |
| 2 | 2,000 | \~1.02 | 0.72 | 0.64 |
| 2 | 8,000 | 0.75 | 0.67 | 0.68 |
| 4 | 1,000 | 0.69 | 0.68 | 0.41 |
| 4 | 4,000 | 0.61 | 0.68 | 0.51 |
| 4 | 16,000 | 0.65 | 0.70 | 0.62 |
| 8 | 2,000 | 0.37 | 0.37 | 0.32 |
| 8 | 8,000 | 0.32 | 0.50 | 0.43 |
| 8 | 32,000 | 0.35 | 0.74 | 0.76 |

### `langmuir_multi/cn_banded_newton1`

![langmuir_multi/cn_banded_newton1: inner dispatch modes](orchestrator_langmuir_multi_cn_banded_newton1_inner.svg)

*Inner dispatch modes, by nodes per domain: each mode against `inner_seq`.*

| K | Volume | Nodes per domain | Orchestrator | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | sequential | 14.2 ms | 1.63 | 2.32 |
| 2 | 500 | 250 | parallel | 16.2 ms | 0.54 | \~0.85 |
| 2 | 2,000 | 1,000 | sequential | 49.2 ms | 1.66 | 1.78 |
| 2 | 2,000 | 1,000 | parallel | 35 ms | \~0.90 | 0.82 |
| 2 | 8,000 | 4,000 | sequential | 190 ms | \~0.98 | \~0.97 |
| 2 | 8,000 | 4,000 | parallel | 100 ms | 0.84 | \~1.01 |
| 4 | 1,000 | 250 | sequential | 28.4 ms | 1.78 | 2.25 |
| 4 | 1,000 | 250 | parallel | 24.1 ms | 0.77 | 0.61 |
| 4 | 4,000 | 1,000 | sequential | 99.1 ms | 1.58 | 1.79 |
| 4 | 4,000 | 1,000 | parallel | 62.5 ms | 0.67 | 0.72 |
| 4 | 16,000 | 4,000 | sequential | 386 ms | 0.91 | \~1.01 |
| 4 | 16,000 | 4,000 | parallel | 213 ms | 0.74 | 0.76 |
| 8 | 2,000 | 250 | sequential | 56.6 ms | 1.68 | 2.29 |
| 8 | 2,000 | 250 | parallel | 24.4 ms | 0.82 | 0.93 |
| 8 | 8,000 | 1,000 | sequential | 198 ms | 1.60 | 1.61 |
| 8 | 8,000 | 1,000 | parallel | 65.1 ms | 1.15 | 1.23 |
| 8 | 32,000 | 4,000 | sequential | 763 ms | \~0.98 | \~1.01 |
| 8 | 32,000 | 4,000 | parallel | 236 ms | \~1.02 | 1.08 |

![langmuir_multi/cn_banded_newton1: orchestrator dispatch](orchestrator_langmuir_multi_cn_banded_newton1_dispatch.svg)

*Orchestrator parallel / sequential time, by aggregate volume and inner mode.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | \~1.14 | 0.38 | 0.42 |
| 2 | 2,000 | 0.71 | 0.39 | 0.33 |
| 2 | 8,000 | 0.53 | 0.45 | 0.55 |
| 4 | 1,000 | 0.85 | 0.37 | 0.23 |
| 4 | 4,000 | 0.63 | 0.27 | 0.25 |
| 4 | 16,000 | 0.55 | 0.45 | 0.41 |
| 8 | 2,000 | 0.43 | 0.21 | 0.17 |
| 8 | 8,000 | 0.33 | 0.24 | 0.25 |
| 8 | 32,000 | 0.31 | 0.32 | 0.33 |

### `langmuir_multi/cn_banded_newton2`

![langmuir_multi/cn_banded_newton2: inner dispatch modes](orchestrator_langmuir_multi_cn_banded_newton2_inner.svg)

*Inner dispatch modes, by nodes per domain: each mode against `inner_seq`.*

| K | Volume | Nodes per domain | Orchestrator | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | sequential | 14.2 ms | 1.87 | 2.23 |
| 2 | 500 | 250 | parallel | 11.6 ms | \~0.89 | \~1.05 |
| 2 | 2,000 | 1,000 | sequential | 49.7 ms | 1.74 | 1.87 |
| 2 | 2,000 | 1,000 | parallel | 33 ms | 0.81 | 0.83 |
| 2 | 8,000 | 4,000 | sequential | 190 ms | 0.83 | \~1.01 |
| 2 | 8,000 | 4,000 | parallel | 117 ms | 0.72 | \~0.95 |
| 4 | 1,000 | 250 | sequential | 28.2 ms | 1.67 | 2.41 |
| 4 | 1,000 | 250 | parallel | 23.6 ms | 0.80 | 0.62 |
| 4 | 4,000 | 1,000 | sequential | 99.4 ms | 1.69 | 1.72 |
| 4 | 4,000 | 1,000 | parallel | 61.6 ms | 0.68 | 0.74 |
| 4 | 16,000 | 4,000 | sequential | 381 ms | \~0.98 | 0.96 |
| 4 | 16,000 | 4,000 | parallel | 210 ms | 0.76 | 0.79 |
| 8 | 2,000 | 250 | sequential | 57.1 ms | 1.87 | 2.22 |
| 8 | 2,000 | 250 | parallel | 24.5 ms | 0.81 | 0.93 |
| 8 | 8,000 | 1,000 | sequential | 200 ms | 1.69 | 1.85 |
| 8 | 8,000 | 1,000 | parallel | 65.5 ms | \~1.05 | 1.07 |
| 8 | 32,000 | 4,000 | sequential | 761 ms | \~1.00 | \~1.02 |
| 8 | 32,000 | 4,000 | parallel | 236 ms | 1.10 | 1.06 |

![langmuir_multi/cn_banded_newton2: orchestrator dispatch](orchestrator_langmuir_multi_cn_banded_newton2_dispatch.svg)

*Orchestrator parallel / sequential time, by aggregate volume and inner mode.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | 0.82 | 0.39 | 0.39 |
| 2 | 2,000 | 0.66 | 0.31 | 0.29 |
| 2 | 8,000 | 0.62 | 0.54 | 0.58 |
| 4 | 1,000 | 0.84 | 0.40 | 0.22 |
| 4 | 4,000 | 0.62 | 0.25 | 0.27 |
| 4 | 16,000 | 0.55 | 0.43 | 0.46 |
| 8 | 2,000 | 0.43 | 0.19 | 0.18 |
| 8 | 8,000 | 0.33 | 0.20 | 0.19 |
| 8 | 32,000 | 0.31 | 0.34 | 0.32 |

### `lahar_multifield/euler`

![lahar_multifield/euler: inner dispatch modes](orchestrator_lahar_multifield_euler_inner.svg)

*Inner dispatch modes, by nodes per domain: each mode against `inner_seq`.*

| K | Volume | Nodes per domain | Orchestrator | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 1,000 | 500 | sequential | 934 µs | \~1.00 | 2.63 |
| 2 | 1,000 | 500 | parallel | 1.05 ms | \~1.01 | 1.41 |
| 2 | 2,000 | 1,000 | sequential | 1.88 ms | 1.65 | 2.27 |
| 2 | 2,000 | 1,000 | parallel | 2.09 ms | 0.79 | \~1.02 |
| 2 | 8,000 | 4,000 | sequential | 7.46 ms | 1.26 | 1.28 |
| 2 | 8,000 | 4,000 | parallel | 5.05 ms | 0.76 | 0.89 |
| 4 | 2,000 | 500 | sequential | 1.89 ms | \~1.00 | 3.06 |
| 4 | 2,000 | 500 | parallel | 1.45 ms | \~0.99 | 1.43 |
| 4 | 4,000 | 1,000 | sequential | 3.78 ms | 1.69 | 2.21 |
| 4 | 4,000 | 1,000 | parallel | 2.74 ms | 0.82 | 1.10 |
| 4 | 16,000 | 4,000 | sequential | 15 ms | 1.35 | 1.36 |
| 4 | 16,000 | 4,000 | parallel | 11.2 ms | 0.69 | 0.67 |
| 8 | 4,000 | 500 | sequential | 3.73 ms | 1.01 | 3.09 |
| 8 | 4,000 | 500 | parallel | 1.73 ms | \~0.99 | 1.91 |
| 8 | 8,000 | 1,000 | sequential | 7.47 ms | 1.61 | 2.29 |
| 8 | 8,000 | 1,000 | parallel | 3.18 ms | 0.96 | 1.51 |
| 8 | 32,000 | 4,000 | sequential | 29.9 ms | \~1.14 | 1.33 |
| 8 | 32,000 | 4,000 | parallel | 18.7 ms | 1.09 | \~1.21 |

![lahar_multifield/euler: orchestrator dispatch](orchestrator_lahar_multifield_euler_dispatch.svg)

*Orchestrator parallel / sequential time, by aggregate volume and inner mode.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 1,000 | 1.12 | 1.13 | 0.60 |
| 2 | 2,000 | 1.11 | 0.53 | 0.50 |
| 2 | 8,000 | 0.68 | 0.41 | 0.47 |
| 4 | 2,000 | 0.77 | 0.76 | 0.36 |
| 4 | 4,000 | 0.72 | 0.35 | 0.36 |
| 4 | 16,000 | 0.75 | 0.38 | 0.37 |
| 8 | 4,000 | 0.46 | 0.45 | 0.29 |
| 8 | 8,000 | 0.43 | 0.25 | 0.28 |
| 8 | 32,000 | 0.63 | 0.60 | 0.57 |

### `lahar_lake_wave/euler`

![lahar_lake_wave/euler: inner dispatch modes](orchestrator_lahar_lake_wave_euler_inner.svg)

*Inner dispatch modes, by nodes per domain: each mode against `inner_seq`.*

| K | Volume | Nodes per domain | Orchestrator | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 702 | 351 | sequential | 1.14 ms | 1.01 | 2.15 |
| 2 | 702 | 351 | parallel | 939 µs | \~0.94 | 1.51 |
| 2 | 1,402 | 701 | sequential | 2.28 ms | \~1.00 | 1.63 |
| 2 | 1,402 | 701 | parallel | 1.6 ms | 0.94 | 1.25 |
| 2 | 2,802 | 1,401 | sequential | 4.84 ms | 1.44 | 1.41 |
| 2 | 2,802 | 1,401 | parallel | 2.86 ms | 0.88 | 1.09 |
| 2 | 5,602 | 2,801 | sequential | 9.08 ms | 1.23 | 1.21 |
| 2 | 5,602 | 2,801 | parallel | 5.79 ms | 0.75 | 0.84 |
| 2 | 11,202 | 5,601 | sequential | 18 ms | 1.13 | 0.97 |
| 2 | 11,202 | 5,601 | parallel | 13.8 ms | 0.59 | 0.57 |

![lahar_lake_wave/euler: orchestrator dispatch](orchestrator_lahar_lake_wave_euler_dispatch.svg)

*Orchestrator parallel / sequential time, by aggregate volume and inner mode.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 702 | 0.83 | 0.77 | 0.58 |
| 2 | 1,402 | 0.70 | 0.66 | 0.54 |
| 2 | 2,802 | 0.59 | 0.36 | 0.46 |
| 2 | 5,602 | 0.64 | 0.39 | 0.44 |
| 2 | 11,202 | 0.77 | 0.40 | 0.45 |

<a name="limits"></a>
## Limits

- One host and one run. The figures move with the machine (core count and kind, memory bandwidth, thermal state) and with the run conditions; the ratios of the dispatch inside a step are more sensitive to them than the sequential times.
- Benchmark loops, not full runs: see [Reading an abaque](#reading).
- The lahar diagnostics measure a synthetic state; a reference state from the literature is still to be found.
- The orchestrator cases cover explicit Euler and Crank–Nicolson only. They are meant to extend to the fourth-order Runge–Kutta method (RK4), the second-order backward differentiation formula (BDF2) and Backward Euler; Dormand–Prince 4(5) (DoPri45) stays out while the orchestrator accepts fixed steps only.

<a name="regenerating"></a>
## Regenerating the abaques

From the root of the repository, on an otherwise idle host and from a terminal:

```text
cargo bench --bench oxiflow_parallel --all-features
python3 scripts/abaques.py --export target/abaques
```

`-- orchestrator/` after the first command restricts the run to the orchestrator cases. `scripts/abaques.py` reads the results Criterion saved under `target/criterion/` (`--source` to read another directory) and writes `abaques.md` and the charts to the export directory. It needs matplotlib and keeps it out of the project: `uv run scripts/abaques.py …` reads the script's inline metadata; otherwise the script creates its own virtual environment under `~/.cache/oxiflow/abaques-venv` on first use (the `venv` module, `python3-venv` on Debian and Ubuntu).

To update this page: copy the charts to the root of the wiki, under the names the script gives them, and take the tables from `abaques.md`.

---

<a name="French"></a>
# Abaques de dispatch

[🇬🇧 English](#English) | 🇫🇷 Français

Avec la feature `parallel`, oxiflow confie certaines boucles au pool de threads Rayon dès que leur taille atteint un seuil : les calculateurs par différences finies, `CoefficientField`, l'assemblage du jacobien des solveurs implicites, les domaines de `MultiDomainOrchestrator` et les boucles par nœud des modèles des exemples de référence. Chaque seuil appartient à son instance et se modifie en cours d'exécution ([DA-048](https://github.com/biface/oxiflow/issues/140)). Les valeurs par défaut sont des points de départ : la bonne valeur dépend du coût d'un élément, de ce qui entoure la boucle dans un pas de temps, et de la machine.

Cette page réunit les graphiques et les tableaux d'un run de référence des bancs `oxiflow_parallel`, mesuré pour la v0.10.0 ([#214](https://github.com/biface/oxiflow/issues/214)). Ils aident à décider où passer un site en parallèle sur votre propre charge ; ils ne décident pas à votre place. La rustdoc de `solver::parallel` (section *Sizing a threshold*) et celle de chaque seuil en donnent la version courte.

## Documents

- [Lire un abaque](#reading-1)
- [Run de référence](#reference-run-1)
- [Par appel : un graphique pour toutes les boucles](#per-call-1)
- [Calculateurs par différences finies](#fd-calculators-1)
- [`CoefficientField`](#coefficient-field-1)
- [Assemblage du jacobien des solveurs implicites](#jacobian-1)
- [Modèles des exemples de référence](#reference-models-1)
- [`MultiDomainOrchestrator`](#orchestrator-1)
- [Limites](#limits-1)
- [Régénérer les abaques](#regenerating-1)

---

<a name="reading-1"></a>
## Lire un abaque

Chaque cas est chronométré deux fois dans le même run, son seuil forcé à `usize::MAX` (séquentiel) puis à `1` (parallèle). Un abaque trace le rapport des deux temps :

- sous 1, le parallèle est plus rapide ; au-dessus, il est plus lent ; la ligne noire marque 1 ;
- les deux axes sont logarithmiques : un rapport de 0,5 (deux fois plus rapide) est aussi loin de la ligne qu'un rapport de 2 (deux fois plus lent) ;
- dans les tableaux, un rapport marqué `~` a des intervalles de confiance qui se chevauchent : le run ne sépare pas les deux temps.

En abscisse du graphique propre à un site figure sa taille (nœuds, inconnues ou colonnes, comme l'indique la section). Une taille seule ne dit pourtant rien sans le coût d'un élément : 10 000 nœuds d'un gabarit et 10 000 rangées de Langmuir ne représentent pas le même travail. Le [graphique par appel](#per-call-1) porte donc en abscisse la durée séquentielle d'un appel de la boucle répartie. Cette durée vaut le nombre d'éléments fois le coût d'un élément : elle compare sur une même échelle des boucles de modèles différents.

Pour dimensionner un seuil sur votre charge :

1. chronométrez un appel de la boucle, en séquentiel, à la taille que vous calculez ;
2. lisez le graphique par appel à cette durée, puis le graphique du site s'il figure ici ;
3. réglez le seuil sur l'instance (`with_parallel_threshold` à la construction, `set_parallel_threshold` ensuite), puis vérifiez l'effet sur un run complet.

La dernière étape compte. Dans un pas de temps, une répartition s'intercale entre des phases séquentielles et coûte plus que dans une boucle de banc qui l'appelle sans interruption. Sous `MultiDomainOrchestrator`, la répartition à l'intérieur de chaque domaine entre en outre en concurrence avec la répartition entre domaines ([voir plus bas](#orchestrator-1)).

<a name="reference-run-1"></a>
## Run de référence

| Condition | Valeur |
|---|---|
| Hôte | Intel Core i5-1335U : deux cœurs performance et huit cœurs efficacité, 12 threads Rayon |
| Lancement | depuis un terminal, hôte au repos par ailleurs |
| Profil | `release` |
| Toolchain | Rust 1.97.1 |
| Commande | `cargo bench --bench oxiflow_parallel --all-features` |
| Cas | 372, dont 368 avec une taille numérique ; les quatre bancs `*_full_run` n'en ont pas et ne sont pas tracés |
| Temps | estimations moyennes de Criterion |

Les runs lancés depuis un IDE ne servent pas de référence : l'IDE peut brider le processus.

Deux valeurs par défaut ont bougé après ce run, sur la foi de ses mesures : `CoefficientField` et le flux du lahar, toutes deux de 10 000 à 100 000 nœuds. Les diagnostics de site forcent leurs seuils et ne dépendent donc pas des défauts. Dans les cas de l'orchestrateur, aucun de ces deux sites ne se répartit, à l'une comme à l'autre valeur : aucune grille de ces scénarios n'atteint 10 000 nœuds, et aucun scénario n'utilise `CoefficientField`. Le mode `inner_default` ci-dessous décrit donc toujours les défauts actuels.

Le flux du lahar a été mesuré à nouveau après [#228](https://github.com/biface/oxiflow/issues/228), sur le même hôte et depuis un terminal : voir [Flux du lahar](#lahar-flux-1).

<a name="per-call-1"></a>
## Par appel : un graphique pour toutes les boucles

![Rapport parallèle / séquentiel en fonction de la durée séquentielle d'un appel](per_call.svg)

Lues en fonction de la durée séquentielle d'un appel, les boucles se rangent en deux familles :

- **les boucles limitées par le calcul** basculent tôt. Le parallèle perd tant qu'un appel dure 10 à 30 µs en séquentiel, et gagne à partir d'environ 100 µs (rangées de Langmuir, source du lahar, coefficient `layered`, fermeture du diagnostic Rayon brut) à environ 300 µs (coefficient `graded`, gradient et laplacien par différences finies réunis). En nombre d'éléments : environ 10³ éléments à 100 ns chacun, ou 10⁵ éléments à 3 ns chacun ;
- **les boucles limitées par la bande passante mémoire** basculent bien plus tard : entre 0,4 et 4 ms de travail séquentiel pour le flux du lahar, vers 30 ms pour le laplacien par différences finies seul, dont le gain reste ensuite sous 5 %.

Les deux diagnostics du jacobien sont exclus de ce graphique : ils chronomètrent un pas complet d'Euler implicite, pas un appel de la boucle répartie.

<a name="fd-calculators-1"></a>
## Calculateurs par différences finies

`FDLaplacianCalculator` et `FDGradientCalculator` partagent le défaut de `operators::fd`, **49 999 nœuds**.

### Laplacien seul

`diffusion_1d_laplacian_dispatch` chronomètre un appel de `compute` du calculateur de laplacien.

![Calculateur de laplacien](diffusion_1d_laplacian_dispatch.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 1 000 | 670 ns | 19,5 µs | 29,11 |
| 10 000 | 6,54 µs | 34,5 µs | 5,28 |
| 100 000 | 68,2 µs | 118 µs | 1,72 |
| 1 000 000 | 908 µs | 1 ms | 1,10 |
| 3 000 000 | 3,6 ms | 3,78 ms | 1,05 |
| 10 000 000 | 31,6 ms | 31,7 ms | \~1,00 |
| 30 000 000 | 94,9 ms | 92 ms | 0,97 |
| 100 000 000 | 315 ms | 302 ms | 0,96 |

Une boucle de gabarit lit et écrit plus de mémoire qu'elle ne calcule. Le parallèle est encore 1,72 fois plus lent à 10⁵ nœuds, s'équilibre vers 10⁷ et gagne moins de 5 % à 3·10⁷ et 10⁸.

### Gradient et laplacien réunis

`viscous_burgers_combined_dispatch` chronomètre un appel du gradient et un appel du laplacien, forcés de la même façon, comme le fait le modèle de Burgers visqueux.

![Calculateurs de gradient et de laplacien](viscous_burgers_combined_dispatch.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 1 000 | 2,94 µs | 38,5 µs | 13,10 |
| 10 000 | 29,4 µs | 66 µs | 2,25 |
| 100 000 | 305 µs | 195 µs | 0,64 |
| 1 000 000 | 3,97 ms | 1,99 ms | 0,50 |

À 10⁵ nœuds, la paire s'exécute en 0,64 de son temps séquentiel, là où le laplacien seul perd. La paire coûte environ 4,5 fois la durée séquentielle du laplacien à même taille (305 µs contre 68 µs), ce qui la range parmi les boucles limitées par le calcul du graphique par appel. Le défaut se situe entre la dernière taille où la paire perd (10⁴) et la première où elle gagne (10⁵) ; pour un laplacien seul, il est bien trop bas.

### Répartition Rayon brute

`raw_rayon_dispatch_diagnostic` répartit une simple fermeture d'environ 12 ns par élément, sans calculateur autour.

![Répartition Rayon brute](raw_rayon_dispatch_diagnostic.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 1 000 | 11,2 µs | 21,6 µs | 1,93 |
| 10 000 | 119 µs | 50,2 µs | 0,42 |
| 100 000 | 1,2 ms | 257 µs | 0,21 |
| 1 000 000 | 12,1 ms | 2,48 ms | 0,21 |

Elle bascule vers 100 µs de travail séquentiel, comme les autres boucles limitées par le calcul. Elle montre ce que coûte le pool sur l'hôte, pas un seuil à utiliser.

<a name="coefficient-field-1"></a>
## `CoefficientField`

Défaut : **100 000 nœuds** (10 000 avant ce run). `heat_transfer_1d_coefficient_dispatch` chronomètre l'appel que fait le solveur à chaque évaluation de la dérivée sur un champ c(x, t) : tous les nœuds sont évalués, puisque chaque itération se déroule à un nouvel instant. Deux profils de conductivité encadrent le coût d'une fonction analytique : `graded`, une multiplication-addition par nœud (le profil de l'exemple `heat_transfer_1d`), et `layered`, un `tanh` par nœud.

![CoefficientField](heat_transfer_1d_coefficient_dispatch.svg)

| Variante | Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---|---:|---:|---:|---:|
| `graded` | 1 000 | 3,1 µs | 40 µs | 12,90 |
| `graded` | 10 000 | 30,5 µs | 71,7 µs | 2,36 |
| `graded` | 100 000 | 310 µs | 245 µs | 0,79 |
| `graded` | 1 000 000 | 3,57 ms | 2,18 ms | 0,61 |
| `graded` | 3 000 000 | 11,3 ms | 8,63 ms | 0,77 |
| `graded` | 10 000 000 | 55,8 ms | 42,3 ms | 0,76 |
| `layered` | 1 000 | 9,53 µs | 40,7 µs | 4,27 |
| `layered` | 10 000 | 94,4 µs | 83,6 µs | 0,89 |
| `layered` | 100 000 | 945 µs | 343 µs | 0,36 |
| `layered` | 1 000 000 | 9,91 ms | 3,25 ms | 0,33 |
| `layered` | 3 000 000 | 30 ms | 10,1 ms | 0,33 |
| `layered` | 10 000 000 | 119 ms | 49,5 ms | 0,41 |

Avec la fonction la moins coûteuse, le parallèle est 2,36 fois plus lent à 10⁴ nœuds et gagne dès 10⁵ (0,79). La fonction plus coûteuse gagne dès 10⁴ (0,89) et descend au tiers du temps séquentiel à partir de 10⁵. Le défaut suit la fonction la moins coûteuse ; avec une fonction plus coûteuse, mesurez-la.

<a name="jacobian-1"></a>
## Assemblage du jacobien des solveurs implicites

Défaut : **256 inconnues**, commun à Euler implicite, Crank–Nicolson et BDF2 (formule de différentiation rétrograde d'ordre 2), qui partagent l'assemblage ([DT-069](https://github.com/biface/oxiflow/issues/198), [#199](https://github.com/biface/oxiflow/issues/199)). Les tâches réparties sont les colonnes du jacobien sur le chemin dense et ses couleurs sur le chemin bande (feature `sparse`) : 2b + 1 couleurs pour une demi-largeur de bande b. Chaque tâche est une évaluation complète de la dérivée : la bascule dépend du modèle bien plus que du nombre d'inconnues.

Ce qui est chronométré, c'est un pas complet d'Euler implicite : le seuil ne change que l'assemblage, donc l'écart entre les deux temps est celui de l'assemblage, la résolution linéaire étant la même dans les deux cas. Les tailles sont en nœuds ; la colonne de Langmuir compte deux espèces, donc deux fois plus d'inconnues.

### Diffusion (un champ, trois couleurs)

![Assemblage du jacobien, diffusion 1D](diffusion_1d_implicit_jacobian_dispatch.svg)

| Variante | Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---|---:|---:|---:|---:|
| `banded` | 1 000 | 226 µs | 375 µs | 1,66 |
| `banded` | 10 000 | 2,26 ms | 2,65 ms | 1,18 |
| `banded` | 100 000 | 26,8 ms | 30,5 ms | 1,14 |
| `dense` | 64 | 41,2 µs | 74,8 µs | 1,81 |
| `dense` | 128 | 216 µs | 288 µs | 1,33 |
| `dense` | 256 | 1,4 ms | 1,55 ms | 1,11 |
| `dense` | 512 | 10,9 ms | 11,6 ms | 1,06 |

### Colonne de Langmuir (deux espèces, sept couleurs)

![Assemblage du jacobien, colonne de Langmuir](langmuir_multi_implicit_jacobian_dispatch.svg)

| Variante | Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---|---:|---:|---:|---:|
| `banded` | 1 000 | 2,43 ms | 2,54 ms | \~1,05 |
| `banded` | 10 000 | 35 ms | 31,6 ms | 0,90 |
| `banded` | 50 000 | 200 ms | 172 ms | 0,86 |
| `dense` | 32 | 362 µs | 172 µs | 0,48 |
| `dense` | 64 | 1,5 ms | 732 µs | 0,49 |
| `dense` | 128 | 6,38 ms | 3,13 ms | 0,49 |
| `dense` | 256 | 30,8 ms | 15,7 ms | 0,51 |

Sur le chemin dense, une colonne de Langmuir va environ deux fois plus vite en parallèle dès 32 nœuds, tandis que la diffusion, dont la dérivée coûte quelques opérations flottantes par nœud, reste 1,06 fois plus lente à 512 nœuds. Sur le chemin bande, au plus 2b + 1 tâches limitent le gain à toute taille : Langmuir est neutre à 1 000 nœuds et gagne 10 à 14 % à partir de 10 000 ; la diffusion reste 1,14 fois plus lente à 100 000. Sous l'orchestrateur, ce site a rendu Crank–Nicolson jusqu'à 1,87 fois plus lent à 250 nœuds par domaine ([voir plus bas](#orchestrator-1)).

Sur le chemin bande, gardez l'assemblage séquentiel sous environ 10⁴ nœuds (`with_parallel_threshold(usize::MAX)` sur le solveur). Sur le chemin dense, mesurez le modèle.

<a name="reference-models-1"></a>
## Modèles des exemples de référence

Ces sites appartiennent aux modèles de `rsc/models/`, que partagent les exemples, les tests et les bancs du dépôt. Ils ne font pas partie de l'API du crate : un modèle à vous règle son propre seuil. Leurs défauts sont mesurés de la même façon, sur le modèle lui-même.

### Rangées de la colonne de Langmuir

Défaut : **1 000 nœuds**. `langmuir_multi_row_dispatch` chronomètre un appel de `compute_physics` du modèle de Langmuir multi-espèces.

![Rangées de Langmuir](langmuir_multi_row_dispatch.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 100 | 14,4 µs | 20,5 µs | 1,42 |
| 1 000 | 135 µs | 87,8 µs | 0,65 |
| 10 000 | 1,32 ms | 465 µs | 0,35 |
| 100 000 | 13,4 ms | 4,84 ms | 0,36 |

La bascule se situe entre 100 et 1 000 nœuds, et le gain croît au-delà. Un appel sur 1 000 rangées dure environ 135 µs en séquentiel. Le défaut tient aussi sous l'orchestrateur : en Euler explicite, orchestrateur séquentiel, les pas sur des colonnes de 1 000 et 4 000 nœuds ont pris 0,51 à 0,73 du temps obtenu avec cette boucle forcée en séquentiel.

### Source du lahar

Défaut : **1 000 nœuds**. `lahar_multifield_source_dispatch` chronomètre un appel de `compute_physics` de `LaharSource` (frottement granulaire, fermetures d'érosion et de sédimentation) sur un écoulement synthétique uniforme (h = 0,5 m, u = 2 m/s sur chaque nœud).

![Source du lahar](lahar_multifield_source_dispatch.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 100 | 10,7 µs | 17,7 µs | 1,66 |
| 1 000 | 105 µs | 49,2 µs | 0,47 |
| 10 000 | 1,06 ms | 323 µs | 0,30 |
| 100 000 | 10,8 ms | 3,08 ms | 0,29 |

Le diagnostic donne le même profil que les rangées de Langmuir, mais l'état synthétique est coûteux. Dans un run réel, un pas du scénario de validation (régime de Chézy) sur 1 000 nœuds dure environ 94 µs en séquentiel, flux compris, bien moins que les 105 µs que le diagnostic mesure pour la source seule. Sous l'orchestrateur, orchestrateur séquentiel, cette boucle à son défaut a rendu les pas 1,1 à 1,7 fois plus lents que forcée en séquentiel, de 1 000 à 4 000 nœuds par domaine. Aucun état de référence tiré de la littérature n'est encore disponible pour la mesurer : mesurez sur votre propre écoulement avant de vous fier au défaut.

<a name="lahar-flux-1"></a>
### Flux du lahar

Défaut : **100 000 nœuds** (10 000 avant ce run). `lahar_multifield_flux_dispatch` chronomètre un appel de `apply` de `ShallowLayerFlux` (deux évaluations de Rusanov par nœud, après reconstruction MinMod) sur le même écoulement synthétique.

![Flux du lahar](lahar_multifield_flux_dispatch.svg)

| Taille | Séquentiel | Parallèle | Parallèle / séquentiel |
|---:|---:|---:|---:|
| 100 | 3,81 µs | 25 µs | 6,58 |
| 1 000 | 35,2 µs | 100 µs | 2,85 |
| 10 000 | 359 µs | 377 µs | 1,05 |
| 100 000 | 4,03 ms | 2,77 ms | 0,69 |
| 1 000 000 | 63,7 ms | 54,9 ms | 0,86 |

Le parallèle est 1,05 fois plus lent à 10 000 nœuds et gagne à 100 000 (0,69). Chaque nœud lit et écrit plus de mémoire qu'il ne calcule, ce qui repousse la bascule bien au-delà de celle de la source.

**Mesuré à nouveau après [#228](https://github.com/biface/oxiflow/issues/228).** `apply` ne vérifie plus la condition de stabilité advective, passée aux intégrateurs explicites ; ce cas a donc été relancé sur le même hôte, depuis un terminal, par `cargo bench --bench oxiflow_parallel --all-features -- lahar`. Le diagnostic de la source du lahar, dont le code n'a pas changé, est revenu à moins de 1 % du run de référence, ce qui rend les deux runs comparables ; son tableau ci-dessus est celui du run de référence. Le flux est de 5 à 12 % plus rapide en séquentiel que dans le run de référence, la bascule reste entre 10 000 et 100 000 nœuds, et le défaut ne change pas. Les cas de l'orchestrateur sur des domaines lahar, relancés en même temps, sont restés à 1,5 % près du run de référence pour le séquentiel forcé (`inner_seq`) sous l'orchestrateur séquentiel ; leurs tableaux ci-dessous sont ceux du run de référence.

<a name="orchestrator-1"></a>
## `MultiDomainOrchestrator`

Défaut : **5 000 nœuds**, comparé au volume de maillage agrégé du scénario (la somme des nœuds de ses domaines). Les cas `orchestrator_phase1` chronomètrent dix pas synchronisés de trois scénarios construits à partir des modèles ci-dessus :

- K colonnes de Langmuir indépendantes, en Euler explicite et en Crank–Nicolson sur le chemin bande, avec un budget de Newton d'une (`cn_banded_newton1`) et de deux itérations (`cn_banded_newton2`) ;
- K domaines de lahar indépendants, depuis le scénario de validation à t = 10 s, en Euler explicite ;
- le chenal du lahar couplé au lac, une fois le ressaut engagé dans le lac (t = 500 s), en Euler explicite. L'échange de couplage reste séquentiel ; le gain lu ici en tient compte.

Chaque cas est chronométré avec l'orchestrateur séquentiel et parallèle, et avec les sites de répartition internes à un domaine (boucles des modèles, calculateurs, jacobien) forcés en séquentiel (`inner_seq`), laissés à leurs défauts (`inner_default`) ou forcés en parallèle (`inner_par`). Deux graphiques par scénario :

- *inner dispatch modes* : chaque mode rapporté à `inner_seq`, en fonction des nœuds par domaine, sous l'orchestrateur séquentiel (à gauche) et parallèle (à droite) ;
- *orchestrator dispatch* : le rapport parallèle / séquentiel de l'orchestrateur, en fonction du volume agrégé, une courbe par nombre de domaines K et par mode interne.

Ce que montre le run :

- **l'orchestrateur seul** (mode interne séquentiel) : deux domaines peu coûteux (colonnes de Langmuir en Euler explicite, lahar) perdent jusqu'à environ 2 000 nœuds, jusqu'à 1,12 fois, et gagnent à partir de 8 000 (0,68 à 0,75) ; deux colonnes en Crank–Nicolson gagnent dès 2 000 (0,66 à 0,71) ; le scénario couplé lahar–lac gagne dès 702 nœuds (0,83). Quatre et huit domaines gagnent dès les plus petits volumes mesurés : 0,69 à 0,85 pour quatre domaines de 1 000 à 2 000 nœuds, 0,37 à 0,46 pour huit domaines de 2 000 à 4 000. Les domaines coûteux gagnent le plus : huit colonnes en Crank–Nicolson vont 2,3 à 3,2 fois plus vite ;
- **la répartition à l'intérieur des domaines**, orchestrateur séquentiel : à partir de 1 000 nœuds par domaine, les défauts ralentissent le lahar (1,1 à 1,7 fois, par la source) et Crank–Nicolson sous 4 000 nœuds par domaine (1,58 à 1,87, par le jacobien), et accélèrent les colonnes de Langmuir en Euler explicite (0,51 à 0,73, par les rangées) ;
- **les deux ensemble** : avec la répartition interne à ses défauts, l'orchestrateur gagne le plus souvent davantage qu'avec elle forcée en séquentiel, jusqu'à 0,19 de son temps séquentiel (huit colonnes en Crank–Nicolson de 250 nœuds), et la répartition imbriquée est souvent la configuration la plus rapide mesurée. À huit domaines, forcer la répartition interne en parallèle perd le plus souvent face au séquentiel, jusqu'à 1,91 fois : les domaines remplissent déjà le pool.

Le défaut, 5 000 nœuds, évite les cas perdants à deux domaines et laisse inexploités les gains de quatre petits domaines ou plus. Avec quatre domaines ou plus, ou des domaines coûteux, un seuil plus bas est payant ; réglez-le par `set_parallel_threshold` sur l'orchestrateur. Les budgets d'une et de deux itérations de Newton donnent des chiffres proches.

### `langmuir_multi/euler`

![langmuir_multi/euler: modes de répartition internes](orchestrator_langmuir_multi_euler_inner.svg)

*Modes de répartition internes, par nœuds par domaine : chaque mode rapporté à `inner_seq`.*

| K | Volume | Nœuds par domaine | Orchestrateur | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | séquentiel | 786 µs | 1,01 | 1,76 |
| 2 | 500 | 250 | parallèle | 863 µs | \~1,03 | 1,14 |
| 2 | 2 000 | 1 000 | séquentiel | 2,91 ms | 0,69 | 1,04 |
| 2 | 2 000 | 1 000 | parallèle | 2,98 ms | 0,48 | 0,65 |
| 2 | 8 000 | 4 000 | séquentiel | 11,3 ms | 0,54 | 0,63 |
| 2 | 8 000 | 4 000 | parallèle | 8,49 ms | 0,48 | 0,57 |
| 4 | 1 000 | 250 | séquentiel | 1,54 ms | 1,02 | 2,13 |
| 4 | 1 000 | 250 | parallèle | 1,06 ms | \~1,00 | 1,28 |
| 4 | 4 000 | 1 000 | séquentiel | 5,83 ms | 0,66 | 1,03 |
| 4 | 4 000 | 1 000 | parallèle | 3,53 ms | 0,74 | 0,87 |
| 4 | 16 000 | 4 000 | séquentiel | 22,7 ms | 0,51 | 0,63 |
| 4 | 16 000 | 4 000 | parallèle | 14,8 ms | 0,54 | 0,60 |
| 8 | 2 000 | 250 | séquentiel | 3,06 ms | 1,01 | 2,17 |
| 8 | 2 000 | 250 | parallèle | 1,14 ms | \~1,00 | 1,87 |
| 8 | 8 000 | 1 000 | séquentiel | 11,5 ms | 0,73 | 1,04 |
| 8 | 8 000 | 1 000 | parallèle | 3,67 ms | 1,15 | 1,42 |
| 8 | 32 000 | 4 000 | séquentiel | 45,4 ms | 0,54 | 0,61 |
| 8 | 32 000 | 4 000 | parallèle | 15,8 ms | 1,14 | 1,34 |

![langmuir_multi/euler: répartition de l'orchestrateur](orchestrator_langmuir_multi_euler_dispatch.svg)

*Rapport parallèle / séquentiel de l'orchestrateur, par volume agrégé et mode interne.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | 1,10 | 1,12 | 0,71 |
| 2 | 2 000 | \~1,02 | 0,72 | 0,64 |
| 2 | 8 000 | 0,75 | 0,67 | 0,68 |
| 4 | 1 000 | 0,69 | 0,68 | 0,41 |
| 4 | 4 000 | 0,61 | 0,68 | 0,51 |
| 4 | 16 000 | 0,65 | 0,70 | 0,62 |
| 8 | 2 000 | 0,37 | 0,37 | 0,32 |
| 8 | 8 000 | 0,32 | 0,50 | 0,43 |
| 8 | 32 000 | 0,35 | 0,74 | 0,76 |

### `langmuir_multi/cn_banded_newton1`

![langmuir_multi/cn_banded_newton1: modes de répartition internes](orchestrator_langmuir_multi_cn_banded_newton1_inner.svg)

*Modes de répartition internes, par nœuds par domaine : chaque mode rapporté à `inner_seq`.*

| K | Volume | Nœuds par domaine | Orchestrateur | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | séquentiel | 14,2 ms | 1,63 | 2,32 |
| 2 | 500 | 250 | parallèle | 16,2 ms | 0,54 | \~0,85 |
| 2 | 2 000 | 1 000 | séquentiel | 49,2 ms | 1,66 | 1,78 |
| 2 | 2 000 | 1 000 | parallèle | 35 ms | \~0,90 | 0,82 |
| 2 | 8 000 | 4 000 | séquentiel | 190 ms | \~0,98 | \~0,97 |
| 2 | 8 000 | 4 000 | parallèle | 100 ms | 0,84 | \~1,01 |
| 4 | 1 000 | 250 | séquentiel | 28,4 ms | 1,78 | 2,25 |
| 4 | 1 000 | 250 | parallèle | 24,1 ms | 0,77 | 0,61 |
| 4 | 4 000 | 1 000 | séquentiel | 99,1 ms | 1,58 | 1,79 |
| 4 | 4 000 | 1 000 | parallèle | 62,5 ms | 0,67 | 0,72 |
| 4 | 16 000 | 4 000 | séquentiel | 386 ms | 0,91 | \~1,01 |
| 4 | 16 000 | 4 000 | parallèle | 213 ms | 0,74 | 0,76 |
| 8 | 2 000 | 250 | séquentiel | 56,6 ms | 1,68 | 2,29 |
| 8 | 2 000 | 250 | parallèle | 24,4 ms | 0,82 | 0,93 |
| 8 | 8 000 | 1 000 | séquentiel | 198 ms | 1,60 | 1,61 |
| 8 | 8 000 | 1 000 | parallèle | 65,1 ms | 1,15 | 1,23 |
| 8 | 32 000 | 4 000 | séquentiel | 763 ms | \~0,98 | \~1,01 |
| 8 | 32 000 | 4 000 | parallèle | 236 ms | \~1,02 | 1,08 |

![langmuir_multi/cn_banded_newton1: répartition de l'orchestrateur](orchestrator_langmuir_multi_cn_banded_newton1_dispatch.svg)

*Rapport parallèle / séquentiel de l'orchestrateur, par volume agrégé et mode interne.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | \~1,14 | 0,38 | 0,42 |
| 2 | 2 000 | 0,71 | 0,39 | 0,33 |
| 2 | 8 000 | 0,53 | 0,45 | 0,55 |
| 4 | 1 000 | 0,85 | 0,37 | 0,23 |
| 4 | 4 000 | 0,63 | 0,27 | 0,25 |
| 4 | 16 000 | 0,55 | 0,45 | 0,41 |
| 8 | 2 000 | 0,43 | 0,21 | 0,17 |
| 8 | 8 000 | 0,33 | 0,24 | 0,25 |
| 8 | 32 000 | 0,31 | 0,32 | 0,33 |

### `langmuir_multi/cn_banded_newton2`

![langmuir_multi/cn_banded_newton2: modes de répartition internes](orchestrator_langmuir_multi_cn_banded_newton2_inner.svg)

*Modes de répartition internes, par nœuds par domaine : chaque mode rapporté à `inner_seq`.*

| K | Volume | Nœuds par domaine | Orchestrateur | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 500 | 250 | séquentiel | 14,2 ms | 1,87 | 2,23 |
| 2 | 500 | 250 | parallèle | 11,6 ms | \~0,89 | \~1,05 |
| 2 | 2 000 | 1 000 | séquentiel | 49,7 ms | 1,74 | 1,87 |
| 2 | 2 000 | 1 000 | parallèle | 33 ms | 0,81 | 0,83 |
| 2 | 8 000 | 4 000 | séquentiel | 190 ms | 0,83 | \~1,01 |
| 2 | 8 000 | 4 000 | parallèle | 117 ms | 0,72 | \~0,95 |
| 4 | 1 000 | 250 | séquentiel | 28,2 ms | 1,67 | 2,41 |
| 4 | 1 000 | 250 | parallèle | 23,6 ms | 0,80 | 0,62 |
| 4 | 4 000 | 1 000 | séquentiel | 99,4 ms | 1,69 | 1,72 |
| 4 | 4 000 | 1 000 | parallèle | 61,6 ms | 0,68 | 0,74 |
| 4 | 16 000 | 4 000 | séquentiel | 381 ms | \~0,98 | 0,96 |
| 4 | 16 000 | 4 000 | parallèle | 210 ms | 0,76 | 0,79 |
| 8 | 2 000 | 250 | séquentiel | 57,1 ms | 1,87 | 2,22 |
| 8 | 2 000 | 250 | parallèle | 24,5 ms | 0,81 | 0,93 |
| 8 | 8 000 | 1 000 | séquentiel | 200 ms | 1,69 | 1,85 |
| 8 | 8 000 | 1 000 | parallèle | 65,5 ms | \~1,05 | 1,07 |
| 8 | 32 000 | 4 000 | séquentiel | 761 ms | \~1,00 | \~1,02 |
| 8 | 32 000 | 4 000 | parallèle | 236 ms | 1,10 | 1,06 |

![langmuir_multi/cn_banded_newton2: répartition de l'orchestrateur](orchestrator_langmuir_multi_cn_banded_newton2_dispatch.svg)

*Rapport parallèle / séquentiel de l'orchestrateur, par volume agrégé et mode interne.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 500 | 0,82 | 0,39 | 0,39 |
| 2 | 2 000 | 0,66 | 0,31 | 0,29 |
| 2 | 8 000 | 0,62 | 0,54 | 0,58 |
| 4 | 1 000 | 0,84 | 0,40 | 0,22 |
| 4 | 4 000 | 0,62 | 0,25 | 0,27 |
| 4 | 16 000 | 0,55 | 0,43 | 0,46 |
| 8 | 2 000 | 0,43 | 0,19 | 0,18 |
| 8 | 8 000 | 0,33 | 0,20 | 0,19 |
| 8 | 32 000 | 0,31 | 0,34 | 0,32 |

### `lahar_multifield/euler`

![lahar_multifield/euler: modes de répartition internes](orchestrator_lahar_multifield_euler_inner.svg)

*Modes de répartition internes, par nœuds par domaine : chaque mode rapporté à `inner_seq`.*

| K | Volume | Nœuds par domaine | Orchestrateur | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 1 000 | 500 | séquentiel | 934 µs | \~1,00 | 2,63 |
| 2 | 1 000 | 500 | parallèle | 1,05 ms | \~1,01 | 1,41 |
| 2 | 2 000 | 1 000 | séquentiel | 1,88 ms | 1,65 | 2,27 |
| 2 | 2 000 | 1 000 | parallèle | 2,09 ms | 0,79 | \~1,02 |
| 2 | 8 000 | 4 000 | séquentiel | 7,46 ms | 1,26 | 1,28 |
| 2 | 8 000 | 4 000 | parallèle | 5,05 ms | 0,76 | 0,89 |
| 4 | 2 000 | 500 | séquentiel | 1,89 ms | \~1,00 | 3,06 |
| 4 | 2 000 | 500 | parallèle | 1,45 ms | \~0,99 | 1,43 |
| 4 | 4 000 | 1 000 | séquentiel | 3,78 ms | 1,69 | 2,21 |
| 4 | 4 000 | 1 000 | parallèle | 2,74 ms | 0,82 | 1,10 |
| 4 | 16 000 | 4 000 | séquentiel | 15 ms | 1,35 | 1,36 |
| 4 | 16 000 | 4 000 | parallèle | 11,2 ms | 0,69 | 0,67 |
| 8 | 4 000 | 500 | séquentiel | 3,73 ms | 1,01 | 3,09 |
| 8 | 4 000 | 500 | parallèle | 1,73 ms | \~0,99 | 1,91 |
| 8 | 8 000 | 1 000 | séquentiel | 7,47 ms | 1,61 | 2,29 |
| 8 | 8 000 | 1 000 | parallèle | 3,18 ms | 0,96 | 1,51 |
| 8 | 32 000 | 4 000 | séquentiel | 29,9 ms | \~1,14 | 1,33 |
| 8 | 32 000 | 4 000 | parallèle | 18,7 ms | 1,09 | \~1,21 |

![lahar_multifield/euler: répartition de l'orchestrateur](orchestrator_lahar_multifield_euler_dispatch.svg)

*Rapport parallèle / séquentiel de l'orchestrateur, par volume agrégé et mode interne.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 1 000 | 1,12 | 1,13 | 0,60 |
| 2 | 2 000 | 1,11 | 0,53 | 0,50 |
| 2 | 8 000 | 0,68 | 0,41 | 0,47 |
| 4 | 2 000 | 0,77 | 0,76 | 0,36 |
| 4 | 4 000 | 0,72 | 0,35 | 0,36 |
| 4 | 16 000 | 0,75 | 0,38 | 0,37 |
| 8 | 4 000 | 0,46 | 0,45 | 0,29 |
| 8 | 8 000 | 0,43 | 0,25 | 0,28 |
| 8 | 32 000 | 0,63 | 0,60 | 0,57 |

### `lahar_lake_wave/euler`

![lahar_lake_wave/euler: modes de répartition internes](orchestrator_lahar_lake_wave_euler_inner.svg)

*Modes de répartition internes, par nœuds par domaine : chaque mode rapporté à `inner_seq`.*

| K | Volume | Nœuds par domaine | Orchestrateur | `inner_seq` | `inner_default` / `inner_seq` | `inner_par` / `inner_seq` |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 702 | 351 | séquentiel | 1,14 ms | 1,01 | 2,15 |
| 2 | 702 | 351 | parallèle | 939 µs | \~0,94 | 1,51 |
| 2 | 1 402 | 701 | séquentiel | 2,28 ms | \~1,00 | 1,63 |
| 2 | 1 402 | 701 | parallèle | 1,6 ms | 0,94 | 1,25 |
| 2 | 2 802 | 1 401 | séquentiel | 4,84 ms | 1,44 | 1,41 |
| 2 | 2 802 | 1 401 | parallèle | 2,86 ms | 0,88 | 1,09 |
| 2 | 5 602 | 2 801 | séquentiel | 9,08 ms | 1,23 | 1,21 |
| 2 | 5 602 | 2 801 | parallèle | 5,79 ms | 0,75 | 0,84 |
| 2 | 11 202 | 5 601 | séquentiel | 18 ms | 1,13 | 0,97 |
| 2 | 11 202 | 5 601 | parallèle | 13,8 ms | 0,59 | 0,57 |

![lahar_lake_wave/euler: répartition de l'orchestrateur](orchestrator_lahar_lake_wave_euler_dispatch.svg)

*Rapport parallèle / séquentiel de l'orchestrateur, par volume agrégé et mode interne.*

| K | Volume | `inner_seq` | `inner_default` | `inner_par` |
|---:|---:|---:|---:|---:|
| 2 | 702 | 0,83 | 0,77 | 0,58 |
| 2 | 1 402 | 0,70 | 0,66 | 0,54 |
| 2 | 2 802 | 0,59 | 0,36 | 0,46 |
| 2 | 5 602 | 0,64 | 0,39 | 0,44 |
| 2 | 11 202 | 0,77 | 0,40 | 0,45 |

<a name="limits-1"></a>
## Limites

- Un seul hôte et un seul run. Les chiffres bougent avec la machine (nombre et type de cœurs, bande passante mémoire, état thermique) et avec les conditions du run ; les rapports de la répartition à l'intérieur d'un pas y sont plus sensibles que les temps séquentiels.
- Des boucles de banc, pas des runs complets : voir [Lire un abaque](#reading-1).
- Les diagnostics du lahar mesurent un état synthétique ; un état de référence tiré de la littérature reste à trouver.
- Les cas de l'orchestrateur ne couvrent que l'Euler explicite et Crank–Nicolson. Ils ont vocation à s'étendre à la méthode de Runge–Kutta d'ordre 4 (RK4), à la formule de différentiation rétrograde d'ordre 2 (BDF2) et à l'Euler implicite ; Dormand–Prince 4(5) (DoPri45) reste à l'écart tant que l'orchestrateur n'accepte que des pas fixes.

<a name="regenerating-1"></a>
## Régénérer les abaques

Depuis la racine du dépôt, hôte au repos par ailleurs, depuis un terminal :

```text
cargo bench --bench oxiflow_parallel --all-features
python3 scripts/abaques.py --export target/abaques
```

`-- orchestrator/` après la première commande limite le run aux cas de l'orchestrateur. `scripts/abaques.py` lit les résultats que Criterion a enregistrés sous `target/criterion/` (`--source` pour lire un autre répertoire) et écrit `abaques.md` et les graphiques dans le répertoire d'export. Il a besoin de matplotlib et le tient à l'écart du projet : `uv run scripts/abaques.py …` lit les métadonnées intégrées au script ; sinon, le script crée son propre environnement virtuel sous `~/.cache/oxiflow/abaques-venv` au premier usage (module `venv`, paquet `python3-venv` sous Debian et Ubuntu).

Pour mettre à jour cette page : copier les graphiques à la racine du wiki, sous les noms que leur donne le script, et reprendre les tableaux de `abaques.md`.
