<a name="English"></a>
# Explicit solvers

🇬🇧 English | [🇫🇷 Français](#French)

An explicit integrator computes the next state from states it already knows: no equation is solved, each step is a fixed sequence of evaluations of $\mathbf{f}$. This page explains the family oxiflow's three explicit integrators belong to, Runge–Kutta methods, then how each of them — Forward Euler, RK4 and DoPri45 — is organised and run. The theory common to every integrator (order, stability, the CFL condition) is in [Temporal integration](Temporal-integration#English); [Numerical integrators](Numerical-integrators#English) introduces stability with a two-line example.

- [The subject: Runge–Kutta methods](#the-subject-rungekutta-methods)
- [Adapting the step: embedded pairs](#adapting-the-step-embedded-pairs)
- [Forward Euler](#forward-euler)
- [Fourth-order Runge–Kutta (RK4)](#fourth-order-rungekutta-rk4)
- [Dormand–Prince (DoPri45)](#dormandprince-dopri45)
- [Choosing an explicit integrator](#choosing-an-explicit-integrator)

---

## The subject: Runge–Kutta methods

### From the equation to an integral

After spatial discretisation, the problem is a system of ordinary differential equations: the state $\mathbf{u}$ gathers the unknowns of every node, and its rate of change is a function $\mathbf{f}$ of the state and of time,

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t)
```

Integrating both sides over one step, from $t^n$ to $`t^{n+1} = t^n + \Delta t`$, removes the derivative:

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \int_{t^n}^{t^{n+1}} \mathbf{f}(\mathbf{u}(t), t) \, dt
```

The formula is exact, but the integrand depends on the solution inside the step, which is precisely what is unknown. Every explicit method is a way of approximating that integral of the slope with what it can compute.

**A step-independent interval.** Write the instants of the step as $t = t^n + \theta \cdot \Delta t$, where $\theta$ runs from 0 at the start of the step to 1 at its end. Then $dt = \Delta t \cdot d\theta$ and

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \Delta t \cdot \int_0^1 \mathbf{f}(\mathbf{u}(t^n + \theta \cdot \Delta t), \; t^n + \theta \cdot \Delta t) \, d\theta
```

The integral now runs over $(0, 1)$ whatever the step and whatever the problem. Where to sample the slope and how to weigh the samples can therefore be decided once and for all: the positions $`c_i`$ in $(0, 1)$, called **nodes**, and the **weights** $`b_i`$ are pure numbers, without units, that do not depend on $\Delta t$.

### Quadrature: sampling the slope

Write $g(\theta)$ for the slope at the fraction $\theta$ of the step. A **quadrature rule** replaces the integral of $g$ by a weighted sum of a few of its values:

```math
\int_0^1 g(\theta) \, d\theta \approx \sum_{i=1}^{s} b_i \cdot g(c_i)
```

The classical rules are all Runge–Kutta weights in disguise:

| Rule | Nodes $`c_i`$ | Weights $`b_i`$ | Exact for polynomials of degree | Runge–Kutta counterpart |
|---|---|---|---|---|
| left rectangle | 0 | 1 | 0 | Forward Euler |
| midpoint | 1/2 | 1 | 1 | midpoint method (two stages) |
| trapezoid | 0, 1 | 1/2, 1/2 | 1 | Heun's method (two stages) |
| Simpson | 0, 1/2, 1 | 1/6, 4/6, 1/6 | 3 | RK4, the middle weight split between two stages: 1/3 + 1/3 |
| 3/8 rule | 0, 1/3, 2/3, 1 | 1/8, 3/8, 3/8, 1/8 | 3 | Kutta's 3/8 method |

![Four quadrature rules on the interval (0, 1)](rk-quadrature.svg)

**Exactness conditions.** A rule integrates the power $`\theta^{k-1}`$ exactly when the weighted sum of its values equals $`\int_0^1 \theta^{k-1} \cdot d\theta = 1/k`$, that is

```math
\sum_{i=1}^{s} b_i \cdot c_i^{k-1} = \frac{1}{k}
```

It is exact for every polynomial of degree up to $q$ when this holds for $k = 1, \dots, q + 1$. For $k = 1$ the condition reads $`\sum_i b_i = 1`$: the weights form an average.

These conditions are necessary for a Runge–Kutta method, not sufficient. A quadrature rule assumes the values $`g(c_i)`$ known, but the slope at $`t^n + c_i \cdot \Delta t`$ is $\mathbf{f}$ evaluated at the solution at that instant, which has not been computed yet.

### Predicting the intermediate values

A Runge–Kutta method predicts the solution at each node with the slopes it already has, the $`\mathbf{k}_j`$ of the earlier nodes, by a second quadrature over $`(0, c_i)`$:

```math
\mathbf{u}(t^n + c_i \cdot \Delta t) \approx \mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j
```

where $`\mathbf{u}^n`$ is the computed state at $t^n$ and the coefficients $`a_{ij}`$ are again pure numbers. The prediction is exact for a constant slope when the coefficients of a row add up to the length of the interval:

```math
\sum_{j=1}^{i-1} a_{ij} = c_i
```

the analogue of $`\sum_i b_i = 1`$ on $`(0, c_i)`$; all the methods of oxiflow satisfy it. A prediction exact for a slope that varies linearly would also need $`\sum_j a_{ij} \cdot c_j = c_i^2 / 2`$, and so on: quadratures nested inside the quadrature. An explicit method cannot make every prediction that accurate — the second stage has only $`\mathbf{k}_1`$, a left rectangle — so the actual conditions ask less: the errors of the predictions must cancel in the weighted sum. For instance the condition $`\sum_i b_i \cdot \sum_j a_{ij} \cdot c_j = 1/6`$, met below, is what $`\sum_i b_i \cdot c_i^2 / 2 = 1/6`$ would give if each prediction were exact to second order.

### General form and Butcher's tableau

A Runge–Kutta method with $s$ stages computes, for $i = 1, \dots, s$, the slope at the predicted value:

```math
\mathbf{k}_i = \mathbf{f}\left(\mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j, \; t^n + c_i \cdot \Delta t\right)
```

then combines the slopes with the weights:

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \sum_{i=1}^{s} b_i \cdot \mathbf{k}_i
```

Each stage only uses the stages before it ($`j = 1, \dots, i-1`$): this is what makes the method explicit.

These two formulas describe every Runge–Kutta method; what tells one method from another is only the set of numbers $`c_i`$, $`a_{ij}`$ and $`b_i`$. Butcher's tableau arranges them in a fixed grid:

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ |
|---|---|---|---|
| $`c_1 = 0`$ | | | |
| $`c_2`$ | $`a_{21}`$ | | |
| $`c_3`$ | $`a_{31}`$ | $`a_{32}`$ | |
| **weights** | $`b_1`$ | $`b_2`$ | $`b_3`$ |

The tableau *is* the method. Reading it row by row gives the stages; an integrator's code is a loop over its rows; and the properties of the method — its order, its stability — are computed from its entries alone, without running anything. The empty upper triangle, nothing on or above the diagonal, is the visual signature of an explicit method. Forward Euler is the one-row tableau $`c_1 = 0`$, $`b_1 = 1`$; the tableaux of RK4 and DoPri45 are given in their sections.

### Order conditions: two stages by Taylor expansion

A method has **order** $p$ when its step agrees with the exact solution up to the terms in $`\Delta t^p`$: the error of one step is then of the size of $`\Delta t^{p+1}`$, written $`O(\Delta t^{p+1})`$, and the error accumulated over a fixed interval of size $`\Delta t^p`$. The conditions on the tableau come from comparing the two **Taylor expansions**, the expansions of the exact solution and of the numerical step in powers of $\Delta t$.

**Scalar autonomous case.** Take a single unknown $u$ and a slope that does not depend on time, $u' = f(u)$, and write $f'$ for the derivative of $f$ with respect to $u$. The exact solution expands as

```math
u(t^n + \Delta t) = u + \Delta t \cdot u' + \frac{\Delta t^2}{2} \cdot u'' + O(\Delta t^3)
```

with $u' = f(u)$ and, differentiating once more, $u'' = f'(u) \cdot u' = f' \cdot f$, everything evaluated at $u = u^n$. A two-stage method computes $`k_1 = f(u^n)`$ and $`k_2 = f(u^n + \Delta t \cdot a_{21} \cdot k_1)`$. Expanding $f$ around $u^n$,

```math
k_2 = f + \Delta t \cdot a_{21} \cdot f' \cdot f + O(\Delta t^2)
```

so that the step gives

```math
u^{n+1} = u^n + \Delta t \cdot (b_1 + b_2) \cdot f + \Delta t^2 \cdot b_2 \cdot a_{21} \cdot f' \cdot f + O(\Delta t^3)
```

Matching the terms in $\Delta t$ and $`\Delta t^2`$ gives the two conditions of order 2:

```math
\left\{
\begin{aligned}
b_1 + b_2 &= 1 \\
b_2 \cdot a_{21} &= 1/2
\end{aligned}
\right.
```

**General case.** For a system with a slope that depends on time, $f$ becomes $\mathbf{f}(\mathbf{u}, t)$, and the derivative with respect to the state becomes the **Jacobian matrix** $`J = \partial \mathbf{f} / \partial \mathbf{u}`$, whose entry in row $i$ and column $j$ tells how component $i$ of $\mathbf{f}$ responds to a small change of component $j$ of $\mathbf{u}$. The second derivative of the solution has two parts, one from the explicit dependence on time and one through the state:

```math
\mathbf{u}'' = \frac{\partial \mathbf{f}}{\partial t} + J \cdot \mathbf{f}
```

The second stage, evaluated at $`t^n + c_2 \cdot \Delta t`$, expands as

```math
\mathbf{k}_2 = \mathbf{f} + \Delta t \cdot \left(c_2 \cdot \frac{\partial \mathbf{f}}{\partial t} + a_{21} \cdot J \cdot \mathbf{f}\right) + O(\Delta t^2)
```

and matching each part separately gives

```math
\left\{
\begin{aligned}
b_1 + b_2 &= 1 \\
b_2 \cdot c_2 &= 1/2 \\
b_2 \cdot a_{21} &= 1/2
\end{aligned}
\right.
```

The last two imply $`a_{21} = c_2`$: the row-sum condition of the previous section appears by itself as soon as $\mathbf{f}$ depends on time. The autonomous case cannot see the nodes, which is why the row sums are imposed when the conditions are derived there.

**The family of two-stage methods.** The three conditions leave one parameter free; with $`c_2 = \alpha`$,

```math
a_{21} = \alpha, \qquad b_2 = \frac{1}{2 \cdot \alpha}, \qquad b_1 = 1 - \frac{1}{2 \cdot \alpha}
```

| $\alpha$ | $`b_1`$ | $`b_2`$ | Method |
|---|---|---|---|
| 1/2 | 0 | 1 | midpoint method: one prediction at the middle, its slope alone |
| 2/3 | 1/4 | 3/4 | Ralston's method: the choice that makes the leading error term smallest |
| 1 | 1/2 | 1/2 | Heun's method: the trapezoid rule, with the end value predicted by Euler |

No choice reaches order 3. The term in $`\Delta t^3`$ of the exact solution contains $`f'^2 \cdot f`$, the slope seen through the derivative twice, which a second stage evaluated at a point predicted by $`k_1`$ alone cannot produce.

**How many conditions.** The same comparison at higher orders gives one condition per elementary derivative of the solution (Butcher's rooted trees): 1, 2, 4, 8 and 17 conditions in total for orders 1 to 5. Four stages are enough for order 4, but order 5 needs at least six.

### Four stages, order four

With four stages, order 4 requires the eight conditions below, $`a_{ij}`$ being zero for $j \ge i$. The first column tells where each condition comes from.

| Origin | Condition |
|---|---|
| quadrature, degree 0 | $`\sum_i b_i = 1`$ |
| quadrature, degree 1 | $`\sum_i b_i \cdot c_i = 1/2`$ |
| quadrature, degree 2 | $`\sum_i b_i \cdot c_i^2 = 1/3`$ |
| quadrature, degree 3 | $`\sum_i b_i \cdot c_i^3 = 1/4`$ |
| prediction, order 2 | $`\sum_{i,j} b_i \cdot a_{ij} \cdot c_j = 1/6`$ |
| prediction, order 2, weighted by the node | $`\sum_{i,j} b_i \cdot c_i \cdot a_{ij} \cdot c_j = 1/8`$ |
| prediction, order 3 | $`\sum_{i,j} b_i \cdot a_{ij} \cdot c_j^2 = 1/12`$ |
| prediction of a prediction | $`\sum_{i,j,k} b_i \cdot a_{ij} \cdot a_{jk} \cdot c_k = 1/24`$ |

**The last node is the end of the step.** The eight conditions, with the row sums, force $`c_4 = 1`$ (a classical result of Butcher, not derived here), and $`c_1 = 0`$ for every explicit method. In the last condition only one product is not zero, $`b_4 \cdot a_{43} \cdot a_{32} \cdot c_2 = 1/24`$, so none of these four numbers vanishes: the fourth stage uses the third, which uses the second.

**Simpson's nodes.** The inner nodes $`c_2`$ and $`c_3`$ can be chosen almost freely, each choice fixing all the other coefficients. Choosing them equal is a special case. The four quadrature conditions then bear on three distinct nodes, 0, $c$ and 1, and force $c = 1/2$ with Simpson's weights:

```math
b_1 = b_4 = \frac{1}{6}, \qquad b_2 + b_3 = \frac{2}{3}
```

One weight is left free; call it $`w = b_3`$. With $`c = (0, 1/2, 1/2, 1)`$, the two prediction conditions of order 2 read

```math
\left\{
\begin{aligned}
\frac{w \cdot a_{32}}{2} + \frac{a_{42} + a_{43}}{12} &= \frac{1}{6} \\
\frac{w \cdot a_{32}}{4} + \frac{a_{42} + a_{43}}{12} &= \frac{1}{8}
\end{aligned}
\right.
```

Their difference gives $`a_{32} = 1/(6 \cdot w)`$, then $`a_{42} + a_{43} = 1`$, hence $`a_{41} = 0`$ by the row sum $`c_4 = 1`$. The order-3 prediction condition is then met by itself: since $`c_2 = c_3`$, it is the first equation halved. The last condition, $`a_{43}/(72 \cdot w) = 1/24`$, gives $`a_{43}`$, and the row sums give the rest. The whole family is

```math
\left\{
\begin{aligned}
b_2 &= \frac{2}{3} - w, \qquad b_3 = w \\
a_{31} &= \frac{1}{2} - \frac{1}{6 \cdot w}, \qquad a_{32} = \frac{1}{6 \cdot w} \\
a_{41} &= 0, \qquad a_{42} = 1 - 3 \cdot w, \qquad a_{43} = 3 \cdot w
\end{aligned}
\right.
```

for any non-zero $w$; the eight conditions and the row sums have been checked on it in exact rational arithmetic.

**The classical choice, $w = 1/3$.** It gives $`a_{31} = 0`$, $`a_{32} = 1/2`$, $`a_{42} = 0`$, $`a_{43} = 1`$ and $`b_2 = b_3 = 1/3`$: each stage is predicted from the previous slope only, every other coefficient below the diagonal being zero. This is the tableau of the [RK4 section](#fourth-order-rungekutta-rk4), and the reason oxiflow uses it: the sparsest tableau of the family, the simplest code, and a stage needs only the previous one.

**The other classical choice: the 3/8 rule.** With distinct nodes $`c_2 = 1/3`$ and $`c_3 = 2/3`$, the quadrature conditions give the weights of the 3/8 rule, and the other conditions a single tableau:

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/3 | 1/3 | | | |
| 2/3 | −1/3 | 1 | | |
| 1 | 1 | −1 | 1 | |
| **weights $`b_j`$** | **1/8** | **3/8** | **3/8** | **1/8** |

Its error constant is slightly smaller, at the price of a denser tableau. oxiflow does not implement it.

### Stability: where the polynomial comes from

Apply one step to the test equation $u' = \lambda \cdot u$ of [Temporal integration](Temporal-integration#English), whose exact solution is multiplied by $`e^{\lambda \cdot \Delta t}`$ over a step, and write $z = \lambda \cdot \Delta t$. Every slope is then $\lambda$ times a predicted value. The first one is $`\Delta t \cdot k_1 = z \cdot u^n`$; the second, $`\Delta t \cdot k_2 = z \cdot (u^n + a_{21} \cdot \Delta t \cdot k_1) = z \cdot (1 + a_{21} \cdot z) \cdot u^n`$; each further stage multiplies the previous ones by $z$ once more. So $`\Delta t \cdot k_i`$ is $u^n$ times a polynomial in $z$ of degree $i$, and the weighted sum gives

```math
u^{n+1} = R(z) \cdot u^n, \qquad R(z) = 1 + \sum_{i=1}^{s} b_i \cdot \frac{\Delta t \cdot k_i}{u^n}
```

a polynomial in $z$ of degree at most $s$, entirely determined by the tableau: the **stability polynomial**. For Forward Euler, $R(z) = 1 + z$. For RK4, $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$: the first five terms of $`e^z`$, the exact factor — an order-4 method reproduces the exponential up to $z^4$. When the number of stages equals the order, up to four, $R(z)$ is that truncated exponential whatever the tableau: every member of the family above, and the 3/8 method, have the stability region of the classical RK4.

The numerical solution decays only where $`\lvert R(z) \rvert \le 1`$. A polynomial grows without bound when $\lvert z \rvert$ grows, so that region is always bounded: for a given problem ($\lambda$ fixed), $\Delta t$ must stay below a limit set by the fastest dynamics. This is why explicit methods are chosen for accuracy per unit of work, not for stiff problems.

For transport, that limit is the Courant–Friedrichs–Lewy condition: the Courant number $`C = v_{max} \cdot \Delta t / \Delta x`$, where $`v_{max}`$ is the speed of the fastest wave and $\Delta x$ the mesh spacing, must stay below a bound that depends on both the spatial scheme and the integrator. oxiflow's explicit integrators check it themselves, with a bound of 1 for all three ([DA-073](https://github.com/biface/oxiflow/issues/229)); the sections below say how.

### Other explicit methods

Runge–Kutta methods sample the slope inside the step. **Multistep methods** (Adams–Bashforth) reuse instead the slopes of the previous steps: one evaluation of $\mathbf{f}$ per step at any order, but a start-up procedure, a step size that is hard to change, and a past to keep. **Strong-stability-preserving** Runge–Kutta methods are built as averages of Forward Euler steps, so that a property a spatial scheme has under Forward Euler (no new extremum, a total variation that does not grow) survives at a higher order. oxiflow implements neither: its three explicit integrators are one-step methods, which the orchestrator and the operator splitting can call with a common step and no history.

## Adapting the step: embedded pairs

A fixed $\Delta t$ must suit the hardest moment of the whole run. An adaptive method chooses $\Delta t$ step by step, which requires an estimate of the error each step makes.

An **embedded pair** obtains that estimate almost for free: from the same stages $`\mathbf{k}_i`$, two sets of weights give two solutions of different orders, $p$ and $\hat{p} = p - 1$. Their difference

```math
\mathbf{e} = \Delta t \cdot \sum_{i=1}^{s} (b_i - \hat{b}_i) \cdot \mathbf{k}_i
```

estimates the local error of the lower-order solution, and is used as a conservative measure for the higher-order one that is actually kept (*local extrapolation*).

The estimate is measured against a tolerance mixing an absolute and a relative part, component by component, into one number $\text{err}$; the step is **accepted** if $\text{err} \le 1$ and **rejected** otherwise. In both cases the next step size follows from the way the error scales: since $\text{err}$ behaves like $\Delta t^{\hat{p}}$ to $\Delta t^{\hat{p}+1}$ depending on whether the error is counted per step or per unit of time, the classical update is

```math
\Delta t_{new} = \Delta t \cdot \text{safety} \cdot \text{err}^{-1/k}
```

with $k$ of the order of $\hat{p}$ and a safety factor below 1 to make a rejection unlikely. A *proportional-integral* (PI) controller also uses the previous error, which damps oscillations of the step size.

---

## Forward Euler

### Principle

The slope at the start of the step is assumed to hold over the whole step: the solution follows its tangent.

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

It is a one-stage Runge–Kutta method ($`b_1 = 1`$), the left rectangle rule, of order 1, with amplification factor $R(z) = 1 + z$: its stability region is the disk of centre $-1$ and radius $1$, which gives the CFL condition $`v \cdot \Delta t / \Delta x \le 1`$ for upwind transport at speed $v$ and $`\Delta t \le \Delta x^2 / (2 \cdot D)`$ for centred diffusion with coefficient $D$, $\Delta x$ being the mesh spacing.

![Forward Euler tangent-line step](euler-step.svg)

### How oxiflow runs it

```mermaid
flowchart LR
    A["calculators needed by the\nboundary conditions"] --> B["boundary conditions\napplied to u"]
    B --> C["remaining calculators"]
    C --> D["f = compute_physics(u)\nconstrained nodes held\nwave speed v_max of the model"]
    D --> L{"Δt ≤ Δx / v_max ?"}
    L -->|yes| E["u_next = u + Δt · f"]
    L -->|no| F["PreconditionFailed\nCourant number and limit"]
```

`ForwardEulerSolver` implements `Solver`, through the common fixed-step loop described in [Temporal integration](Temporal-integration#English), and `SteppableSolver::step`, with no past state (`history_depth() = 0`), which lets the orchestrator and the operator splitting use it. The state is a `ContextValue::ScalarField` or a `ContextValue::VectorField`. `IntegratorKind::Euler` labels it.

- **Cost:** one evaluation of $\mathbf{f}$ per step, the cheapest step of all; the price is in the number of steps, since the error only decreases linearly with $\Delta t$.
- **Stability:** checked by the solver for an advective term ([DA-073](https://github.com/biface/oxiflow/issues/229)). With $`v_{max}`$ the largest wave speed the model declares (`PhysicalModel::max_wave_speed`, evaluated on the state at the start of the step, in the context of the evaluation of $\mathbf{f}$) and $\Delta x$ the characteristic length of the mesh, `step()` refuses a step above $`\Delta x / v_{max}`$, before advancing, with `OxiflowError::PreconditionFailed` (context `"ForwardEulerSolver::step"`), the message giving the Courant number and the limit. The condition is necessary, not sufficient: with a centred flux, Forward Euler is unstable at any step in pure advection. A model that declares no speed is not checked, and the diffusive limit is never checked: there, $\Delta t$ remains the caller's choice. Under the orchestrator and the operator splitting, the check runs in `step()` with the step they impose.
- **Divergence:** the fixed-step loop checks every state; a non-finite value stops the run with `OxiflowError::SolverDivergence` and a `SimulationSnapshot` of the partial trajectory.

---

## Fourth-order Runge–Kutta (RK4)

### Principle

Four slopes are sampled: at the start, twice at the middle of the step (the second sample predicted with the first, the third with the second), and at the end; Simpson's weights combine them. It is the member $w = 1/3$ of the family derived in [Four stages, order four](#four-stages-order-four).

```math
\mathbf{k}_1 = \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\mathbf{k}_2 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_1, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_3 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_2, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_4 = \mathbf{f}(\mathbf{u}^n + \Delta t \cdot \mathbf{k}_3, \; t^n + \Delta t)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{6} \cdot (\mathbf{k}_1 + 2 \cdot \mathbf{k}_2 + 2 \cdot \mathbf{k}_3 + \mathbf{k}_4)
```

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/2 | 1/2 | | | |
| 1/2 | 0 | 1/2 | | |
| 1 | 0 | 0 | 1 | |
| **weights $`b_j`$** | **1/6** | **1/3** | **1/3** | **1/6** |

The weights satisfy the 8 order conditions up to order 4. The stability polynomial $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ covers the real axis down to about $-2.79$ and the imaginary axis up to about $\pm 2.83$, which also makes RK4 usable for centred transport, whose eigenvalues are imaginary.

![RK4 four-stage slope evaluation](rk4-stages.svg)

### How oxiflow runs it

```mermaid
flowchart TD
    A["k1 = f(u, t)\nboundary conditions applied to u\nwave speed v_max of the model"] --> L{"Δt ≤ Δx / v_max ?"}
    L -->|no| X["PreconditionFailed\nCourant number and limit"]
    L -->|yes| B["u2 = u + Δt/2 · k1\nboundary conditions applied to u2"]
    B --> C["k2 = f(u2, t + Δt/2)"]
    C --> D["u3 = u + Δt/2 · k2\nboundary conditions applied to u3"]
    D --> E["k3 = f(u3, t + Δt/2)"]
    E --> F["u4 = u + Δt · k3\nboundary conditions applied to u4"]
    F --> G["k4 = f(u4, t + Δt)"]
    G --> H["u_next = u + Δt/6 · (k1 + 2·k2 + 2·k3 + k4)"]
```

Every stage goes through the same contractual evaluation as Forward Euler, so the boundary conditions are applied to each intermediate state $`\mathbf{u}_2`$, $`\mathbf{u}_3`$, $`\mathbf{u}_4`$, at the time of its stage. The time seen by the calculators changes from stage to stage ($t$, $t + \Delta t/2$, $t + \Delta t/2$, $t + \Delta t$); the step size they see stays the outer $\Delta t$. The stage states and the final combination are computed with `ContextValue::add_scaled` and `ContextValue::linear_combination`, for scalar and vector states alike.

`RK4Solver` has the same structure as `ForwardEulerSolver`: `Solver` through the fixed-step loop, `SteppableSolver` with `history_depth() = 0`, label `IntegratorKind::RK4`.

- **Cost:** four evaluations of $\mathbf{f}$ and four boundary-condition applications per step, for an error divided by 16 when $\Delta t$ is halved; on a smooth problem, far fewer steps than Forward Euler for the same accuracy.
- **Stability:** as Forward Euler ([DA-073](https://github.com/biface/oxiflow/issues/229)): the wave speed is evaluated with the first stage, and `step()` refuses a step above $`\Delta x / v_{max}`$ before computing the other stages, with `OxiflowError::PreconditionFailed` (context `"RK4Solver::step"`). The limit of 1 on the Courant number is the necessary condition shared by the three explicit integrators; with an upwind flux, RK4 would tolerate about 1.4.
- **Divergence:** as Forward Euler, the loop stops on a non-finite value.

---

## Dormand–Prince (DoPri45)

### Principle

Dormand and Prince's 1980 pair has seven stages and two sets of weights: a solution of order 5, which is kept, and an embedded solution of order 4, used only through its difference with the first to estimate the error. The derivation is not reproduced here; it follows the path of the previous sections with more conditions and more freedom. Once the 17 conditions of order 5 and the 8 of order 4 are met, coefficients remain free. Dormand and Prince used them to make the leading error terms of the order-5 solution small, and to make the last row of the tableau equal to the weights of the order-5 solution: the seventh stage is then evaluated exactly at that solution (*first same as last*, FSAL), which needs no extra weighted sum.

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ | $`a_{i5}`$ | $`a_{i6}`$ |
|---|---|---|---|---|---|---|
| 0 | | | | | | |
| 1/5 | 1/5 | | | | | |
| 3/10 | 3/40 | 9/40 | | | | |
| 4/5 | 44/45 | −56/15 | 32/9 | | | |
| 8/9 | 19372/6561 | −25360/2187 | 64448/6561 | −212/729 | | |
| 1 | 9017/3168 | −355/33 | 46732/5247 | 49/176 | −5103/18656 | |
| 1 | 35/384 | 0 | 500/1113 | 125/192 | −2187/6784 | 11/84 |

| Weights | $`b_1`$ | $`b_2`$ | $`b_3`$ | $`b_4`$ | $`b_5`$ | $`b_6`$ | $`b_7`$ |
|---|---|---|---|---|---|---|---|
| order 5, kept | 35/384 | 0 | 500/1113 | 125/192 | −2187/6784 | 11/84 | 0 |
| order 4, embedded | 5179/57600 | 0 | 7571/16695 | 393/640 | −92097/339200 | 187/2100 | 1/40 |

The order-5 weights repeat the last row (FSAL). `solver::methods::dopri45` writes the coefficients as fractions, with the differences $`b_i - \hat{b}_i`$ used by the error estimate; its tests evaluate the order conditions on the constants themselves: the kept weights meet all 17 conditions up to order 5, the embedded ones the 8 conditions up to order 4 and miss order 5, as the lower member of a pair should, and every row sum equals its node.

**Error norm.** For each component $i$ of the state (every node, and every component of a vector state),

```math
\text{err} = \sqrt{\frac{1}{n} \cdot \sum_{i=1}^{n} \left(\frac{e_i}{\text{atol} + \text{rtol} \cdot \lvert y_i \rvert}\right)^2}
```

where $n$ is the number of components, $y$ the order-5 solution, $e$ the error estimate, and $\text{atol}$, $\text{rtol}$ the absolute and relative tolerances; the step is accepted if $\text{err} \le 1$.

**Step-size controller.** The next step size follows a PI controller (Gustafsson):

```math
\Delta t_{new} = \Delta t \cdot \text{clamp}\left(0.9 \cdot \text{err}^{-\beta_1} \cdot \text{err}_{prev}^{\beta_2}, \; 0.2, \; 5\right), \qquad \beta_1 = \frac{0.7}{4}, \quad \beta_2 = \frac{0.4}{4}
```

with the order of the error estimate, 4, in the exponents, and $\text{clamp}$ keeping the factor between 0.2 and 5. On the first step, without a previous error, it falls back to the proportional rule $`\Delta t \cdot 0.9 \cdot \text{err}^{-1/4}`$. The result is then kept between $`\Delta t_{min}`$ and $`\Delta t_{max}`$.

![Adaptive step size shrinking with curvature](dopri45-adaptive.svg)

### How oxiflow runs it

DoPri45 is configured with `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` and refuses a fixed step. It runs its own loop:

```mermaid
flowchart TD
    A["local_dt = min(dt, t_end − t)"] --> S["k1 = f(u, t)\nwave speed v_max of the model"]
    S --> L{"local_dt > Δx / v_max ?"}
    L -->|yes| M["local_dt = Δx / v_max\ncfl_limited_steps + 1\nk1 evaluated again"]
    L -->|no| B
    M --> B["stages 2 to 7\norder-5 solution y and error estimate e"]
    B --> C["err = RMS norm of e\nscaled by atol + rtol·abs(y)"]
    C --> D{"err ≤ 1 ?"}
    D -->|yes| E["u = y, t = t + local_dt\nboundary conditions, check_finite"]
    E --> F["dt = PI controller\nsave every save_every accepted steps"]
    F --> G{"t reached t_end ?"}
    G -->|no| A
    G -->|yes| H["SimulationResult\naccepted, rejected and limited steps in metadata"]
    D -->|no| I["local_dt = controller suggestion\nk1 evaluated again"]
    I --> J{"50 rejections in a row\nor suggestion ≤ dt_min ?"}
    J -->|no| B
    J -->|yes| K["divergence snapshot, on_divergence()\nOxiflowError::SolverDivergence"]
```

- **Advective limit** ([DA-073](https://github.com/biface/oxiflow/issues/229)): at the start of each step, the wave speed $`v_{max}`$ the model declares is evaluated on the state with the first stage. A trial step above $`\Delta x / v_{max}`$ is shortened to that value before the other stages, and the first stage is evaluated again, since its context carried the longer step. Such a step is not a rejection: it is counted under the metadata key `solver.cfl_limited_steps`, at most once per step, since a rejection only shortens the step further. The limit holds below `dt_min` too: `dt_min` bounds the steps the controller may choose to meet the tolerance, while the limit is a stability bound. Below the limit, the run is the same, bit for bit, as without the check. A count close to `solver.accepted_steps` means that stability, not the tolerance, sets the step: an implicit integrator is then likely the better choice.
- **Landing on `t_end`:** the last step is shortened so that the run ends exactly at `t_end`.
- **Cost:** seven evaluations of $\mathbf{f}$ per attempted step, accepted or rejected, plus one when the step is shortened to the advective limit. The seventh slope is not reused as the first slope of the next step, so FSAL saves the weighted sum but not an evaluation. Rejected steps are pure overhead, which the safety factor keeps rare.
- **Divergence:** two paths, both ending in `OxiflowError::SolverDivergence` with a `SimulationSnapshot` of the partial trajectory: a non-finite accepted state, or a step that cannot meet the tolerance (50 rejections in a row, or a suggested step at or below `dt_min`).
- **Result:** `n_steps` counts accepted steps; the metadata keys `solver.accepted_steps`, `solver.rejected_steps` and `solver.cfl_limited_steps` give the three counts; `save_every` counts accepted steps.

`DoPri45Solver` implements `Solver` only: its step size is its own, while the orchestrator and the operator splitting impose a common $\Delta t$ ([DA-031](https://github.com/biface/oxiflow/issues/82)), so it cannot be one of their sub-integrators. The controller, `StepSizeController` (`solver::methods::step_control`), is public and knows nothing of Runge–Kutta methods: it takes an error, returns accept or reject and the next step size, and could serve another adaptive integrator. `IntegratorKind::DoPri45` labels it.

---

## Choosing an explicit integrator

| Situation | Integrator |
|---|---|
| Quick exploration, first-order spatial scheme, very cheap $\mathbf{f}$ | Forward Euler |
| Smooth solution, fixed $\Delta t$ wanted (comparison, coupling, splitting) | RK4 |
| Solution with fast and slow phases, accuracy target rather than a $\Delta t$ | DoPri45 |
| Stiff problem: diffusion on a fine mesh, fast kinetics | none — see [Implicit solvers](Implicit-solvers#English) |
| Transport whose step is set by the Courant limit rather than by accuracy (many `solver.cfl_limited_steps`) | none — an implicit integrator runs at any Courant number |

---

<a name="French"></a>
# Solveurs explicites

[🇬🇧 English](#English) | 🇫🇷 Français

Un intégrateur explicite calcule l'état suivant à partir d'états qu'il connaît déjà : aucune équation n'est résolue, chaque pas est une suite fixe d'évaluations de $\mathbf{f}$. Cette page explique la famille à laquelle appartiennent les trois intégrateurs explicites d'oxiflow, les méthodes de Runge–Kutta, puis comment chacun d'eux — Euler explicite, RK4 et DoPri45 — est organisé et exécuté. La théorie commune à tous les intégrateurs (ordre, stabilité, condition CFL) se trouve dans [Intégration temporelle](Temporal-integration#French) ; [Intégration et solveurs numériques](Numerical-integrators#French) introduit la stabilité sur un exemple en deux lignes.

- [Le sujet : les méthodes de Runge–Kutta](#le-sujet--les-méthodes-de-rungekutta)
- [Adapter le pas : les paires emboîtées](#adapter-le-pas--les-paires-emboîtées)
- [Euler explicite](#euler-explicite)
- [Runge–Kutta d'ordre quatre (RK4)](#rungekutta-dordre-quatre-rk4)
- [Dormand–Prince (DoPri45)](#dormandprince-dopri45-1)
- [Choisir un intégrateur explicite](#choisir-un-intégrateur-explicite)

---

## Le sujet : les méthodes de Runge–Kutta

### De l'équation à une intégrale

Après discrétisation en espace, le problème est un système d'équations différentielles ordinaires : l'état $\mathbf{u}$ rassemble les inconnues de tous les nœuds, et sa vitesse de variation est une fonction $\mathbf{f}$ de l'état et du temps,

```math
\frac{d\mathbf{u}}{dt} = \mathbf{f}(\mathbf{u}, t)
```

Intégrer les deux membres sur un pas, de $t^n$ à $`t^{n+1} = t^n + \Delta t`$, fait disparaître la dérivée :

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \int_{t^n}^{t^{n+1}} \mathbf{f}(\mathbf{u}(t), t) \, dt
```

La formule est exacte, mais l'intégrande dépend de la solution à l'intérieur du pas, précisément ce que l'on ne connaît pas. Toute méthode explicite est une façon d'approcher cette intégrale de la pente avec ce qu'elle sait calculer.

**Un intervalle indépendant du pas.** Écrivons les instants du pas $t = t^n + \theta \cdot \Delta t$, où $\theta$ va de 0 au début du pas à 1 à sa fin. Alors $dt = \Delta t \cdot d\theta$ et

```math
\mathbf{u}(t^{n+1}) = \mathbf{u}(t^n) + \Delta t \cdot \int_0^1 \mathbf{f}(\mathbf{u}(t^n + \theta \cdot \Delta t), \; t^n + \theta \cdot \Delta t) \, d\theta
```

L'intégrale porte désormais sur $(0, 1)$, quels que soient le pas et le problème. Où échantillonner la pente et comment pondérer les échantillons peut donc se décider une fois pour toutes : les positions $`c_i`$ dans $(0, 1)$, appelées **nœuds**, et les **poids** $`b_i`$ sont des nombres purs, sans unité, qui ne dépendent pas de $\Delta t$.

### Quadrature : échantillonner la pente

Notons $g(\theta)$ la pente à la fraction $\theta$ du pas. Une **formule de quadrature** remplace l'intégrale de $g$ par une somme pondérée de quelques-unes de ses valeurs :

```math
\int_0^1 g(\theta) \, d\theta \approx \sum_{i=1}^{s} b_i \cdot g(c_i)
```

Les formules classiques sont toutes des poids de Runge–Kutta qui ne disent pas leur nom :

| Formule | Nœuds $`c_i`$ | Poids $`b_i`$ | Exacte pour les polynômes de degré | Pendant Runge–Kutta |
|---|---|---|---|---|
| rectangle à gauche | 0 | 1 | 0 | Euler explicite |
| point milieu | 1/2 | 1 | 1 | méthode du point milieu (deux étages) |
| trapèzes | 0, 1 | 1/2, 1/2 | 1 | méthode de Heun (deux étages) |
| Simpson | 0, 1/2, 1 | 1/6, 4/6, 1/6 | 3 | RK4, le poids du milieu partagé entre deux étages : 1/3 + 1/3 |
| règle des 3/8 | 0, 1/3, 2/3, 1 | 1/8, 3/8, 3/8, 1/8 | 3 | méthode des 3/8 de Kutta |

![Quatre formules de quadrature sur l'intervalle (0, 1)](rk-quadrature.svg)

**Conditions d'exactitude.** Une formule intègre exactement la puissance $`\theta^{k-1}`$ quand la somme pondérée de ses valeurs vaut $`\int_0^1 \theta^{k-1} \cdot d\theta = 1/k`$, c'est-à-dire

```math
\sum_{i=1}^{s} b_i \cdot c_i^{k-1} = \frac{1}{k}
```

Elle est exacte pour tout polynôme de degré au plus $q$ quand cette égalité vaut pour $k = 1, \dots, q + 1$. Pour $k = 1$, la condition s'écrit $`\sum_i b_i = 1`$ : les poids forment une moyenne.

Ces conditions sont nécessaires pour une méthode de Runge–Kutta, pas suffisantes. Une formule de quadrature suppose connues les valeurs $`g(c_i)`$, mais la pente à $`t^n + c_i \cdot \Delta t`$ est $\mathbf{f}$ évaluée en la solution à cet instant, qui n'a pas encore été calculée.

### Prédire les valeurs intermédiaires

Une méthode de Runge–Kutta prédit la solution en chaque nœud avec les pentes dont elle dispose déjà, les $`\mathbf{k}_j`$ des nœuds précédents, par une seconde quadrature sur $`(0, c_i)`$ :

```math
\mathbf{u}(t^n + c_i \cdot \Delta t) \approx \mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j
```

où $`\mathbf{u}^n`$ est l'état calculé à $t^n$ et où les coefficients $`a_{ij}`$ sont, eux aussi, des nombres purs. La prédiction est exacte pour une pente constante quand les coefficients d'une ligne ont pour somme la longueur de l'intervalle :

```math
\sum_{j=1}^{i-1} a_{ij} = c_i
```

l'analogue de $`\sum_i b_i = 1`$ sur $`(0, c_i)`$ ; toutes les méthodes d'oxiflow la vérifient. Une prédiction exacte pour une pente qui varie linéairement demanderait aussi $`\sum_j a_{ij} \cdot c_j = c_i^2 / 2`$, et ainsi de suite : des quadratures imbriquées dans la quadrature. Une méthode explicite ne peut pas rendre chaque prédiction aussi précise — le deuxième étage ne dispose que de $`\mathbf{k}_1`$, un rectangle à gauche —, si bien que les vraies conditions demandent moins : les erreurs des prédictions doivent se compenser dans la somme pondérée. Par exemple, la condition $`\sum_i b_i \cdot \sum_j a_{ij} \cdot c_j = 1/6`$, rencontrée plus bas, est ce que donnerait $`\sum_i b_i \cdot c_i^2 / 2 = 1/6`$ si chaque prédiction était exacte au second ordre.

### Forme générale et tableau de Butcher

Une méthode de Runge–Kutta à $s$ étages calcule, pour $i = 1, \dots, s$, la pente en la valeur prédite :

```math
\mathbf{k}_i = \mathbf{f}\left(\mathbf{u}^n + \Delta t \cdot \sum_{j=1}^{i-1} a_{ij} \cdot \mathbf{k}_j, \; t^n + c_i \cdot \Delta t\right)
```

puis combine les pentes avec les poids :

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \sum_{i=1}^{s} b_i \cdot \mathbf{k}_i
```

Chaque étage n'utilise que les étages qui le précèdent ($`j = 1, \dots, i-1`$) : c'est ce qui rend la méthode explicite.

Ces deux formules décrivent toutes les méthodes de Runge–Kutta ; ce qui distingue une méthode d'une autre n'est que l'ensemble des nombres $`c_i`$, $`a_{ij}`$ et $`b_i`$. Le tableau de Butcher les range dans une grille fixe :

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ |
|---|---|---|---|
| $`c_1 = 0`$ | | | |
| $`c_2`$ | $`a_{21}`$ | | |
| $`c_3`$ | $`a_{31}`$ | $`a_{32}`$ | |
| **poids** | $`b_1`$ | $`b_2`$ | $`b_3`$ |

Le tableau *est* la méthode. Le lire ligne par ligne donne les étages ; le code d'un intégrateur est une boucle sur ses lignes ; et les propriétés de la méthode — son ordre, sa stabilité — se calculent à partir de ses seules entrées, sans rien exécuter. Le triangle supérieur vide, rien sur ni au-dessus de la diagonale, est la signature visuelle d'une méthode explicite. Euler explicite est le tableau à une ligne $`c_1 = 0`$, $`b_1 = 1`$ ; les tableaux de RK4 et de DoPri45 sont donnés dans leurs sections.

### Conditions d'ordre : deux étages par développement de Taylor

Une méthode est d'**ordre** $p$ quand son pas coïncide avec la solution exacte jusqu'aux termes en $`\Delta t^p`$ : l'erreur d'un pas est alors de la taille de $`\Delta t^{p+1}`$, notée $`O(\Delta t^{p+1})`$, et l'erreur accumulée sur un intervalle fixé de la taille de $`\Delta t^p`$. Les conditions sur le tableau viennent de la comparaison des deux **développements de Taylor**, ceux de la solution exacte et du pas numérique en puissances de $\Delta t$.

**Cas scalaire autonome.** Prenons une seule inconnue $u$ et une pente qui ne dépend pas du temps, $u' = f(u)$, et notons $f'$ la dérivée de $f$ par rapport à $u$. La solution exacte se développe en

```math
u(t^n + \Delta t) = u + \Delta t \cdot u' + \frac{\Delta t^2}{2} \cdot u'' + O(\Delta t^3)
```

avec $u' = f(u)$ et, en dérivant une fois de plus, $u'' = f'(u) \cdot u' = f' \cdot f$, le tout évalué en $u = u^n$. Une méthode à deux étages calcule $`k_1 = f(u^n)`$ et $`k_2 = f(u^n + \Delta t \cdot a_{21} \cdot k_1)`$. En développant $f$ autour de $u^n$,

```math
k_2 = f + \Delta t \cdot a_{21} \cdot f' \cdot f + O(\Delta t^2)
```

si bien que le pas donne

```math
u^{n+1} = u^n + \Delta t \cdot (b_1 + b_2) \cdot f + \Delta t^2 \cdot b_2 \cdot a_{21} \cdot f' \cdot f + O(\Delta t^3)
```

Identifier les termes en $\Delta t$ et en $`\Delta t^2`$ donne les deux conditions de l'ordre deux :

```math
\left\{
\begin{aligned}
b_1 + b_2 &= 1 \\
b_2 \cdot a_{21} &= 1/2
\end{aligned}
\right.
```

**Cas général.** Pour un système dont la pente dépend du temps, $f$ devient $\mathbf{f}(\mathbf{u}, t)$, et la dérivée par rapport à l'état devient la **matrice jacobienne** $`J = \partial \mathbf{f} / \partial \mathbf{u}`$, dont le terme de la ligne $i$ et de la colonne $j$ dit comment la composante $i$ de $\mathbf{f}$ répond à une petite variation de la composante $j$ de $\mathbf{u}$. La dérivée seconde de la solution a deux parts, l'une due à la dépendance explicite en temps, l'autre passant par l'état :

```math
\mathbf{u}'' = \frac{\partial \mathbf{f}}{\partial t} + J \cdot \mathbf{f}
```

Le deuxième étage, évalué à $`t^n + c_2 \cdot \Delta t`$, se développe en

```math
\mathbf{k}_2 = \mathbf{f} + \Delta t \cdot \left(c_2 \cdot \frac{\partial \mathbf{f}}{\partial t} + a_{21} \cdot J \cdot \mathbf{f}\right) + O(\Delta t^2)
```

et l'identification de chaque part donne

```math
\left\{
\begin{aligned}
b_1 + b_2 &= 1 \\
b_2 \cdot c_2 &= 1/2 \\
b_2 \cdot a_{21} &= 1/2
\end{aligned}
\right.
```

Les deux dernières entraînent $`a_{21} = c_2`$ : la condition de somme des lignes de la section précédente apparaît d'elle-même dès que $\mathbf{f}$ dépend du temps. Le cas autonome ne voit pas les nœuds ; c'est pourquoi on impose les sommes des lignes quand on y établit les conditions.

**La famille des méthodes à deux étages.** Les trois conditions laissent un paramètre libre ; avec $`c_2 = \alpha`$,

```math
a_{21} = \alpha, \qquad b_2 = \frac{1}{2 \cdot \alpha}, \qquad b_1 = 1 - \frac{1}{2 \cdot \alpha}
```

| $\alpha$ | $`b_1`$ | $`b_2`$ | Méthode |
|---|---|---|---|
| 1/2 | 0 | 1 | point milieu : une prédiction au milieu, sa pente seule |
| 2/3 | 1/4 | 3/4 | méthode de Ralston : le choix qui rend le terme d'erreur principal le plus petit |
| 1 | 1/2 | 1/2 | méthode de Heun : la formule des trapèzes, la valeur de fin prédite par Euler |

Aucun choix n'atteint l'ordre trois. Le terme en $`\Delta t^3`$ de la solution exacte contient $`f'^2 \cdot f`$, la pente vue deux fois à travers la dérivée, qu'un deuxième étage évalué en un point prédit par $`k_1`$ seul ne peut pas produire.

**Combien de conditions.** La même comparaison aux ordres supérieurs donne une condition par dérivée élémentaire de la solution (les arbres enracinés de Butcher) : 1, 2, 4, 8 et 17 conditions au total pour les ordres un à cinq. Quatre étages suffisent pour l'ordre quatre, mais l'ordre cinq en demande au moins six.

### Quatre étages, ordre quatre

Avec quatre étages, l'ordre quatre demande les huit conditions ci-dessous, $`a_{ij}`$ étant nul pour $j \ge i$. La première colonne dit d'où vient chaque condition.

| Origine | Condition |
|---|---|
| quadrature, degré 0 | $`\sum_i b_i = 1`$ |
| quadrature, degré 1 | $`\sum_i b_i \cdot c_i = 1/2`$ |
| quadrature, degré 2 | $`\sum_i b_i \cdot c_i^2 = 1/3`$ |
| quadrature, degré 3 | $`\sum_i b_i \cdot c_i^3 = 1/4`$ |
| prédiction, ordre deux | $`\sum_{i,j} b_i \cdot a_{ij} \cdot c_j = 1/6`$ |
| prédiction, ordre deux, pondérée par le nœud | $`\sum_{i,j} b_i \cdot c_i \cdot a_{ij} \cdot c_j = 1/8`$ |
| prédiction, ordre trois | $`\sum_{i,j} b_i \cdot a_{ij} \cdot c_j^2 = 1/12`$ |
| prédiction d'une prédiction | $`\sum_{i,j,k} b_i \cdot a_{ij} \cdot a_{jk} \cdot c_k = 1/24`$ |

**Le dernier nœud est la fin du pas.** Les huit conditions, avec les sommes des lignes, imposent $`c_4 = 1`$ (un résultat classique de Butcher, non démontré ici), et $`c_1 = 0`$ pour toute méthode explicite. Dans la dernière condition, un seul produit n'est pas nul, $`b_4 \cdot a_{43} \cdot a_{32} \cdot c_2 = 1/24`$ : aucun de ces quatre nombres ne s'annule, le quatrième étage utilise le troisième, qui utilise le deuxième.

**Les nœuds de Simpson.** Les nœuds intérieurs $`c_2`$ et $`c_3`$ se choisissent presque librement, chaque choix fixant tous les autres coefficients. Les prendre égaux est un cas particulier. Les quatre conditions de quadrature portent alors sur trois nœuds distincts, 0, $c$ et 1, et imposent $c = 1/2$ avec les poids de Simpson :

```math
b_1 = b_4 = \frac{1}{6}, \qquad b_2 + b_3 = \frac{2}{3}
```

Un poids reste libre ; notons-le $`w = b_3`$. Avec $`c = (0, 1/2, 1/2, 1)`$, les deux conditions de prédiction d'ordre deux s'écrivent

```math
\left\{
\begin{aligned}
\frac{w \cdot a_{32}}{2} + \frac{a_{42} + a_{43}}{12} &= \frac{1}{6} \\
\frac{w \cdot a_{32}}{4} + \frac{a_{42} + a_{43}}{12} &= \frac{1}{8}
\end{aligned}
\right.
```

Leur différence donne $`a_{32} = 1/(6 \cdot w)`$, puis $`a_{42} + a_{43} = 1`$, d'où $`a_{41} = 0`$ par la somme de la ligne, $`c_4 = 1`$. La condition de prédiction d'ordre trois est alors satisfaite d'elle-même : puisque $`c_2 = c_3`$, c'est la première équation divisée par deux. La dernière condition, $`a_{43}/(72 \cdot w) = 1/24`$, donne $`a_{43}`$, et les sommes des lignes donnent le reste. La famille entière s'écrit

```math
\left\{
\begin{aligned}
b_2 &= \frac{2}{3} - w, \qquad b_3 = w \\
a_{31} &= \frac{1}{2} - \frac{1}{6 \cdot w}, \qquad a_{32} = \frac{1}{6 \cdot w} \\
a_{41} &= 0, \qquad a_{42} = 1 - 3 \cdot w, \qquad a_{43} = 3 \cdot w
\end{aligned}
\right.
```

pour tout $w$ non nul ; les huit conditions et les sommes des lignes y ont été vérifiées en calcul exact sur les rationnels.

**Le choix classique, $w = 1/3$.** Il donne $`a_{31} = 0`$, $`a_{32} = 1/2`$, $`a_{42} = 0`$, $`a_{43} = 1`$ et $`b_2 = b_3 = 1/3`$ : chaque étage est prédit à partir de la seule pente précédente, tous les autres coefficients sous la diagonale étant nuls. C'est le tableau de la [section RK4](#rungekutta-dordre-quatre-rk4), et la raison pour laquelle oxiflow l'utilise : le tableau le plus creux de la famille, le code le plus simple, et un étage n'a besoin que du précédent.

**L'autre choix classique : la règle des 3/8.** Avec des nœuds distincts $`c_2 = 1/3`$ et $`c_3 = 2/3`$, les conditions de quadrature donnent les poids de la règle des 3/8, et les autres conditions un tableau unique :

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/3 | 1/3 | | | |
| 2/3 | −1/3 | 1 | | |
| 1 | 1 | −1 | 1 | |
| **poids $`b_j`$** | **1/8** | **3/8** | **3/8** | **1/8** |

Sa constante d'erreur est un peu plus petite, au prix d'un tableau plus dense. oxiflow ne l'implémente pas.

### Stabilité : d'où vient le polynôme

Appliquons un pas à l'équation test $u' = \lambda \cdot u$ d'[Intégration temporelle](Temporal-integration#French), dont la solution exacte est multipliée par $`e^{\lambda \cdot \Delta t}`$ sur un pas, et notons $z = \lambda \cdot \Delta t$. Chaque pente vaut alors $\lambda$ fois une valeur prédite. La première donne $`\Delta t \cdot k_1 = z \cdot u^n`$ ; la deuxième, $`\Delta t \cdot k_2 = z \cdot (u^n + a_{21} \cdot \Delta t \cdot k_1) = z \cdot (1 + a_{21} \cdot z) \cdot u^n`$ ; chaque étage suivant multiplie les précédents une fois de plus par $z$. Ainsi $`\Delta t \cdot k_i`$ vaut $u^n$ fois un polynôme en $z$ de degré $i$, et la somme pondérée donne

```math
u^{n+1} = R(z) \cdot u^n, \qquad R(z) = 1 + \sum_{i=1}^{s} b_i \cdot \frac{\Delta t \cdot k_i}{u^n}
```

un polynôme en $z$ de degré au plus $s$, entièrement déterminé par le tableau : le **polynôme de stabilité**. Pour Euler explicite, $R(z) = 1 + z$. Pour RK4, $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ : les cinq premiers termes de $`e^z`$, le facteur exact — une méthode d'ordre quatre reproduit l'exponentielle jusqu'à $z^4$. Quand le nombre d'étages égale l'ordre, jusqu'à quatre, $R(z)$ est cette exponentielle tronquée quel que soit le tableau : tous les membres de la famille ci-dessus, et la méthode des 3/8, ont la région de stabilité de RK4 classique.

La solution numérique ne décroît que là où $`\lvert R(z) \rvert \le 1`$. Un polynôme croît sans borne quand $\lvert z \rvert$ grandit : cette région est donc toujours bornée, et pour un problème donné ($\lambda$ fixé), $\Delta t$ doit rester sous une limite fixée par la dynamique la plus rapide. C'est pourquoi les méthodes explicites se choisissent pour leur précision par unité de travail, pas pour les problèmes raides.

Pour le transport, cette limite est la condition de Courant–Friedrichs–Lewy : le nombre de Courant $`C = v_{max} \cdot \Delta t / \Delta x`$, où $`v_{max}`$ est la vitesse de l'onde la plus rapide et $\Delta x$ le pas du maillage, doit rester sous une borne qui dépend à la fois du schéma spatial et de l'intégrateur. Les intégrateurs explicites d'oxiflow la vérifient eux-mêmes, avec une borne de 1 pour les trois ([DA-073](https://github.com/biface/oxiflow/issues/229)) ; les sections ci-dessous disent comment.

### Autres méthodes explicites

Les méthodes de Runge–Kutta échantillonnent la pente à l'intérieur du pas. Les **méthodes multipas** (Adams–Bashforth) réutilisent au contraire les pentes des pas précédents : une évaluation de $\mathbf{f}$ par pas quel que soit l'ordre, mais une procédure de démarrage, un pas difficile à changer et un passé à conserver. Les méthodes de Runge–Kutta **qui préservent la stabilité forte** (*strong-stability-preserving*) sont construites comme des moyennes de pas d'Euler explicite, pour qu'une propriété qu'un schéma spatial a sous Euler explicite (pas de nouvel extremum, une variation totale qui ne croît pas) survive à un ordre plus élevé. oxiflow n'implémente ni les unes ni les autres : ses trois intégrateurs explicites sont des méthodes à un pas, que l'orchestrateur et la séparation d'opérateurs peuvent appeler avec un pas commun et sans historique.

## Adapter le pas : les paires emboîtées

Un $\Delta t$ fixe doit convenir au moment le plus difficile de tout le calcul. Une méthode adaptative choisit $\Delta t$ pas à pas, ce qui demande une estimation de l'erreur commise à chaque pas.

Une **paire emboîtée** obtient cette estimation presque gratuitement : à partir des mêmes étages $`\mathbf{k}_i`$, deux jeux de poids donnent deux solutions d'ordres différents, $p$ et $\hat{p} = p - 1$. Leur différence

```math
\mathbf{e} = \Delta t \cdot \sum_{i=1}^{s} (b_i - \hat{b}_i) \cdot \mathbf{k}_i
```

estime l'erreur locale de la solution d'ordre inférieur, et sert de mesure prudente pour la solution d'ordre supérieur, qui est celle que l'on garde (*extrapolation locale*).

L'estimation est rapportée à une tolérance qui mêle une part absolue et une part relative, composante par composante, en un seul nombre $\text{err}$ ; le pas est **accepté** si $\text{err} \le 1$ et **rejeté** sinon. Dans les deux cas, le pas suivant découle de la façon dont l'erreur varie : comme $\text{err}$ se comporte comme $\Delta t^{\hat{p}}$ à $\Delta t^{\hat{p}+1}$ selon qu'on compte l'erreur par pas ou par unité de temps, la mise à jour classique est

```math
\Delta t_{new} = \Delta t \cdot \text{safety} \cdot \text{err}^{-1/k}
```

avec $k$ de l'ordre de $\hat{p}$ et un facteur de sécurité inférieur à 1 pour rendre un rejet improbable. Un contrôleur *proportionnel-intégral* (PI) utilise aussi l'erreur précédente, ce qui amortit les oscillations du pas.

---

## Euler explicite

### Principe

La pente au début du pas est supposée valoir sur tout le pas : la solution suit sa tangente.

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \Delta t \cdot \mathbf{f}(\mathbf{u}^n, t^n)
```

C'est une méthode de Runge–Kutta à un étage ($`b_1 = 1`$), la formule du rectangle à gauche, d'ordre un, de facteur d'amplification $R(z) = 1 + z$ : sa région de stabilité est le disque de centre $-1$ et de rayon $1$, d'où la condition CFL $`v \cdot \Delta t / \Delta x \le 1`$ pour le transport décentré amont à la vitesse $v$ et $`\Delta t \le \Delta x^2 / (2 \cdot D)`$ pour la diffusion centrée de coefficient $D$, $\Delta x$ étant le pas du maillage.

![Pas d'Euler explicite le long de la tangente](euler-step.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart LR
    A["calculateurs dont dépendent\nles conditions aux limites"] --> B["conditions aux limites\nappliquées à u"]
    B --> C["autres calculateurs"]
    C --> D["f = compute_physics(u)\nnœuds contraints maintenus\nvitesse d'onde v_max du modèle"]
    D --> L{"Δt ≤ Δx / v_max ?"}
    L -->|oui| E["u_next = u + Δt · f"]
    L -->|non| F["PreconditionFailed\nnombre de Courant et limite"]
```

`ForwardEulerSolver` implémente `Solver`, par la boucle à pas fixe commune décrite dans [Intégration temporelle](Temporal-integration#French), et `SteppableSolver::step`, sans état passé (`history_depth() = 0`), ce qui permet à l'orchestrateur et à la séparation d'opérateurs de l'utiliser. L'état est un `ContextValue::ScalarField` ou un `ContextValue::VectorField`. `IntegratorKind::Euler` l'étiquette.

- **Coût :** une évaluation de $\mathbf{f}$ par pas, le pas le moins cher de tous ; le prix est dans le nombre de pas, puisque l'erreur ne décroît que linéairement avec $\Delta t$.
- **Stabilité :** vérifiée par le solveur pour un terme advectif ([DA-073](https://github.com/biface/oxiflow/issues/229)). Avec $`v_{max}`$ la plus grande vitesse d'onde que déclare le modèle (`PhysicalModel::max_wave_speed`, évaluée sur l'état au début du pas, dans le contexte de l'évaluation de $\mathbf{f}$) et $\Delta x$ la longueur caractéristique du maillage, `step()` refuse un pas supérieur à $`\Delta x / v_{max}`$, avant d'avancer, avec `OxiflowError::PreconditionFailed` (contexte `"ForwardEulerSolver::step"`), le message donnant le nombre de Courant et la limite. La condition est nécessaire, pas suffisante : avec un flux centré, Euler explicite est instable à tout pas en advection pure. Un modèle qui ne déclare pas de vitesse n'est pas contrôlé, et la limite de diffusion ne l'est jamais : là, $\Delta t$ reste le choix de l'appelant. Sous l'orchestrateur et la séparation d'opérateurs, le contrôle s'exerce dans `step()`, avec le pas qu'ils imposent.
- **Divergence :** la boucle à pas fixe contrôle chaque état ; une valeur non finie arrête le calcul sur `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle.

---

## Runge–Kutta d'ordre quatre (RK4)

### Principe

Quatre pentes sont échantillonnées : au début, deux fois au milieu du pas (le deuxième échantillon prédit avec le premier, le troisième avec le deuxième), et à la fin ; les poids de Simpson les combinent. C'est le membre $w = 1/3$ de la famille établie dans [Quatre étages, ordre quatre](#quatre-étages-ordre-quatre).

```math
\mathbf{k}_1 = \mathbf{f}(\mathbf{u}^n, t^n)
```

```math
\mathbf{k}_2 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_1, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_3 = \mathbf{f}(\mathbf{u}^n + \tfrac{\Delta t}{2} \cdot \mathbf{k}_2, \; t^n + \tfrac{\Delta t}{2})
```

```math
\mathbf{k}_4 = \mathbf{f}(\mathbf{u}^n + \Delta t \cdot \mathbf{k}_3, \; t^n + \Delta t)
```

```math
\mathbf{u}^{n+1} = \mathbf{u}^n + \frac{\Delta t}{6} \cdot (\mathbf{k}_1 + 2 \cdot \mathbf{k}_2 + 2 \cdot \mathbf{k}_3 + \mathbf{k}_4)
```

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ |
|---|---|---|---|---|
| 0 | | | | |
| 1/2 | 1/2 | | | |
| 1/2 | 0 | 1/2 | | |
| 1 | 0 | 0 | 1 | |
| **poids $`b_j`$** | **1/6** | **1/3** | **1/3** | **1/6** |

Les poids satisfont les 8 conditions d'ordre jusqu'à l'ordre quatre. Le polynôme de stabilité $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$ couvre l'axe réel jusqu'à environ $-2{,}79$ et l'axe imaginaire jusqu'à environ $\pm 2{,}83$, ce qui rend aussi RK4 utilisable pour le transport centré, dont les valeurs propres sont imaginaires.

![Évaluation des quatre pentes de RK4](rk4-stages.svg)

### Comment oxiflow l'exécute

```mermaid
flowchart TD
    A["k1 = f(u, t)\nconditions aux limites appliquées à u\nvitesse d'onde v_max du modèle"] --> L{"Δt ≤ Δx / v_max ?"}
    L -->|non| X["PreconditionFailed\nnombre de Courant et limite"]
    L -->|oui| B["u2 = u + Δt/2 · k1\nconditions aux limites appliquées à u2"]
    B --> C["k2 = f(u2, t + Δt/2)"]
    C --> D["u3 = u + Δt/2 · k2\nconditions aux limites appliquées à u3"]
    D --> E["k3 = f(u3, t + Δt/2)"]
    E --> F["u4 = u + Δt · k3\nconditions aux limites appliquées à u4"]
    F --> G["k4 = f(u4, t + Δt)"]
    G --> H["u_next = u + Δt/6 · (k1 + 2·k2 + 2·k3 + k4)"]
```

Chaque étage passe par la même évaluation contractuelle qu'Euler explicite : les conditions aux limites sont donc appliquées à chaque état intermédiaire $`\mathbf{u}_2`$, $`\mathbf{u}_3`$, $`\mathbf{u}_4`$, à l'instant de son étage. L'instant vu par les calculateurs change d'un étage à l'autre ($t$, $t + \Delta t/2$, $t + \Delta t/2$, $t + \Delta t$) ; le pas qu'ils voient reste le $\Delta t$ extérieur. Les états d'étage et la combinaison finale sont calculés par `ContextValue::add_scaled` et `ContextValue::linear_combination`, pour les états scalaires comme vectoriels.

`RK4Solver` a la même structure que `ForwardEulerSolver` : `Solver` par la boucle à pas fixe, `SteppableSolver` avec `history_depth() = 0`, étiquette `IntegratorKind::RK4`.

- **Coût :** quatre évaluations de $\mathbf{f}$ et quatre applications des conditions aux limites par pas, pour une erreur divisée par 16 quand $\Delta t$ est divisé par deux ; sur un problème régulier, bien moins de pas qu'Euler explicite pour la même précision.
- **Stabilité :** comme Euler explicite ([DA-073](https://github.com/biface/oxiflow/issues/229)) : la vitesse d'onde est évaluée avec le premier étage, et `step()` refuse un pas supérieur à $`\Delta x / v_{max}`$ avant de calculer les autres étages, avec `OxiflowError::PreconditionFailed` (contexte `"RK4Solver::step"`). La limite de 1 sur le nombre de Courant est la condition nécessaire commune aux trois intégrateurs explicites ; avec un flux décentré amont, RK4 tolérerait environ 1,4.
- **Divergence :** comme Euler explicite, la boucle s'arrête sur une valeur non finie.

---

## Dormand–Prince (DoPri45)

### Principe

La paire de Dormand et Prince (1980) a sept étages et deux jeux de poids : une solution d'ordre cinq, que l'on garde, et une solution emboîtée d'ordre quatre, utilisée seulement par sa différence avec la première pour estimer l'erreur. Sa construction n'est pas reproduite ici ; elle suit le chemin des sections précédentes, avec plus de conditions et plus de liberté. Une fois satisfaites les 17 conditions de l'ordre cinq et les 8 de l'ordre quatre, des coefficients restent libres. Dormand et Prince les ont employés à rendre petits les termes d'erreur principaux de la solution d'ordre cinq, et à rendre la dernière ligne du tableau égale aux poids de cette solution : le septième étage est alors évalué exactement en elle (*first same as last*, FSAL), qui ne demande pas de somme pondérée supplémentaire.

| $`c_i`$ | $`a_{i1}`$ | $`a_{i2}`$ | $`a_{i3}`$ | $`a_{i4}`$ | $`a_{i5}`$ | $`a_{i6}`$ |
|---|---|---|---|---|---|---|
| 0 | | | | | | |
| 1/5 | 1/5 | | | | | |
| 3/10 | 3/40 | 9/40 | | | | |
| 4/5 | 44/45 | −56/15 | 32/9 | | | |
| 8/9 | 19372/6561 | −25360/2187 | 64448/6561 | −212/729 | | |
| 1 | 9017/3168 | −355/33 | 46732/5247 | 49/176 | −5103/18656 | |
| 1 | 35/384 | 0 | 500/1113 | 125/192 | −2187/6784 | 11/84 |

| Poids | $`b_1`$ | $`b_2`$ | $`b_3`$ | $`b_4`$ | $`b_5`$ | $`b_6`$ | $`b_7`$ |
|---|---|---|---|---|---|---|---|
| ordre cinq, gardés | 35/384 | 0 | 500/1113 | 125/192 | −2187/6784 | 11/84 | 0 |
| ordre quatre, emboîtés | 5179/57600 | 0 | 7571/16695 | 393/640 | −92097/339200 | 187/2100 | 1/40 |

Les poids d'ordre cinq reprennent la dernière ligne (FSAL). `solver::methods::dopri45` écrit les coefficients sous forme de fractions, avec les différences $`b_i - \hat{b}_i`$ qu'utilise l'estimation d'erreur ; ses tests évaluent les conditions d'ordre sur les constantes elles-mêmes : les poids gardés satisfont les 17 conditions jusqu'à l'ordre cinq, les poids emboîtés les 8 conditions jusqu'à l'ordre quatre et manquent l'ordre cinq, comme il convient au membre inférieur d'une paire, et chaque somme de ligne égale son nœud.

**Norme d'erreur.** Pour chaque composante $i$ de l'état (chaque nœud, et chaque composante d'un état vectoriel),

```math
\text{err} = \sqrt{\frac{1}{n} \cdot \sum_{i=1}^{n} \left(\frac{e_i}{\text{atol} + \text{rtol} \cdot \lvert y_i \rvert}\right)^2}
```

où $n$ est le nombre de composantes, $y$ la solution d'ordre cinq, $e$ l'estimation d'erreur, et $\text{atol}$, $\text{rtol}$ les tolérances absolue et relative ; le pas est accepté si $\text{err} \le 1$.

**Contrôleur du pas.** Le pas suivant suit un contrôleur PI (Gustafsson) :

```math
\Delta t_{new} = \Delta t \cdot \text{clamp}\left(0.9 \cdot \text{err}^{-\beta_1} \cdot \text{err}_{prev}^{\beta_2}, \; 0.2, \; 5\right), \qquad \beta_1 = \frac{0.7}{4}, \quad \beta_2 = \frac{0.4}{4}
```

avec l'ordre de l'estimation d'erreur, 4, dans les exposants, et $\text{clamp}$ qui maintient le facteur entre 0,2 et 5. Au premier pas, faute d'erreur précédente, il se replie sur la règle proportionnelle $`\Delta t \cdot 0.9 \cdot \text{err}^{-1/4}`$. Le résultat est ensuite maintenu entre $`\Delta t_{min}`$ et $`\Delta t_{max}`$.

![Pas adaptatif qui se resserre avec la courbure](dopri45-adaptive.svg)

### Comment oxiflow l'exécute

DoPri45 se configure avec `StepControl::Adaptive { dt_init, dt_min, dt_max, rtol, atol }` et refuse un pas fixe. Il conduit sa propre boucle :

```mermaid
flowchart TD
    A["local_dt = min(dt, t_end − t)"] --> S["k1 = f(u, t)\nvitesse d'onde v_max du modèle"]
    S --> L{"local_dt > Δx / v_max ?"}
    L -->|oui| M["local_dt = Δx / v_max\ncfl_limited_steps + 1\nk1 évalué à nouveau"]
    L -->|non| B
    M --> B["étages 2 à 7\nsolution d'ordre cinq y et estimation d'erreur e"]
    B --> C["err = norme RMS de e\nrapportée à atol + rtol·abs(y)"]
    C --> D{"err ≤ 1 ?"}
    D -->|oui| E["u = y, t = t + local_dt\nconditions aux limites, check_finite"]
    E --> F["dt = contrôleur PI\nsauvegarde tous les save_every pas acceptés"]
    F --> G{"t a atteint t_end ?"}
    G -->|non| A
    G -->|oui| H["SimulationResult\npas acceptés, rejetés et limités dans les métadonnées"]
    D -->|non| I["local_dt = suggestion du contrôleur\nk1 évalué à nouveau"]
    I --> J{"50 rejets de suite\nou suggestion ≤ dt_min ?"}
    J -->|non| B
    J -->|oui| K["instantané de divergence, on_divergence()\nOxiflowError::SolverDivergence"]
```

- **Limite advective** ([DA-073](https://github.com/biface/oxiflow/issues/229)) : au début de chaque pas, la vitesse d'onde $`v_{max}`$ que déclare le modèle est évaluée sur l'état avec le premier étage. Un pas d'essai supérieur à $`\Delta x / v_{max}`$ est raccourci à cette valeur avant les autres étages, et le premier étage est évalué à nouveau, son contexte portant le pas plus long. Un tel pas n'est pas un rejet : il est compté sous la clé de métadonnées `solver.cfl_limited_steps`, au plus une fois par pas, puisqu'un rejet ne fait que raccourcir encore le pas. La limite vaut aussi sous `dt_min` : `dt_min` borne les pas que le contrôleur peut choisir pour respecter la tolérance, alors que la limite est une borne de stabilité. Sous la limite, le calcul est identique, bit à bit, à ce qu'il serait sans le contrôle. Un décompte proche de `solver.accepted_steps` signifie que la stabilité, et non la tolérance, fixe le pas : un intégrateur implicite est alors probablement le meilleur choix.
- **Arrivée sur `t_end` :** le dernier pas est raccourci pour que le calcul s'arrête exactement à `t_end`.
- **Coût :** sept évaluations de $\mathbf{f}$ par pas tenté, accepté ou rejeté, plus une quand le pas est raccourci à la limite advective. La septième pente n'est pas réutilisée comme première pente du pas suivant : FSAL économise la somme pondérée, pas une évaluation. Les pas rejetés sont du travail perdu, que le facteur de sécurité rend rare.
- **Divergence :** deux voies, qui aboutissent toutes deux à `OxiflowError::SolverDivergence` avec un `SimulationSnapshot` de la trajectoire partielle : un état accepté non fini, ou un pas qui ne peut pas respecter la tolérance (50 rejets de suite, ou un pas suggéré inférieur ou égal à `dt_min`).
- **Résultat :** `n_steps` compte les pas acceptés ; les clés de métadonnées `solver.accepted_steps`, `solver.rejected_steps` et `solver.cfl_limited_steps` donnent les trois décomptes ; `save_every` compte les pas acceptés.

`DoPri45Solver` n'implémente que `Solver` : son pas lui appartient, alors que l'orchestrateur et la séparation d'opérateurs imposent un $\Delta t$ commun ([DA-031](https://github.com/biface/oxiflow/issues/82)) ; il ne peut donc pas être l'un de leurs sous-intégrateurs. Le contrôleur, `StepSizeController` (`solver::methods::step_control`), est public et ignore tout des méthodes de Runge–Kutta : il prend une erreur, renvoie l'acceptation ou le rejet et le pas suivant, et pourrait servir à un autre intégrateur adaptatif. `IntegratorKind::DoPri45` l'étiquette.

---

## Choisir un intégrateur explicite

| Situation | Intégrateur |
|---|---|
| Exploration rapide, schéma spatial d'ordre un, $\mathbf{f}$ très peu coûteux | Euler explicite |
| Solution régulière, $\Delta t$ fixe voulu (comparaison, couplage, séparation) | RK4 |
| Solution avec des phases rapides et lentes, cible de précision plutôt qu'un $\Delta t$ | DoPri45 |
| Problème raide : diffusion sur maillage fin, cinétique rapide | aucun — voir [Solveurs implicites](Implicit-solvers#French) |
| Transport dont le pas est fixé par la limite de Courant plutôt que par la précision (beaucoup de `solver.cfl_limited_steps`) | aucun — un intégrateur implicite fonctionne à tout nombre de Courant |
