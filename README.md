# SIR Epidemic Model with Vaccination

This is a project I built from scratch to understand, end to end, how an infectious
disease spreads through a population, and how vaccination can stop it. It implements
the classical **SIR** (Susceptible-Infected-Recovered) model of disease dynamics,
extends it with **pre-outbreak vaccination**, and solves the underlying differential
equations with a **forward Euler** integrator I wrote by hand rather than calling a
ready-made library solver.

I set myself one concrete question to answer: **how much of a population must be
immunised to stop an epidemic from taking off?** Working through it meant deriving the
equations, coding the solver, convincing myself it was correct, and only then trusting
the results. The simulation recovers the *herd-immunity threshold*
$p^{\star} = 1 - 1/R_0$ directly from the dynamics, with nothing hard-coded.

<p align="center">
  <img src="images/sir_baseline.png" alt="Baseline SIR epidemic curves" width="720">
</p>

---

## Table of contents

- [Motivation](#motivation)
- [The model](#the-model)
- [Numerical method](#numerical-method)
- [Vaccination and the herd-immunity threshold](#vaccination-and-the-herd-immunity-threshold)
- [Results](#results)
- [Verification](#verification)
- [Running the project](#running-the-project)
- [Repository layout](#repository-layout)
- [Parameters](#parameters)
- [What I learned](#what-i-learned)
- [References](#references)
- [License](#license)

---

## Motivation

I built this project on my own to teach myself mathematical epidemiology and numerical
methods at the same time. Compartmental models like SIR sit behind a lot of what I read
during the COVID-19 years ("flattening the curve", $R_0$, herd immunity), and I wanted
to go from reading about those ideas to being able to derive, simulate, and test them
myself.

I deliberately did *not* reach for a ready-made ODE solver. Implementing Euler's method
by hand meant nothing about the integration stayed a black box, and having to then
*prove* the solver was correct, rather than assume it, taught me more than any single
library call could have. The modelling decisions, the solver, and the tests are mine; I
used an AI assistant along the way to explain concepts, help me debug, and edit this
README into shape.

## The model

A fixed population of size $N$ is split into three compartments:

- $S(t)$: **susceptible** individuals who can still catch the disease,
- $I(t)$: **infected** individuals who are currently infectious,
- $R(t)$: **recovered** (and immune) individuals.

With *frequency-dependent* transmission, the compartments evolve according to

$$
\frac{dS}{dt} = -\beta \frac{S I}{N},
\qquad
\frac{dI}{dt} = \beta \frac{S I}{N} - \gamma I,
\qquad
\frac{dR}{dt} = \gamma I,
$$

where

- $\beta$ is the **transmission rate** (effective contacts per person per day),
- $\gamma$ is the **recovery rate**, so $1/\gamma$ is the mean infectious period.

Because the three right-hand sides sum to zero, the total population is conserved:
$S + I + R = N$ for all $t$. This identity is used later as a correctness check.

The single most important derived quantity is the **basic reproduction number**

$$
R_0 = \frac{\beta}{\gamma},
$$

the average number of secondary infections produced by one infectious individual in a
fully susceptible population. The epidemic grows while $\tfrac{dI}{dt} > 0$, i.e. while
$S/N > 1/R_0$, and infections **peak exactly when** $S/N = 1/R_0$. With the default
parameters ($\beta = 0.3$, $\gamma = 0.1$) this gives $R_0 = 3$.

## Numerical method

The SIR system has no closed-form solution, so it has to be integrated numerically. I
implemented the **forward (explicit) Euler method** from first principles rather than
calling a library solver, to keep the integration step fully transparent:

$$
x_{k+1} = x_k + h \, f(x_k), \qquad x = (S, I, R).
$$

At each step all three derivatives are evaluated at the *current* state **before** any
compartment is updated, so the update is applied simultaneously and the conservation
identity is preserved to machine precision. The baseline run uses a step of
$h = 0.1$ days over a $160$-day horizon ($1{,}600$ steps).

Euler is first-order accurate, so its error shrinks linearly with $h$. Rather than
hide this, I **quantify** it: the same run is repeated at several step sizes and
compared to a high-accuracy reference (see
[Verification](#verification)).

## Vaccination and the herd-immunity threshold

Vaccination is modelled as immunising a fraction $p$ of the population *before* the
outbreak. Vaccinated individuals begin in the recovered compartment, so the initial
conditions become

$$
S_0 = (1 - p)N - I_0, \qquad I_0 = 10, \qquad R_0^{\text{(recovered)}} = pN.
$$

Removing susceptibles lowers the **effective reproduction number** to

$$
R_{\text{eff}} = R_0 \,(1 - p).
$$

An epidemic can only grow while $R_{\text{eff}} > 1$. Setting $R_{\text{eff}} = 1$ gives
the **herd-immunity threshold**

$$
p^{\star} = 1 - \frac{1}{R_0}.
$$

For $R_0 = 3$ this is $p^{\star} \approx 0.667$: immunise about **two-thirds** of the
population and the outbreak cannot take off. The simulation recovers this threshold
numerically without it being hard-coded; it emerges from sweeping $p$ and watching the
peak collapse.

## Results

**Baseline, no vaccination.** Starting from 10 infected in a population of one million,
the epidemic peaks at **≈ 301,600 simultaneous infections on day 62**, precisely when
the susceptible fraction falls to $S/N = 0.332 \approx 1/R_0$. About **94%** of the
population is infected over the course of the outbreak.

**Varying vaccination coverage.** As coverage $p$ rises, the peak doesn't just shrink,
it also arrives much later and spreads out, because a smaller $R_{\text{eff}}$ means
slower growth. Each run below is followed to the end of its outbreak rather than stopped
at a fixed horizon, which matters near the threshold where the epidemic can take a year
or more to peak:

<p align="center">
  <img src="images/vaccination_curves.png" alt="Infection curves for different vaccination coverage" width="720">
</p>

| Coverage $p$ | $R_{\text{eff}}$ | Peak infections | Peak day | Total ever infected |
|:---:|:---:|---:|---:|---:|
| 0.00 | 3.00 | 301,624 |   61.9 | 941,074 |
| 0.20 | 2.40 | 175,379 |   83.4 | 703,369 |
| 0.40 | 1.80 |  70,886 |  132.2 | 439,740 |
| 0.60 | 1.20 |   5,905 |  392.6 | 125,538 |
| 0.65 | 1.05 |     413 | 1011.6 |  32,955 |
| 0.67 | 0.99 |      10 |    0.0 |     793 |
| 0.80 | 0.60 |      10 |    0.0 |      14 |

Above $p^{\star} \approx 0.667$ the effective reproduction number drops below 1
($R_{\text{eff}} = 0.99$ at $p = 0.67$), so the seed cases simply die out and no epidemic
occurs. Just below the threshold a small, very slow outbreak still happens. The peak-size
curve below falls smoothly toward zero as coverage approaches $p^{\star}$ (dashed line):

<p align="center">
  <img src="images/threshold.png" alt="Peak infection size versus vaccination coverage" width="720">
</p>

## Verification

I didn't want to just trust curves that *looked* right, so I checked the solver two ways:
against the model's own mathematical properties, and against an independent, high-accuracy
reference solver. Both are forms of *verification* ("am I solving the equations
correctly?"). I'm careful not to call this *validation*, which would mean comparing the
model against real epidemic data, and that is outside the scope of this project.

**Analytical checks** (`check_solution`), all passing on the baseline run:

| Check | Expectation | Result |
|---|---|---|
| Conservation | $S + I + R = N$ throughout | max drift $8.2\times10^{-10}$ |
| Non-negativity | no compartment goes below 0 | min value $0.0$ |
| Epidemic shape | $I$ rises then falls (interior peak) | peak on day 61.9 |
| Peak location | peak at $S/N = 1/R_0$ | $0.3317$ vs $0.3333$ |
| Convergence | halving $h$ barely moves the peak | peak shifts $0.19\%$ |

**Reference comparison** (`compare_with_scipy`). The baseline is re-solved with SciPy's
adaptive high-order `solve_ivp` (`rtol=1e-8`). Euler's coarse-step peak lags the
reference slightly, and the error falls as the step shrinks, the expected first-order
behaviour:

| Step $h$ (days) | Peak $I$ | Peak error vs SciPy |
|:---:|---:|---:|
| 0.1 | 301,624 | 0.39% |
| 0.5 | 306,283 | 1.94% |
| 2.0 | 324,073 | 7.86% |

<p align="center">
  <img src="images/scipy_comparison.png" alt="Euler versus SciPy solve_ivp at different step sizes" width="720">
</p>

## Running the project

Requires Python 3.10+.

```bash
# clone and enter the repository
git clone https://github.com/khaylebfortune/sir-vaccination-model.git
cd sir-vaccination-model

# (recommended) create an isolated environment
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

# install dependencies
pip install -r requirements.txt

# run the full study
python sir_model.py
```

Running the script prints the baseline trajectory table, the correctness checks, the
vaccination sweep and the SciPy comparison to the terminal, and regenerates all four
figures into `images/`.

## Repository layout

```
sir-vaccination-model/
├── sir_model.py        # model, Euler solver, experiments, verification, plotting
├── requirements.txt    # pinned dependencies (numpy, scipy, matplotlib)
├── images/             # generated figures
│   ├── sir_baseline.png
│   ├── vaccination_curves.png
│   ├── threshold.png
│   └── scipy_comparison.png
├── LICENSE             # MIT
└── README.md
```

The code is organised into small, single-purpose functions:

- `sir_derivs`: the right-hand sides of the SIR system,
- `euler_sir`: the generic forward-Euler integrator,
- `check_solution`: the analytical correctness checks,
- `plot_baseline`: the no-vaccination reference run and figure,
- `run_with_vaccination` / `vaccination_experiment`: the coverage sweep and threshold,
- `compare_with_scipy`: cross-check against the `solve_ivp` reference solver.

## Parameters

| Symbol | Code | Value | Meaning |
|:---:|:---:|:---:|---|
| $N$ | `N` | 1,000,000 | total population |
| $I_0$ | `I0` | 10 | initial infected |
| $\beta$ | `BETA` | 0.3 /day | transmission rate |
| $\gamma$ | `GAMMA` | 0.1 /day | recovery rate ($1/\gamma = 10$-day infectious period) |
| $R_0$ | `R0` | 3 | basic reproduction number, $\beta/\gamma$ |
| $h$ | `H` | 0.1 days | Euler step size |
|  | `DAYS` | 160 | simulation horizon |

All parameters are defined as constants at the top of `sir_model.py` and can be changed
to explore other scenarios.

## What I learned

A few things I took away from building this:

- **A model is only as trustworthy as its tests.** What convinced me the code was right
  wasn't that the curves looked plausible; it was watching $S + I + R$ stay constant to
  within $10^{-9}$ and seeing the infection peak land exactly where the theory predicts,
  at $S/N = 1/R_0$.
- **Simple methods have a price worth measuring.** Euler is the easiest integrator to
  write, but comparing it to SciPy showed its error grow with the step size. I'd rather
  put a number on that trade-off than pretend it isn't there.
- **The herd-immunity threshold stopped being abstract.** Sweeping vaccination coverage
  and watching the epidemic peak fall away toward zero as coverage approached
  $p^{\star} = 1 - 1/R_0$ turned a formula I'd read about into something I could see
  happen.
- **Letting the simulation run long enough is part of getting the answer right.** My
  first vaccination sweep used a fixed 160-day window, which quietly cut off the slow
  near-threshold outbreaks before they peaked and understated them. Following each run to
  the end of its outbreak fixed the table and the threshold plot, and was a good reminder
  to question results that look too tidy.

If I extend this, the natural next steps are adding vital dynamics (births and deaths),
waning immunity (an SIRS model), or a time-varying $\beta$ to represent interventions.

## References

1. W. O. Kermack and A. G. McKendrick, *A Contribution to the Mathematical Theory of
   Epidemics*, Proc. R. Soc. Lond. A **115** (1927), 700-721.
2. H. W. Hethcote, *The Mathematics of Infectious Diseases*, SIAM Review **42**(4)
   (2000), 599-653.
3. M. J. Keeling and P. Rohani, *Modeling Infectious Diseases in Humans and Animals*,
   Princeton University Press, 2008.

## Author

A self-directed project by **Moses Caleb Precious** in mathematical modelling and
scientific computing. I made the modelling choices, wrote the solver and its tests, and
produced the figures; I used an AI assistant to explain concepts, help debug, and edit
this README. &nbsp;·&nbsp; [github.com/khaylebfortune](https://github.com/khaylebfortune)

## License

Released under the [MIT License](LICENSE).
