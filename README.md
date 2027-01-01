# Fluctuation Bounds for Directed Polymers and the KPZ Equation in Every Dimension

**Adrien Portier** · Master's student in Actuarial Science, UCLouvain, Belgium

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/directed-polymers-fluctuations.pdf)
[![Hexagon](https://img.shields.io/badge/Hexagon-2701.00754v1-0d7a72.svg)](https://hexagonmath.org/2701.00754v1)
[![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25870610.svg)](https://doi.org/10.5281/zenodo.25870610)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--5975--0419-A6CE39.svg)](https://orcid.org/0009-0008-5975-0419)
[![Code license: Apache-2.0](https://img.shields.io/badge/Code-Apache--2.0-blue.svg)](LICENSE)
[![Paper license: CC BY 4.0](https://img.shields.io/badge/Paper_license-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

The free energy of a directed polymer typically grows linearly with time. How large are its fluctuations around that growth? The full manuscript gives a power-law improvement over the diffusive variance bound $O(t)$ for a class of continuous-space polymers in every dimension. For the one-dimensional KPZ equation with a flat initial condition and spatially smooth noise, it proves that the variance is at most of order $`t^{2/3}`$, the predicted order, up to the factor $`e^{C\sqrt{\log t}}`$, and at least of order $`t^{2/5}`$.

[Manuscript PDF](paper/directed-polymers-fluctuations.pdf) · [LaTeX source](paper/directed-polymers-fluctuations.tex)

## From directed polymers to the KPZ equation

### A Brownian path in a random environment

Fix a realization of a smooth, bounded potential $`V(t,x)`$ and an observation point $`(t,x)`$. Let $`B`$ be Brownian motion starting at $`x`$, with variance $`\nu`$ per unit time and generator $`(\nu/2)\partial_{xx}`$. We trace paths backward from the observation point, so $`B_s`$ is the position at physical time $`t-s`$. Along a fixed path, the weight $`w_s`$ accumulates according to the ordinary differential equation

```math
\frac{\mathrm{d}w_s}{\mathrm{d}s}=\frac{V(t-s,B_s)}{\nu} w_s,\qquad w_0=1.
```

Its terminal value is $`w_t=\exp(H_t/\nu)`$, where $`H_t=\int_0^t V(t-s,B_s)\,\mathrm{d}s`$ is the energy collected along the path. Write $`\mathbb{P}_x`$ for the Brownian path law and $`\mathbb{E}_x`$ for expectation under that law. The partition function $`Z(t,x)`$ and the polymer measure $`\mathbb{Q}_{t,x}`$ are

```math
Z(t,x)=\mathbb{E}_x[w_t],\qquad
\frac{\mathrm{d}\mathbb{Q}_{t,x}}{\mathrm{d}\mathbb{P}_x}=\frac{w_t}{Z(t,x)}.
```

The expectation in $`Z`$ is over paths with the environment held fixed. Varying the environment makes $`Z`$ a random field. The energy $`H_t`$ belongs to a single path, while the free energy $`h(t,x)=\nu\log Z(t,x)`$ summarizes the weighted ensemble of paths.

### Feynman–Kac and Cole–Hopf

The Feynman–Kac formula identifies $`Z`$ with the bounded solution of the heat equation with potential and flat initial data.

```math
\partial_t Z = \frac{\nu}{2}\partial_{xx}Z+\frac{V}{\nu}Z,
\qquad Z(0,x)=1.
```

To see the representation, apply Itô's formula to $`w_s Z(t-s,B_s)`$. Its drift vanishes by the equation. For a bounded solution and bounded $`V`$ on a finite time interval the product is a martingale. Its values at $`s=0`$ and $`s=t`$ give $`Z(t,x)`$ and $`w_t`$, respectively, so taking expectations recovers the partition function.

Now use $`Z=e^{h/\nu}`$. Differentiation gives

```math
\frac{\partial_{xx}Z}{Z}
=\frac{\partial_{xx}h}{\nu}+\frac{(\partial_xh)^2}{\nu^2},
\qquad
\partial_t h=\frac{\nu}{2}\partial_{xx}h+\frac12(\partial_xh)^2+V.
```

This is the Cole–Hopf relation. The Brownian diffusion term produces both the smoothing term and the squared slope in the equation for the free energy.

In the paper the Gaussian forcing is white in time and smoothed in space by a kernel $`\varphi`$. The time integral along a Brownian path is then a stochastic integral. The paper uses the Stratonovich form of the multiplicative heat equation. In Itô form its drift includes the additional term $`\|\varphi\|_2^2 Z/(2\nu^2)`$. This term cancels the quadratic-variation correction when Itô's formula is applied to $`\nu\log Z`$.

### Reading the polymer measure on a grid

A walker starts at the origin and goes one step forward in time and one step up or down. Each visited site contributes its weight to the path energy $`H`$. For three steps the reference walk assigns probability $`1/8`$ to each of its eight paths. The polymer reweights them by $`e^{\beta H}`$, where $`\beta=1/\nu`$ is the inverse temperature.

![A polymer of three steps, computed by hand](assets/polymer-tiny-example.png)

> The thick path has energy $`1+2+1=4`$. The table shows the energy and polymer probability of each path when $`\beta=1`$. The partition function is the sum of the eight exponential weights divided by eight.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-tiny-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-tiny-light.svg">
    <img alt="Partition function and free energy of the small grid example" src="assets/eq-tiny-light.svg">
  </picture>
</p>

At $`\nu=1`$ the free energy in this example is $`\log Z`$. Jensen's inequality puts it above the average path energy $`1.5`$, and the largest energy $`4`$ bounds it from above. With the reference walk held fixed, lowering the temperature shifts probability toward paths with larger energy.

![Paths of a directed polymer at two temperatures](assets/polymer-paths.png)

> Eight paths drawn from the polymer measure in the same environment of independent standard normal weights. At high temperature the paths resemble samples from the reference walk. At low temperature they gather along routes of high total weight.

### Why physicists read the free energy as height

At a fixed time $`t`$, the function $`x\mapsto h(t,x)`$ is the height profile of a growing interface. The smoothing term spreads a peak to its neighbors, and the noise perturbs the local growth. To see the geometric meaning of the squared slope, consider an interface moving in its normal direction at constant speed $`v`$. Its vertical speed at fixed $`x`$ is $`v\sqrt{1+(\partial_x h)^2}`$. After subtracting the flat growth speed $`v`$, the leading small-slope term is $`(v/2)(\partial_x h)^2`$. This gives the same slope dependence as the Brownian calculation.

![The free energy as a growing interface](assets/kpz-interface.png)

> A simulated lattice polymer starts from a flat profile on a circle with 500 sites. Panel (a) shows profiles at four times. Panel (b) subtracts each profile's spatial mean to make the growth of its roughness visible.

### The fluctuation question

Fix $`t`$ and $`x`$, then resample the environment. How large is the variation of $`h(t,x)`$ across realizations? Along a fixed path with independent contributions of equal variance, the standard deviation grows like $`t^{1/2}`$. In the one-dimensional KPZ model, the predicted fluctuation scale is $`t^{1/3}`$. Theorem 1.1 gives a bound of order $`t^{1/3}`$, up to a factor $`e^{C\sqrt{\log t}}`$ that grows more slowly than every power of $`t`$. The figure above shows roughness across positions in one realization, while the theorem controls fluctuations at one position across realizations.

### Invariance under shears

A shear moves each time slice sideways in proportion to time. The point $`(t,x)`$ goes to $`(t,x-vt)`$, turning a segment of slope $`v`$ into a horizontal one.

![Invariance under shears](assets/shear-invariance.png)

> The same homogeneous Poisson cloud before and after the shear. The segment changes slope, and the cloud has the same distribution in both coordinate systems.

A shear preserves area and therefore the law of a homogeneous Poisson cloud. For Gaussian noise that is white in time and stationary in space, translating each time slice also preserves its law. In the models covered by the manuscript, shearing a Brownian bridge straightens the segment joining its endpoints. The law of the point-to-point free energy therefore depends only on the elapsed time. The proof in every dimension uses this symmetry in the role played by rotation invariance in the work of Armstrong and Bou-Rabee on first-passage percolation.

## Results

### Dimension one

Let $h$ be the solution of the KPZ equation on $\mathbb{R}$ with $h(0,\cdot)=0$ and Gaussian noise that is white in time and smoothed in space by a smooth, compactly supported kernel. Theorem 1.1 of the manuscript gives a constant $C$ that depends only on the viscosity and on the kernel, such that for every $`p\ge 1`$, $`t\ge 2`$, and $`x\in\mathbb{R}`$,

```math
\Bigl(\mathbb{E}\bigl[\,|h(t,x)-\mathbb{E}[h(t,x)]|^p\,\bigr]\Bigr)^{1/p}\le t^{1/3}\,e^{C\sqrt{\log t}+Cp}.
```

With $p=2$ this is the upper bound below. The lower bound holds if the integral of the kernel is not zero.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-dimension-one-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-dimension-one-light.svg">
    <img alt="Variance of the KPZ height between c times t to the power 2/5 and t to the power 2/3 times the exponential of C times the square root of log t" src="assets/eq-dimension-one-light.svg">
  </picture>
</p>

The theorem also bounds the moments of the spatial increments: the increment over a distance $`|x-y|\le t`$ is of order at most $`|x-y|^{1/2}e^{C\sqrt{\log t}}`$. The polymer leaves a tube of radius $`r\,t^{2/3}e^{C\sqrt{\log t}}`$ with an expected probability at most $`C e^{-(\log r)^2/C}`$. Theorem 1.2 extends these results to the point-to-point free energy, and the upper bound to initial conditions of at most linear growth. Theorem 1.7 extends them to Gaussian random kicks at integer times.

The proof uses Gaussian integration by parts to express the derivative of the spatial increment variance through a two-polymer overlap. The fact that paths in one dimension must meet before they cross bounds the total flux of the two endpoint densities. A comparison near the diagonal controls the overlap by that flux. The increments then have the order of those of a Brownian motion, up to the factor $`e^{C\sqrt{\log t}}`$, and this fixes the scale $`t^{2/3}`$ of the transverse displacement and the scale $`t^{1/3}`$ of the fluctuations. For the lower bound, the total noise in a strip around the polymer has a covariance with the height that can be computed.

### Every dimension

For continuous-space polymers in $\mathbb{R}^d$, Assumption 1.3 of the full manuscript requires independent time slabs, locality in space, invariance in law under affine shears, and an exponential moment bound on the local free energy. Theorem 1.4 gives exponential concentration of the point-to-point free energy $A(0,x;t,y)$ around its limiting linear growth $\lambda t$ for every integer $t\ge 1$.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-main-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-main-light.svg">
    <img alt="Exponential concentration on scale t to the power (1 minus epsilon)/2 and the corresponding variance bound" src="assets/eq-main-light.svg">
  </picture>
</p>

Theorem 1.5 extends the concentration bound to flat initial data and gives a bound on transverse displacement. Corollaries 1.6 and 1.8 apply the result to the KPZ equation with spatially smooth noise and to the inviscid Burgers equation with random kicks, respectively. For the KPZ equation, the best published variance bound in every dimension was of order $t/\log t$ (Gu and Komorowski, 2022). For first-passage percolation in the plane, Basu, Sidoravicius, and Sly (2026) also proved a power-law bound. The proof uses shear invariance to compare endpoints, then averages over translations in a multiscale induction to reduce the influence of individual noise blocks.

![Time slabs and spatial blocks crossed by three polymers with translated endpoints](assets/slabs-and-blocks.png)

> Figure 5 of the full manuscript, schematic, for $d=1$. Time runs horizontally and is cut into slabs, and each slab is cut into blocks with its own random offset. The colored paths are polymers with translated endpoints. If the noise in the shaded block $G$ is resampled, only the polymers that pass near it change appreciably. After averaging over many translated polymers, each block has little influence.

**Related unverified work.** Two AI-generated projects released in December 2026 claim stronger results in dimension one. An incomplete [draft on the KPZ equation](https://github.com/nitromannitol/KPZ-universality-history), which no person has verified, claims a variance of order $`t^{2/3}`$ without the factor $`e^{C\sqrt{\log t}}`$. A [repository on first-passage percolation](https://github.com/scottnarmstrong/FPP-fluctuations), with its main theorems formalized in Lean, also contains a note on random kicks at zero temperature. The manuscript cites both and does not rely on them. To our knowledge, no earlier power-law bound is known for directed polymers in dimension two or more.

![Structure of the proofs in the full manuscript](assets/proof-structure.png)

## Illustration

![Simulated variance of the KPZ height and reference growth rates](assets/variance-bounds-dimension-one.png)

> Figure 2 of the full manuscript. The circles show simulated values of Var <i>h</i>(<i>t</i>, 0)/<i>t</i> with two standard errors. Three lines show the orders of upper bounds: $t$ (Gaussian concentration), $t/\log t$ (Gu and Komorowski, 2022, for the same equation), and $`t^{2/3}e^{C\sqrt{\log t}}`$ (Theorem 1.1), drawn for the illustrative value $C=1$. The thin line shows the predicted order $`t^{2/3}`$, and the dotted line the order $`t^{2/5}`$ of the lower bound. The constants of the theorems are not computed. For $C=1$ the new bound is below $t/\log t$ only from $t\approx10^{10.6}$ on, so the gain is asymptotic.

![Estimated standard deviation of the free energy in dimensions one, two and three](assets/fluctuations-by-dimension.png)

> Figure 3 of the full manuscript. Estimated standard deviation of the free energy with a free endpoint, for polymers with Gaussian random kicks of standard deviation $a$, on logarithmic axes. Slope $1/2$ (dashed) is diffusive scaling and slope $1/3$ (dotted) is the scale predicted in dimension one. The error bars show one standard error. The simulation uses a periodic box, so the values at the largest times may contain finite-size effects.

## Reproduce the results

| Script | What it does |
| :--- | :--- |
| [`check_identities.py`](verification/check_identities.py) | Compares both sides of the Gaussian integration-by-parts and flux identities numerically. |
| [`check_dimension_one.py`](verification/check_dimension_one.py) | Tests by simulation the identities behind Theorems 1.1, 1.2, and 1.7 for polymers with random kicks. |
| [`simulate_kpz.py`](verification/simulate_kpz.py) | Estimates the height variance for Figure 2 on a periodic spatial grid. |
| [`check_steps.py`](verification/check_steps.py) | Checks selected inequalities on small explicit examples. |
| [`simulate.py`](verification/simulate.py) | Simulates the polymers with random kicks illustrated in Figure 3 of the full manuscript. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_steps.py
python check_identities.py 4 700 1 0.1
python check_dimension_one.py 4000
for seed in 1 2 3 4 5 6; do python simulate_kpz.py "$seed" "block$seed.npz"; done
python simulate_kpz.py average block1.npz block2.npz block3.npz block4.npz block5.npz block6.npz
```

## Build the paper

```sh
cd paper
latexmk -pdf directed-polymers-fluctuations.tex
```

## Use of AI

This paper was written with extensive help from Claude Opus (Anthropic), an AI tool. It assisted with the proofs, the programs and the text. The author directed the work and is responsible for its content. No part of the paper has been checked by a human so far. The paper has not been peer reviewed, and corrections are welcome as issues in this repository.

## Citation

```bibtex
@misc{portier2027polymers,
  title  = {Fluctuation Bounds for Directed Polymers and the {KPZ} Equation in Every Dimension},
  author = {Portier, Adrien},
  year   = {2027},
  note   = {Preprint, Hexagon 2701.00754v1},
  doi    = {10.5281/zenodo.25870610},
  url    = {https://hexagonmath.org/2701.00754v1}
}
```

## License

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the code under the [Apache License 2.0](LICENSE).
