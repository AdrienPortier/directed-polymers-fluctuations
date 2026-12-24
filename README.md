# Fluctuation bounds for directed polymers and the KPZ equation in every dimension

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/directed-polymers-fluctuations.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The free energy $A_t$ of a directed polymer of length $t$ in a random environment grows linearly, $A_t\approx\lambda t$. Its fluctuations are expected to be of the order $t^{1/3}$ in dimension one and smaller in higher dimensions, but for most models even a variance of the order $t^{1-\varepsilon}$ had not been proved: for lattice polymers the best general bound is of the order $t/\log t$. The [manuscript](paper/directed-polymers-fluctuations.pdf) proves two bounds. In dimension one, for the KPZ equation with a noise that is white in time and smooth in space, the variance is at most of the order $t^{2/3+\delta}$ for every $\delta\gt 0$, which is the predicted exponent up to $\delta$. In every dimension and for every strength of the disorder, the variance is at most of the order $t^{1-\varepsilon}$, for polymers in $\mathbb{R}^d$ whose environment is invariant in distribution under shears. This repository contains the [LaTeX source](paper/directed-polymers-fluctuations.tex), the simulations behind Figures 1 and 2, and numerical checks of some identities and inequalities of the proofs.

## The objects, from scratch

This section explains the objects of the manuscript without assuming any knowledge of statistical physics. It goes from a small example computed by hand to the statement of the main theorem.

### 1. A directed polymer on a small grid

Place a random number, called a weight, on each site of a grid. A walker starts at the origin. At each unit of time it moves one step forward, and one step up or down. It collects the weights of the sites that it visits, and the sum of these weights is the energy of its path. The grid of weights is the environment, and the path is a directed polymer: *directed* because it always moves forward in time. The name comes from physics, where such a path models a long molecule stretched in one direction through a medium with impurities.

The polymer does not simply take the path of largest energy. Every path is possible, and a path with energy $H$ receives a probability proportional to $e^{\beta H}$. The number $\beta\ge0$ is called the inverse temperature. At $\beta=0$ all paths are equally likely; for large $\beta$ the paths of large energy dominate.

![A polymer of three steps, computed by hand](assets/polymer-tiny-example.png)

> Made for this page. (a) Weights on the sites that a path of three steps can reach. The eight paths start at the origin; the thick one has the largest energy, $1+2+1=4$. (b) The energy of each path, the sum of the weights that it visits, and its probability under the polymer measure for $\beta=1$, which is proportional to $e^{\text{energy}}$.

### 2. The partition function and the free energy

The partition function $Z$ is the average of $e^{\beta H}$ over all paths, each path of the walk being counted with its probability, here $1/8$. The free energy is its logarithm, $A=\log Z$. In the example, with $\beta=1$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-tiny-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-tiny-light.svg">
    <img alt="Partition function and free energy of the small example" src="assets/eq-tiny-light.svg">
  </picture>
</p>

The free energy is a softened maximum of the energies. It always lies between $\beta$ times the average energy of the paths, here $1.5$, and $\beta$ times the largest energy, here $4$. At $\beta=0$ it equals $0$, and as $\beta$ grows, $A/\beta$ tends to the largest energy. It measures how much a random environment can offer to a path that is free to choose its route.

In the manuscript the walk is a Brownian motion $B$ in $\mathbb{R}^d$, the grid is replaced by a random field $\omega(t,x)$ of time and space, and the sum of the weights becomes an integral:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-partition-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-partition-light.svg">
    <img alt="Partition function and free energy of a directed polymer" src="assets/eq-partition-light.svg">
  </picture>
</p>

For a reader from stochastic calculus, $Z_t$ is a Feynman–Kac expectation with the random potential $\beta\\,\omega$, like the price of a claim under a random interest rate that depends on time and on the position of the underlying.

On a large grid, the temperature changes the picture.

![Paths of a directed polymer at two temperatures](assets/polymer-paths.png)

> Made for this page, with simulated values that enter no proof. The same model on a grid of length $80$, with independent standard normal weights (darker squares have larger weights). Eight paths are drawn exactly from the polymer measure in the same environment. (a) At high temperature the environment hardly matters, and the paths look like random walks. (b) At low temperature the paths gather along routes of large total weight.

### 3. KPZ: a randomly growing interface

Now let the endpoint vary. Write $Z(t,x)$ for the partition function of the paths that end at the position $x$ at time $t$, and $h(t,x)=\log Z(t,x)$ for their free energy. For each $t$, the function $x\mapsto h(t,x)$ is a profile, like the height of a surface. As $t$ grows, this profile rises and becomes rough.

![The free energy as a growing interface](assets/kpz-interface.png)

> Made for this page, with simulated values that enter no proof. A lattice polymer with steps $-1$, $0$, or $+1$, standard normal weights, $\beta=1$, a flat start $Z(0,x)=1$, and $500$ sites on a circle. (a) The profiles $x\mapsto\log Z(t,x)$ at four times: the height grows linearly. (b) The same profiles minus their average over $x$: the roughness also grows, much more slowly than the height. Its standard deviation over $x$ is $2.2$ at $t=25$ and $8.5$ at $t=1600$.

Rough interfaces of this kind appear in many growth phenomena, for instance the front of a burning sheet of paper or the edge of a bacterial colony. Kardar, Parisi, and Zhang (1986) proposed one equation for all of them, now called the KPZ equation:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-kpz-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-kpz-light.svg">
    <img alt="The Kardar-Parisi-Zhang equation" src="assets/eq-kpz-light.svg">
  </picture>
</p>

The first term smooths the profile: a peak spreads to its neighbors. The second term makes the surface grow along its normal direction, so that sloped parts gain height faster. The third term is random noise. For a polymer in a continuous environment, the free energy $h=\log Z$ solves this equation, with a noise given by the environment (Theorem 1.1 and Corollary 1.5 of the manuscript treat noise that is white in time and smooth in space).

### 4. What is known about the fluctuations

The free energy grows linearly, $A_t\approx\lambda t$, and the manuscript studies the size of $A_t-\lambda t$.

- Along one fixed path, the energy is a sum of $t$ independent pieces. Its variance is then of the order $t$, and its fluctuations of the order $t^{1/2}$.
- The polymer chooses its path according to the environment, and this choice reduces the fluctuations. In dimension one, the variance is of the order $t^{2/3}$, so that the fluctuations are of the order $t^{1/3}$; this has been proved for models with explicit stationary measures.
- In dimension three and higher at high temperature, the fluctuations of the free energy with a free endpoint stay bounded. In dimension two, and at low temperature in every dimension, the exponent is not known.
- For general lattice polymers, the best bound on the variance is of the order $t/\log t$ (Alexander and Zygouras 2013), barely below the order $t$ of a fixed path.

The manuscript proves two upper bounds on the variance.

- In dimension one, for the KPZ equation with a noise that is smooth in space and a flat start, the variance is at most of the order $t^{2/3+\delta}$ for every $\delta\gt 0$. No stationary measure is known explicitly for this noise.
- In every dimension and at every temperature, the variance is at most of the order $t^{1-\varepsilon}$ for some $\varepsilon\gt 0$, for polymers in continuous space whose environment is invariant under shears. The proof gives no useful value of $\varepsilon$.

### 5. Invariance under shears

A shear moves each time slice sideways in proportion to time: the point $(t,x)$ goes to $(t,x-vt)$. It turns a straight segment of slope $v$ into a horizontal one.

![Invariance under shears](assets/shear-invariance.png)

> Made for this page. (a) An environment made of random points with a uniform density (a Poisson cloud), and a segment of slope $v=0.6$. (b) The same points after the shear $(t,x)\mapsto(t,x-vt)$: the segment becomes horizontal, and the cloud is again a Poisson cloud with the same density. The two pictures have the same distribution.

For environments such as a Poisson cloud or a Gaussian noise that is independent in time, the sheared environment has the same distribution as the original one, because a shear preserves areas. As a consequence, the free energy between two points has a distribution that depends only on the time between them, and not on the direction from one to the other. Lattice models do not have this property, because the grid has preferred directions. In the proof, this symmetry plays the role that rotation invariance plays in the work of Armstrong and Bou-Rabee (2026) on first-passage percolation.

## Results

### Dimension one

Let $h$ be the solution of the KPZ equation in dimension one with a Gaussian noise that is white in time and smooth in space, started from $h(0,\cdot)=0$. For all $x\in\mathbb{R}$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-dimension-one-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-dimension-one-light.svg">
    <img alt="Variance bound for the KPZ equation in dimension one" src="assets/eq-dimension-one-light.svg">
  </picture>
</p>

where the constant $C_\delta$ depends only on $\delta$ and on the equation (Theorem 1.1). The same order holds for all moments. The polymer stays within a distance $t^{2/3+\delta}$ of its starting point, up to a probability smaller than any power of $1/t$.

![Orders of the known variance bounds and simulated values in dimension one](assets/variance-bounds-dimension-one.png)

> Figure 1 of the manuscript. Variance of the KPZ height in dimension one, divided by $t$, on logarithmic scales. The circles are simulated values, with bars of two standard errors. The lines show the orders of three upper bounds: $t$ (Gaussian concentration), $t/\log t$ (proved for lattice polymers by Alexander and Zygouras in 2013), and $t^{2/3}$ (Theorem 1.1, up to the factor $t^\delta$, which is omitted here). Each line carries the smallest constant for which it lies above the simulated values; the constants of the theorems are not computed. With these constants, the second line is about $7$ times higher than the third one at $t=10^6$, and about $49$ times higher at $t=10^9$.

The proof writes the variance of $h(t,0)-h(t,\ell)$ with the time that two polymers in the same environment spend close to each other before they meet. In dimension one two polymers cannot cross without meeting, so this variance is at most of the order $\ell$, up to a factor smaller than any power of $t$. Beyond the distance $t^{2/3+\delta}$ the two values are almost independent, which gives the bound.

### Every dimension

The energy of the polymer is independent in time, local in space, and invariant in distribution under shears, and it has an exponential moment (Assumption 1.2). Examples are the Brownian polymer in a Gaussian or Poisson environment and polymers with random kicks. Under this assumption there are constants $\varepsilon\in\\,]0,1[$ and $C\lt \infty$, which depend only on the dimension and on the constants of Assumption 1.2, such that for all integers $t\ge1$ and all endpoints $x,y\in\mathbb{R}^d$

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-main-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-main-light.svg">
    <img alt="Exponential concentration of the free energy and the variance bound" src="assets/eq-main-light.svg">
  </picture>
</p>

Here $A(0,x;t,y)$ is the free energy of the polymers from $(0,x)$ to $(t,y)$, and $\lambda$ is its growth rate.

| Statement | Bound | Reference |
| :--- | :--- | :--- |
| KPZ equation in dimension one, noise white in time and smooth in space | Var <i>h</i>(<i>t</i>, <i>x</i>) ≤ <i>C</i><sub><i>δ</i></sub><i>t</i><sup>2/3+<i>δ</i></sup> for every <i>δ</i> &gt; 0 | Theorem&nbsp;1.1 |
| Point-to-point free energy | the bound displayed above | Theorem&nbsp;1.3 |
| Flat initial condition and transverse displacement | the same bound, and E max<sub><i>τ</i> ≤ <i>t</i></sub> &#124;<i>γ</i>(<i>τ</i>)&#124;<sup>2</sup> ≤ <i>C</i> <i>t</i><sup>(3−<i>ε</i>)/2</sup> | Theorem&nbsp;1.4 |
| KPZ equation in every dimension, noise white in time and smooth in space | Var <i>h</i>(<i>t</i>, <i>x</i>) ≤ 2<i>C</i><sup>2</sup><i>t</i><sup>1−<i>ε</i></sup> | Corollary&nbsp;1.5 |
| Temperature zero, inviscid Burgers equation with random kicks | the bound of Theorem&nbsp;1.3 | Corollary&nbsp;1.6 |

If the energy is bounded in a suitable sense, the constants are uniform for small temperatures, which gives the case of temperature zero.

The method in every dimension is the induction on scales that Armstrong and Bou-Rabee (2026) developed for first-passage percolation with a rotationally invariant environment. Here the invariance under shears replaces the invariance under rotations. Three points change: there are no geodesics at positive temperature, so the proof works with the polymer measure and compares partition functions with different endpoints; the energies are unbounded, and no concentration inequality is available in advance; and the invariance under shears holds exactly for all slopes.

![Structure of the proofs (Figure 3 of the manuscript)](assets/proof-structure.png)

The proof in every dimension is an induction on the length: if the bound holds up to the length $N/2$, it holds for $N$ with half of the constant. The polymer is cut into slabs whose free energies are independent. The Efron–Stein inequality alone only reproduces the bound of the previous scale. After an average over translations of the endpoints, each block of noise has a small influence, and the inequality of Benaïm and Rossignol gives an additional factor that tends to zero as the number of slabs grows.

![Slabs and blocks in dimension one](assets/slabs-and-blocks.png)

> Figure 4 of the manuscript (schematic, $d=1$). The horizontal axis is time, and the blocks of each slab have their own offset. The curves are polymers with translated endpoints. A block influences only the polymers that pass near it.

## Illustration

This figure complements the manuscript. It shows simulated values and is not used in the proofs.

![Estimated standard deviation of the free energy in dimensions one to three](assets/fluctuations-by-dimension.png)

> Figure 2 of the manuscript. Estimated standard deviation of the free energy with a flat initial condition, for polymers with random kicks of standard deviation $a$, on logarithmic scales; the bars show one standard error. The dashed line has slope $1/2$, which corresponds to a variance of the order $t$. In dimension one the growth agrees with the exponent $1/3$. In dimension two, and in dimension three with strong disorder, the growth is slower. With weak disorder in dimension three the fluctuations stay almost constant.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_steps.py`](verification/check_steps.py) | Tests some inequalities of the proof on small explicit examples. |
| [`check_identities.py`](verification/check_identities.py) | Tests by simulation the two identities behind the proof in dimension one. |
| [`simulate_kpz.py`](verification/simulate_kpz.py) | Simulates the KPZ equation in dimension one and estimates the variance of its solution (Figure 1). |
| [`simulate.py`](verification/simulate.py) | Simulates the polymer with random kicks on a periodic grid and estimates the standard deviation of its free energy (Figure 2). |
| [`concept_figure.py`](verification/concept_figure.py) | Draws the lattice polymer paths shown on this page. |
| [`examples_figure.py`](verification/examples_figure.py) | Draws the small example, the growing interface, and the shear shown on this page. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_steps.py
python concept_figure.py
python examples_figure.py
python check_identities.py 4 700 1 0.1          # time, samples, seed, grid step
for s in 1 2 3 4 5 6; do python simulate_kpz.py $s block$s.npz; done
python simulate_kpz.py average block1.npz block2.npz block3.npz block4.npz block5.npz block6.npz
python simulate.py 1 8192 4096 24 1.0 d1.txt    # dimension, grid size, steps, samples, kick size, output
python simulate.py 2 512 512 4 2.0 d2.txt
python simulate.py 3 96 128 3 3.0 d3_strong.txt
python simulate.py 3 96 128 3 1.0 d3_weak.txt
```

The script `check_steps.py` runs in a few seconds. The simulations of Figures 1 and 2 take several minutes or more.

## Build the manuscript

```sh
cd paper
latexmk -pdf directed-polymers-fluctuations.tex
```

## Citation

```bibtex
@misc{portier2026polymers,
  title  = {Fluctuation bounds for directed polymers and the {KPZ} equation in every dimension},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint}
}
```
