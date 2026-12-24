# Fluctuation bounds for directed polymers and the KPZ equation in every dimension

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/directed-polymers-fluctuations.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The free energy of a directed polymer typically grows linearly with time. How large are its fluctuations around that growth? The full manuscript gives a power-law improvement over the diffusive variance bound $O(t)$ for a class of continuous-space polymers in every dimension. For the one-dimensional KPZ equation with a flat initial condition and spatially smooth noise, it gives a variance upper bound with an exponent arbitrarily close to the predicted $2/3$.

[Manuscript PDF](paper/directed-polymers-fluctuations.pdf) · [LaTeX source](paper/directed-polymers-fluctuations.tex)

## From directed polymers to the KPZ equation

### 1. A directed polymer on a small grid

Place a random number, called a weight, on each site of a grid. A walker starts at the origin. At each unit of time it moves one step forward, and one step up or down. It collects the weights of the sites that it visits, and the sum of these weights is the energy of its path. The grid of weights is the environment, and the path is a directed polymer: *directed* because it always moves forward in time. The name comes from physics, where such a path models a long molecule stretched in one direction through a medium with impurities.

Every path is possible. Its probability under the polymer measure is its original walk probability multiplied by a factor proportional to $e^{\beta H}$, where $H$ is its energy. The number $\beta\ge0$ is called the inverse temperature. At $\beta=0$ all paths are equally likely; for large $\beta$ the paths of large energy dominate.

![A polymer of three steps, computed by hand](assets/polymer-tiny-example.png)

> Made for this page. (a) Weights on the sites that a path of three steps can reach. The eight paths start at the origin; the thick one has the largest energy, $1+2+1=4$. (b) The energy of each path, the sum of the weights that it visits, and its probability under the polymer measure for $\beta=1$, which is proportional to $e^H$.

### 2. The partition function and the free energy

The partition function $Z$ is the average of $e^{\beta H}$ over all paths, each path of the walk being counted with its probability, here $1/8$. The free energy is its logarithm, $A=\log Z$. The example below uses $\beta=1$.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-tiny-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-tiny-light.svg">
    <img alt="Partition function and free energy of the small example" src="assets/eq-tiny-light.svg">
  </picture>
</p>

The free energy is a softened maximum of the energies. It always lies between $\beta$ times the average energy of the paths, here $1.5$, and $\beta$ times the largest energy, here $4$. At $\beta=0$ it equals $0$, and as $\beta$ grows, $A/\beta$ tends to the largest energy. It measures how much a random environment can offer to a path that is free to choose its route.

In a continuous-space model the walk is replaced by Brownian motion $B$ in $\mathbb{R}^d$. A random field $\omega(t,x)$ replaces the grid of weights, and the energy is integrated along the path.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-partition-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-partition-light.svg">
    <img alt="Partition function and free energy of a directed polymer" src="assets/eq-partition-light.svg">
  </picture>
</p>

The expression for $Z_t$ is a Feynman–Kac expectation, with $\beta\omega$ as the random potential.

On a large grid, the temperature changes the picture.

![Paths of a directed polymer at two temperatures](assets/polymer-paths.png)

> Made for this page, with simulated values that enter no proof. The same model on a grid of length $80$, with independent standard normal weights (darker squares have larger weights). Eight paths are drawn exactly from the polymer measure in the same environment. (a) At high temperature the environment hardly matters, and the paths look like random walks. (b) At low temperature the paths gather along routes of large total weight.

### 3. The KPZ equation as a model of random growth

Now let the endpoint vary. Write $Z(t,x)$ for the partition function of the paths that end at the position $x$ at time $t$, and $h(t,x)=\log Z(t,x)$ for their free energy. For each $t$, the function $x\mapsto h(t,x)$ is a profile, like the height of a surface. As $t$ grows, this profile rises and becomes rough.

![The free energy as a growing interface](assets/kpz-interface.png)

> Made for this page, with simulated values that enter no proof. A lattice polymer with steps $-1$, $0$, or $+1$, standard normal weights, $\beta=1$, a flat start $Z(0,x)=1$, and $500$ sites on a circle. (a) The profiles $x\mapsto\log Z(t,x)$ at four times: the height grows linearly. (b) The same profiles minus their average over $x$: the roughness also grows, much more slowly than the height. Its standard deviation over $x$ is $2.2$ at $t=25$ and $8.5$ at $t=1600$.

Rough interfaces of this kind appear in many growth phenomena, for instance the front of a burning sheet of paper or the edge of a bacterial colony. Kardar, Parisi, and Zhang (1986) proposed the following equation to model this type of growth.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-kpz-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-kpz-light.svg">
    <img alt="The Kardar-Parisi-Zhang equation" src="assets/eq-kpz-light.svg">
  </picture>
</p>

The first term smooths the profile by spreading a peak to its neighbors. The second term accounts for growth along the normal to the surface, which makes the vertical growth rate depend on the slope. The third term adds random forcing. For the Brownian polymer in the manuscript, the Feynman–Kac formula relates its partition function to the stochastic heat equation. The Cole–Hopf transform $h=\nu\log Z$, in the normalization of the manuscript, gives the KPZ height. Theorem 1.1 and Corollary 1.5 treat noise that is white in time and smooth in space.

### 4. How large are the fluctuations?

The free energy grows linearly, $A_t\approx\lambda t$. The manuscript studies the size of the fluctuations around this growth. For a fixed path receiving independent contributions of equal variance at each step, the variance grows like $t$, and the standard deviation like $t^{1/2}$. The polymer free energy averages over paths whose weights depend on the same environment. In dimension one, KPZ universality predicts variance of order $t^{2/3}$ and standard deviation of order $t^{1/3}$. The results below give a bound for one-dimensional KPZ with spatially smooth noise and a separate bound for continuous-space polymers in every dimension.

### 5. Invariance under shears

A shear moves each time slice sideways in proportion to time: the point $(t,x)$ goes to $(t,x-vt)$. It turns a straight segment of slope $v$ into a horizontal one.

![Invariance under shears](assets/shear-invariance.png)

> Made for this page. (a) An environment made of random points with a uniform density (a Poisson cloud), and a segment of slope $v=0.6$. (b) The same points after the shear $(t,x)\mapsto(t,x-vt)$: the segment becomes horizontal, and the cloud is again a Poisson cloud with the same density. The two pictures have the same distribution.

A shear preserves area, so it leaves the law of the homogeneous Poisson cloud unchanged. For Gaussian noise that is white in time and stationary in space, translating each time slice preserves the law as well. In the models covered by the manuscript, shearing a Brownian bridge straightens the segment joining its endpoints. This leaves the distribution of the point-to-point free energy unchanged, so it depends only on the elapsed time. The proof uses this symmetry in the role played by rotation invariance in the work of Armstrong and Bou-Rabee (2026) on first-passage percolation.

## Results

### Dimension one

Let $h$ be the solution of the KPZ equation on $\mathbb{R}$ with $h(0,\cdot)=0$ and Gaussian noise that is white in time and smoothed in space by a smooth, compactly supported kernel. Theorem 1.1 of the manuscript gives, for every $p\ge 1$ and $\delta>0$,

$$
\bigl\|h(t,x)-\mathbb{E}h(t,x)\bigr\|_{L^p}\le C_{p,\delta}\,t^{1/3+\delta},\qquad t\ge 1,\quad x\in\mathbb{R}.
$$

Taking $p=2$ and relabeling the arbitrarily small exponent gives the variance bound.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-dimension-one-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-dimension-one-light.svg">
    <img alt="Variance of the KPZ height at most C delta times t to the power 2/3 plus delta" src="assets/eq-dimension-one-light.svg">
  </picture>
</p>

The theorem also bounds the second moment of the spatial increment by $e^{C\sqrt{\log t}}|x-y|$ for $t\ge 2$ and $|x-y|\le t$. For every $\delta>0$, the expected polymer probability of leaving a tube of radius $t^{2/3+\delta}$ decays faster than any power of $t$.

The proof uses Gaussian integration by parts to express the derivative of the spatial increment variance through a two-polymer overlap. The fact that paths in one dimension must meet before they cross bounds the total flux of the two endpoint densities. A comparison near the diagonal controls the overlap by that flux. Finally, localization in disjoint spatial tubes gives decorrelation, and a bootstrap on the moment exponent takes it from $1/2$ to arbitrarily close to $1/3$.

### Every dimension

For continuous-space polymers in $\mathbb{R}^d$, Assumption 1.2 of the full manuscript requires independent time slabs, locality in space, invariance in law under affine shears, and an exponential moment bound on the local free energy. Theorem 1.3 gives exponential concentration of the point-to-point free energy $A(0,x;t,y)$ around its limiting linear growth $\lambda t$ for every integer $t\ge 1$.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-main-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-main-light.svg">
    <img alt="Exponential concentration on scale t to the power (1 minus epsilon)/2 and the corresponding variance bound" src="assets/eq-main-light.svg">
  </picture>
</p>

Theorem 1.4 extends the concentration bound to flat initial data and gives a bound on transverse displacement. Corollaries 1.5 and 1.6 apply the result to the KPZ equation with spatially smooth noise and to the inviscid Burgers equation with random kicks, respectively. The proof uses shear invariance to compare endpoints, then averages over translations in a multiscale induction to reduce the influence of individual noise blocks.

![Structure of the proofs in the full manuscript](assets/proof-structure.png)

## Illustration

![Simulated variance of the KPZ height and three reference growth rates](assets/variance-bounds-dimension-one.png)

> Figure 1 of the full manuscript. The circles show simulated values of Var <i>h</i>(<i>t</i>, 0)/<i>t</i> with two standard errors. The three lines show the shapes of the variance bounds $t$, $t/\log t$ (for lattice polymers), and $t^{2/3}$ (the dimension-one upper bound with the arbitrarily small exponent omitted). Each prefactor is fitted to the simulated values. The simulation illustrates the different growth rates.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_identities.py`](verification/check_identities.py) | Compares both sides of the Gaussian integration-by-parts and flux identities numerically. |
| [`simulate_kpz.py`](verification/simulate_kpz.py) | Estimates the height variance for Figure 1 on a periodic spatial grid. |
| [`check_steps.py`](verification/check_steps.py) | Checks selected inequalities on small explicit examples. |
| [`simulate.py`](verification/simulate.py) | Simulates the polymers with random kicks illustrated in Figure 2 of the full manuscript. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_steps.py
python check_identities.py 4 700 1 0.1
for seed in 1 2 3 4 5 6; do python simulate_kpz.py "$seed" "block$seed.npz"; done
python simulate_kpz.py average block1.npz block2.npz block3.npz block4.npz block5.npz block6.npz
```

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
