# Fluctuation bounds for directed polymers and the KPZ equation in every dimension

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/directed-polymers-fluctuations.pdf)
[![Dimension one PDF](https://img.shields.io/badge/Dimension%20one-PDF-b31b1b.svg)](paper/kpz-dimension-one.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The free energy of a directed polymer typically grows linearly with time. How large are its fluctuations around that growth? The full manuscript gives a power-law improvement over the diffusive variance bound $O(t)$ for a class of continuous-space polymers in every dimension. For the one-dimensional KPZ equation with a flat initial condition and spatially smooth noise, it gives a variance upper bound with an exponent arbitrarily close to the predicted $2/3$.

| Manuscript | Files |
| :--- | :--- |
| *The KPZ equation in dimension one with spatially smooth noise* (24 December 2026 working note) | [PDF](paper/kpz-dimension-one.pdf) · [LaTeX](paper/kpz-dimension-one.tex) |
| *Fluctuation bounds for directed polymers and the KPZ equation in every dimension* | [PDF](paper/directed-polymers-fluctuations.pdf) · [LaTeX](paper/directed-polymers-fluctuations.tex) |

A directed polymer is a random path reweighted by the exponential of the energy it collects along its trajectory in a random environment. The partition function is the average of these weights over the original path measure. Its logarithm, with a temperature factor, is the free energy. For the Brownian polymer in a Gaussian environment that is white in time and smooth in space, the Feynman–Kac and Cole–Hopf formulas identify the free energy as a spatial process with the KPZ height for flat initial data.

## Results

### Dimension one

Let $h$ be the solution of the KPZ equation on $\mathbb{R}$ with $h(0,\cdot)=0$ and Gaussian noise that is white in time and smoothed in space by a smooth, compactly supported kernel. Theorem 1 of the working note and Theorem 1.1 of the full manuscript give, for every $p\ge 1$ and $\delta>0$,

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

> Figure 1 of the full manuscript. The circles show simulated values of $\operatorname{Var} h(t,0)/t$ with two standard errors. The three lines show the shapes of the variance bounds $t$, $t/\log t$ (for lattice polymers), and $t^{2/3}$ (the dimension-one upper bound with the arbitrarily small exponent omitted). Each prefactor is fitted to the simulated values. The simulation illustrates the different growth rates.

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

## Build the manuscripts

```sh
cd paper
latexmk -pdf kpz-dimension-one.tex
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
