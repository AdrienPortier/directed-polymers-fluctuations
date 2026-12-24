# Fluctuation bounds for directed polymers and the KPZ equation in every dimension

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/directed-polymers-fluctuations.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The free energy $A_t$ of a directed polymer of length $t$ in a random environment grows linearly, $A_t\approx\lambda t$. Its fluctuations are expected to be of the order $t^{1/3}$ in dimension one and smaller in higher dimensions, but for most models even a variance of the order $t^{1-\varepsilon}$ had not been proved: for lattice polymers the best general bound is of the order $t/\log t$. The [manuscript](paper/directed-polymers-fluctuations.pdf) proves such a bound in every dimension and for every strength of the disorder, for polymers in $\mathbb{R}^d$ whose environment is invariant in distribution under shears. This repository contains the [LaTeX source](paper/directed-polymers-fluctuations.tex), the simulation behind Figure 1, and numerical checks of some inequalities of the proof.

## Results

The energy of the polymer is independent in time, local in space, and invariant in distribution under shears, and it has an exponential moment (Assumption 1.1). Examples are the Brownian polymer in a Gaussian or Poisson environment and polymers with random kicks. Under this assumption there are constants $\varepsilon\in\,]0,1[$ and $C<\infty$, which depend only on the dimension and on the constants of Assumption 1.1, such that for all integers $t\ge1$ and all endpoints $x,y\in\mathbb{R}^d$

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
| Point-to-point free energy | the bound displayed above | Theorem 1.2 |
| Flat initial condition and transverse displacement | the same bound, and $\mathrm{E}\max_{\tau\le t}\lvert\gamma(\tau)\rvert^2\le C\,t^{(3-\varepsilon)/2}$ | Theorem 1.3 |
| KPZ equation, noise white in time and smooth in space | $\mathrm{Var}\,h(t,x)\le2C^2t^{1-\varepsilon}$ | Corollary 1.4 |
| Temperature zero, inviscid Burgers equation with random kicks | the bound of Theorem 1.2 | Corollary 1.5 |

If the energy is bounded in a suitable sense, the constants are uniform for small temperatures, which gives the case of temperature zero.

The method is the induction on scales that Armstrong and Bou-Rabee (2026) developed for first-passage percolation with a rotationally invariant environment. Here the invariance under shears replaces the invariance under rotations. Three points change: there are no geodesics at positive temperature, so the proof works with the polymer measure and compares partition functions with different endpoints; the energies are unbounded, and no concentration inequality is available in advance; and the invariance under shears holds exactly for all slopes.

![Structure of the proof (Figure 2 of the manuscript)](assets/proof-structure.png)

The proof is an induction on the length: if the bound holds up to the length $N/2$, it holds for $N$ with half of the constant. The polymer is cut into slabs whose free energies are independent. The Efron–Stein inequality alone only reproduces the bound of the previous scale. After an average over translations of the endpoints, each block of noise has a small influence, and the inequality of Benaïm and Rossignol gives an additional factor that tends to zero as the number of slabs grows.

![Slabs and blocks in dimension one](assets/slabs-and-blocks.png)

> Figure 3 of the manuscript (schematic, $d=1$). The horizontal axis is time, and the blocks of each slab have their own offset. The curves are polymers with translated endpoints. A block influences only the polymers that pass near it.

## Illustration

This figure complements the manuscript. It shows simulated values and is not used in the proofs.

![Estimated standard deviation of the free energy in dimensions one to three](assets/fluctuations-by-dimension.png)

> Figure 1 of the manuscript. Estimated standard deviation of the free energy with a flat initial condition, for polymers with random kicks of standard deviation $a$, on logarithmic scales; the bars show one standard error. The dashed line has slope $1/2$, which corresponds to a variance of the order $t$. In dimension one the growth agrees with the exponent $1/3$. In dimension two, and in dimension three with strong disorder, the growth is slower. With weak disorder in dimension three the fluctuations stay almost constant.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_steps.py`](verification/check_steps.py) | Tests some inequalities of the proof on small explicit examples. |
| [`simulate.py`](verification/simulate.py) | Simulates the polymer with random kicks on a periodic grid and estimates the standard deviation of its free energy. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_steps.py
python simulate.py 1 8192 4096 24 1.0 d1.txt    # dimension, grid size, steps, samples, kick size, output
python simulate.py 2 512 512 4 2.0 d2.txt
python simulate.py 3 96 128 3 3.0 d3_strong.txt
python simulate.py 3 96 128 3 1.0 d3_weak.txt
```

The checks run in a few seconds; the four simulations of Figure 1 take much longer.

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
