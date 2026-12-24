"""Figure of the README: what a directed polymer is, on the simplest lattice model in dimension one.

The environment is a grid of independent standard normal weights omega(t, x). A path is a simple random walk; under the
polymer measure a path of length T has probability proportional to 2^{-T} exp(beta * sum of the weights it visits).
Paths are drawn exactly: the partition functions are computed forward, and a path is then drawn backward from its end.
Usage: python concept_figure.py [output folder]   (default: ../assets)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

plt.rcParams.update({'font.family': 'serif', 'font.size': 13, 'text.usetex': True,
                     'text.latex.preamble': r'\usepackage[T1]{fontenc}\usepackage{lmodern,amsmath}'})
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets')
BLUE = '#1f6feb'
T, W, PATHS = 80, 80, 8
rng = np.random.default_rng(11)
omega = rng.standard_normal((T + 1, 2 * W + 1))            # omega[t, x + W]
xs = np.arange(-W, W + 1)
parity = (xs[None, :] + np.arange(T + 1)[:, None]) % 2 == 0


def log_partition(beta):
    logz = np.full((T + 1, 2 * W + 1), -np.inf)
    logz[0, W] = 0.0
    for t in range(1, T + 1):
        left, right = np.full(2 * W + 1, -np.inf), np.full(2 * W + 1, -np.inf)
        left[1:], right[:-1] = logz[t - 1, :-1], logz[t - 1, 1:]
        logz[t] = np.logaddexp(left, right) - np.log(2) + beta * omega[t]
        logz[t][~parity[t]] = -np.inf
    return logz


def draw(beta, logz):
    paths = []
    for _ in range(PATHS):
        p = np.exp(logz[T] - logz[T].max()); p /= p.sum()
        x = rng.choice(2 * W + 1, p=p)
        path = [x]
        for t in range(T, 0, -1):
            cand = [c for c in (x - 1, x + 1) if 0 <= c <= 2 * W]
            w = np.array([logz[t - 1, c] for c in cand]); w = np.exp(w - w.max()); w /= w.sum()
            x = cand[rng.choice(len(cand), p=w)]
            path.append(x)
        paths.append(np.array(path[::-1]) - W)
    return paths


fig, axes = plt.subplots(2, 1, figsize=(10.6, 9.0), sharex=True)
for ax, beta, title in zip(axes, (0.15, 1.5), (r'(a) High temperature, $\beta=0.15$: paths look like random walks',
                                                  r'(b) Low temperature, $\beta=1.5$: paths follow favorable channels')):
    ax.imshow(omega.T, origin='lower', extent=(-0.5, T + 0.5, -W - 0.5, W + 0.5), cmap='Greys', vmin=-3, vmax=7.5,
              aspect='auto', interpolation='nearest')
    for path in draw(beta, log_partition(beta)):
        ax.plot(np.arange(T + 1), path, color=BLUE, lw=1.4, alpha=0.9,
                path_effects=[pe.Stroke(linewidth=3.0, foreground='white'), pe.Normal()])
    ax.set_xlim(0, T); ax.set_ylim(-26, 26)
    ax.set_ylabel(r'position $x$')
    ax.set_title(title, loc='left', fontsize=14)
axes[1].set_xlabel(r'time $t$ (direction of the polymer)')
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'polymer-paths.png'), dpi=150, facecolor='white')
print('wrote', os.path.join(OUT, 'polymer-paths.png'))
