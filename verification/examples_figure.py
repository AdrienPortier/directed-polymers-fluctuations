"""Figures of the README that explain the objects from scratch: a polymer on a tiny grid computed by hand, a growing KPZ
interface, and the invariance under shears.

Usage: python examples_figure.py [output folder]   (default: ../assets)
"""
import itertools, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

plt.rcParams.update({'font.family': 'serif', 'font.size': 13, 'text.usetex': True,
                     'text.latex.preamble': r'\usepackage[T1]{fontenc}\usepackage{lmodern,amsmath}'})
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets')
INK, GREY, BLUE, ORANGE = '#1f2328', '#6e7781', '#1f6feb', '#bc4c00'

# ---------- 1. A polymer of length 3, computed by hand ----------
W = {(1, -1): 1, (1, 1): 0, (2, -2): -1, (2, 0): 2, (2, 2): 0, (3, -3): 0, (3, -1): 1, (3, 1): -1, (3, 3): 2}
paths = []
for steps in itertools.product((-1, 1), repeat=3):
    pos = [0]
    for s in steps:
        pos.append(pos[-1] + s)
    paths.append((pos, sum(W[(t, pos[t])] for t in (1, 2, 3))))
paths.sort(key=lambda p: -p[1])
BETA = 1.0
Z = sum(math.exp(BETA * h) for _, h in paths) / 8
print('Z =', Z, 'A = log Z =', math.log(Z), 'mean energy =', sum(h for _, h in paths) / 8, 'max =', paths[0][1])

fig = plt.figure(figsize=(10.6, 5.4))
ax = fig.add_axes([0.07, 0.12, 0.37, 0.75])
for pos, h in paths:                                     # all eight paths, thin
    ax.plot(range(4), pos, color=GREY, lw=1.0, zorder=1)
best = paths[0][0]
ax.plot(range(4), best, color=BLUE, lw=3.2, zorder=2, label='path of largest energy')
ax.plot(0, 0, 'o', color=INK, ms=9, zorder=3)
for (t, x), w in W.items():
    ax.text(t, x, r'$%+d$' % w if w else r'$0$', ha='center', va='center', fontsize=13, zorder=4,
            bbox=dict(boxstyle='circle,pad=0.28', fc='white', ec=INK, lw=1.0))
ax.text(0, 0.42, 'start', ha='center', fontsize=12)
ax.set_xlim(-0.4, 3.4); ax.set_ylim(-3.6, 3.6); ax.set_xticks([0, 1, 2, 3]); ax.set_yticks(range(-3, 4))
ax.set_xlabel(r'time $t$'); ax.set_ylabel(r'position $x$')
ax.spines[['top', 'right']].set_visible(False)
ax.set_title('(a) Weights of the environment', loc='left', fontsize=14)

bx = fig.add_axes([0.62, 0.12, 0.37, 0.75])
labels = [r'$%s$' % ','.join('%d' % v for v in pos[1:]) for pos, _ in paths]
probs = [math.exp(BETA * h) / 8 / Z for _, h in paths]
y = np.arange(8)[::-1]
bx.barh(y, probs, color=[BLUE] + [GREY] * 7, height=0.62)
for yi, (pos, h), p in zip(y, paths, probs):
    bx.text(p + 0.01, yi, r'energy $%d$, probability $%.3f$' % (h, p), va='center', fontsize=11.5)
bx.set_yticks(y); bx.set_yticklabels(labels, fontsize=11.5)
bx.set_xlim(0, 1.25); bx.set_xlabel(r'probability under the polymer measure, $\beta=1$')
bx.set_ylabel(r'positions at $t=1,2,3$', fontsize=12)
bx.spines[['top', 'right']].set_visible(False)
bx.set_title('(b) The eight paths', loc='left', fontsize=14)
fig.savefig(os.path.join(OUT, 'polymer-tiny-example.png'), dpi=150, facecolor='white')
plt.close(fig)

# ---------- 2. A growing interface: h(t, x) = log Z(t, x) for the lattice polymer, flat start ----------
rng = np.random.default_rng(3)
L, TMAX, B = 500, 1600, 1.0          # lazy walk (steps -1, 0, +1), so that all sites are coupled
logz = np.zeros(L)
snap = {}
for t in range(1, TMAX + 1):
    logz = np.logaddexp(np.logaddexp(np.roll(logz, 1), np.roll(logz, -1)), logz) - np.log(3) + B * rng.standard_normal(L)
    if t in (25, 100, 400, 1600):
        snap[t] = logz.copy()
fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.6, 8.6), sharex=True)
shades = ['#afb8c1', '#6e7781', '#24292f', BLUE]
for (t, h), c in zip(snap.items(), shades):
    ax.plot(np.arange(L), h, color=c, lw=1.5, label=r'$t=%d$' % t)
    bx.plot(np.arange(L), h - h.mean(), color=c, lw=1.5)
ax.set_xlim(0, L - 1)
ax.set_ylabel(r'height $h(t,x)=\log Z(t,x)$'); bx.set_ylabel(r'$h(t,x)-$ its average in $x$')
bx.set_xlabel(r'position $x$')
for a in (ax, bx):
    a.spines[['top', 'right']].set_visible(False)
ax.legend(loc='upper left', frameon=False, fontsize=12, ncol=4)
ax.set_ylim(-40, 820)
ax.set_title('(a) The height grows linearly in time', loc='left', fontsize=14)
bx.set_title('(b) The same profiles, centered: the roughness grows, more slowly', loc='left', fontsize=14)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'kpz-interface.png'), dpi=150, facecolor='white')
plt.close(fig)
print('roughness (standard deviation in x):', {t: round(float(h.std()), 2) for t, h in snap.items()})

# ---------- 3. Invariance under shears ----------
rng = np.random.default_rng(5)
T, V = 10.0, 0.6
n = rng.poisson(10 * T * 16.5)
pts = np.column_stack([rng.uniform(0, T, n), rng.uniform(-3, 13.5, n)])
fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.6), sharey=True)
for k, ax in enumerate(axes):
    shown = pts if k == 0 else np.column_stack([pts[:, 0], pts[:, 1] - V * pts[:, 0]])
    ax.scatter(shown[:, 0], shown[:, 1], s=6, color=GREY, lw=0)
    end = V * T if k == 0 else 0.0
    ax.plot([0, T], [0, end], color=BLUE, lw=2.4)
    ax.plot([0, T], [0, end], 'o', color=BLUE, ms=7, clip_on=False, zorder=5)
    ax.set_xlim(0, T); ax.set_ylim(-3, 7.5)
    ax.set_xlabel(r'time $t$')
    ax.spines[['top', 'right']].set_visible(False)
axes[0].set_ylabel(r'position $x$')
axes[0].set_title(r'(a) Environment, and a segment of slope $v$', loc='left', fontsize=14)
axes[1].set_title(r'(b) After the shear $(t,x)\mapsto(t,x-vt)$', loc='left', fontsize=14)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'shear-invariance.png'), dpi=150, facecolor='white')
print('wrote', OUT)
