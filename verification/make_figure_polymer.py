"""Coordinates of the introductory figure: a random medium with three paths, and the interface h(t, .).

Random kicks: omega_i(x) = int phi(x - z) zeta_i(dz), with phi proportional to exp(-1/(1-x^2)) on ]-1,1[
and int phi^2 = 1, temperature nu = 1. Usage: python make_figure_polymer.py
"""
import numpy as np

rng = np.random.default_rng(7)
dx = 0.25
u = np.arange(-1, 1 + dx / 2, dx)
phi = np.where(abs(u) < 1, np.exp(-1 / np.clip(1 - u**2, 1e-12, None)), 0.0)
phi /= np.sqrt((phi**2).sum() * dx)


def field(steps, m):
    z = rng.standard_normal((steps, m)) * np.sqrt(dx)
    f = np.fft.fft(z, axis=1)
    k = np.zeros(m)
    for v, w in zip(np.rint(u / dx).astype(int), phi):
        k[v % m] += w
    return np.fft.ifft(f * np.fft.fft(k), axis=1).real


# (a) medium and paths
T, half = 16, 5.75
m = 128
om = field(T, m)
xs = (np.arange(m) - m // 2) * dx
cost = (xs[:, None] - xs[None, :]) ** 2 / 2          # nu = 1 per unit time
# maximizer of energy - cost
v = -cost[:, m // 2]
back = []
for i in range(T):
    if i:
        s = v[None, :] - cost
        back.append(s.argmax(1)); v = s.max(1)
    v = v + om[i]
j = int(v.argmax()); best = [j]
for b in reversed(back):
    j = int(b[j]); best.append(j)
best = [m // 2] + best[::-1]
straight = [m // 2] * (T + 1)
greedy = [m // 2]
for i in range(T):
    w = np.where(abs(xs - xs[greedy[-1]]) <= 3, om[i], -9)
    greedy.append(int(w.argmax()))


def energy(p):
    e = sum(om[i][p[i + 1]] for i in range(T))
    c = sum((xs[p[i + 1]] - xs[p[i]]) ** 2 / 2 for i in range(T))
    return e, c, e - c


out = open('polymer_coordinates.tex', 'w')
keep = [k for k in range(m) if abs(xs[k]) <= half + 1e-9]
print('rows', len(keep), 'range', om[:, keep].min(), om[:, keep].max())
cells = ' '.join(f'({i+1},{xs[k]:g})[{om[i][k]:.2f}]' for i in range(T) for k in keep)
out.write('\\def\\mediumcells{' + cells + '}\n')
for name, p in (('straight', straight), ('best', best), ('greedy', greedy)):
    print(name, [round(q, 2) for q in energy(p)], max(abs(xs[q]) for q in p))
    out.write(f'\\def\\path{name}{{' + ' '.join(f'({i},{xs[q]:g})' for i, q in enumerate(p)) + '}\n')

# (b) interface
m = 256
om = field(256, m)
d = np.minimum(np.arange(m), m - np.arange(m)) * dx
g = np.exp(-d**2 / 2); g /= g.sum()
G = np.fft.fft(g)
h = np.zeros(m)
for i in range(256):
    top = h.max()
    h = top + np.log(np.fft.ifft(np.fft.fft(np.exp(h - top)) * G).real) + om[i]
    if i + 1 in (1, 4, 16, 64, 256):
        print(i + 1, round(h[:161].mean(), 2), round(h[:161].std(), 2), round(h[:161].min(), 2), round(h[:161].max(), 2))
        out.write(f'\\def\\interface{"abcde"[[1,4,16,64,256].index(i+1)]}{{' + ' '.join(f'({k*dx:g},{h[k]:.2f})' for k in range(0, 161)) + '}\n')
out.close()
