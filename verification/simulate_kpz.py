"""Variance of the solution h of the KPZ equation in dimension one, with flat initial condition and a noise that is white in
time and smooth in space (Figure 1). nu = 1; phi is proportional to exp(-1/(1-x^2)) on ]-1,1[, with integral of phi^2 equal to 1.
Splitting scheme for u = exp(h/nu) on a circle of length 1024: heat kernel (a positive truncated convolution, so that small
values of u keep their relative accuracy), then multiplication by the exponential of the noise.

One block of 8 independent copies:   python simulate_kpz.py SEED block.npz [T]        (T = 1024 by default)
Average of several blocks:           python simulate_kpz.py average block1.npz block2.npz ...
"""
import sys
import numpy as np
from scipy import fft
from scipy.ndimage import convolve1d


def block(seed, out, T):
    rng = np.random.default_rng(seed)
    nu, dt, dx, N, B = 1.0, 0.1, 0.25, 4096, 8
    x = (np.arange(N) - N // 2) * dx
    phi = np.where(np.abs(x) < 1, np.exp(-1 / np.maximum(1 - x**2, 1e-12)), 0.0)
    phi /= np.sqrt((phi**2).sum() * dx)
    noise = np.fft.rfft(np.fft.ifftshift(phi)) * dx * np.sqrt(dt / dx)
    j = np.arange(-10, 11)
    ker = np.exp(-(j * dx)**2 / (2 * nu * dt)); ker /= ker.sum()
    times = sorted(t for t in {int(round(2 ** (i / 2))) for i in range(21)} if t <= T)
    u, shift, m1, m2 = np.ones((B, N)), np.zeros((B, 1)), [], []
    for i in range(1, int(round(T / dt)) + 1):
        u = convolve1d(u, ker, axis=-1, mode='wrap')
        u *= np.exp(fft.irfft(fft.rfft(rng.standard_normal((B, N)), axis=-1) * noise, n=N, axis=-1) / nu)
        m = u.mean(-1, keepdims=True); u /= m; shift += np.log(m)
        if i % 10 == 0 and i // 10 in times:
            h = nu * (np.log(u) + shift)
            m1.append(h.mean(-1)); m2.append((h**2).mean(-1))          # averages over space, one value per copy
    np.savez(out, times=np.array(times), m1=np.array(m1), m2=np.array(m2))


def average(files):
    d = [np.load(f) for f in files]
    t = d[0]['times']; m1 = np.concatenate([x['m1'] for x in d], 1); m2 = np.concatenate([x['m2'] for x in d], 1)
    n = m1.shape[1]; var = m2.mean(1) - m1.mean(1)**2
    s1, s2 = m1.sum(1, keepdims=True), m2.sum(1, keepdims=True)
    jack = (s2 - m2) / (n - 1) - ((s1 - m1) / (n - 1))**2               # leave one copy out
    se = np.sqrt((n - 1) / n * ((jack - jack.mean(1, keepdims=True))**2).sum(1))
    print('%d copies\n    t   variance  std. error   variance/t   variance/t^(2/3)' % n)
    for a, v, e in zip(t, var, se):
        print('%5d  %9.3f  %10.3f  %11.4f  %17.4f' % (a, v, e, v / a, v / a**(2 / 3)))


if sys.argv[1] == 'average':
    average(sys.argv[2:])
else:
    block(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 1024.0)
