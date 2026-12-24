# Kicked model with viscosity 1 and flat start: u_n = G_1 * (exp(w_n) u_{n-1}), h_n = log u_n, u_0 = 1.
# G_1 is the Gaussian density of variance 1; w_n = amplitude * (white noise averaged with a bump of support radius 1).
# The convolution is computed in real space with a positive truncated kernel, so that small values of u keep their relative
# accuracy. Output: n, standard deviation of h_n(0), its standard error over the independent samples, mean of h_n / n.
# usage: simulate.py d size steps samples amplitude outputfile
import sys
import numpy as np, scipy.fft as F
from scipy.ndimage import convolve1d


def run(d, size, steps, samples, amp, seed, dx=0.5):
    rng = np.random.default_rng(seed)
    shape, ax = (size,)*d, tuple(range(1, d + 1))
    c = (np.arange(size) + size//2) % size - size//2
    r2 = sum(np.meshgrid(*[(c*dx)**2]*d, indexing='ij'))
    bump = np.where(r2 < 1, np.exp(-1/np.maximum(1 - r2, 1e-9)), 0.)
    B = F.rfftn(bump/np.sqrt((bump**2).sum()))                                # variance of w is amp^2
    r = np.arange(-round(7/dx), round(7/dx) + 1)*dx
    g = np.exp(-r**2/2); g /= g.sum()
    h, out = np.zeros((samples,) + shape), []
    marks = sorted({int(round(2**(j/2))) for j in range(40)})
    for n in range(1, steps + 1):
        h = h + F.irfftn(F.rfftn(rng.standard_normal(h.shape), axes=ax, workers=3)*B, s=shape, axes=ax, workers=3)*amp
        top = h.max(axis=ax, keepdims=True)
        u = np.exp(h - top)
        for a in ax:
            u = convolve1d(u, g, axis=a, mode='wrap')
        h = np.log(u) + top
        if n in marks:
            v = ((h - h.mean())**2).mean(axis=ax)                               # stationary in x: average over space and samples
            out.append((n, np.sqrt(v.mean()), v.std(ddof=1)/np.sqrt(samples)/2/np.sqrt(v.mean()), h.mean()/n))
    return out


if __name__ == '__main__':
    d, size, steps, samples = map(int, sys.argv[1:5]); amp = float(sys.argv[5])
    with open(sys.argv[6], 'w') as f:
        f.write('# d=%d size=%d dx=0.5 amplitude=%g samples=%d\n' % (d, size, amp, samples))
        for row in run(d, size, steps, samples, amp, 1000*d + int(10*amp)):
            f.write('%d %.4f %.4f %.4f\n' % row)
