"""KPZ equation in dimension one with a noise white in time and smooth in space: test by simulation of two identities of Section 2.

(I)  d/dl E(F(0)-F(l))^2 = 2 E J(0,l)   (Lemma 2.1), where F is the free energy of the polymer with a free endpoint;
(II) nu int_0^T int (alpha beta' - alpha' beta) dx ds = 2 (1 - P), where P is the probability that the polymer started at 0 ends
     on the left of the polymer started at l, given the noise   (proof of Lemma 2.2). The right side is at most 1.

Splitting scheme on a circle of length 204.8: heat kernel by FFT, noise by multiplication.
Usage: python check_identities.py T SAMPLES [SEED] [DX]      (example: 4 700 1 0.1)
"""
import sys, numpy as np
rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 7)
dx = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
nu, T, dt, N = 1.0, float(sys.argv[1]), 0.05, int(round(204.8 / dx))
S = int(sys.argv[2])
n = int(round(T / dt)); L = N * dx
x = (np.arange(N) - N // 2) * dx; k = 2 * np.pi * np.fft.rfftfreq(N, dx)
heat = np.exp(-nu * k**2 * dt / 2)
phi = np.where(np.abs(x) < 1, np.exp(-1 / np.maximum(1 - x**2, 1e-12)), 0.0); phi /= np.sqrt((phi**2).sum() * dx)
phih = np.fft.rfft(np.fft.ifftshift(phi)) * dx
Phih = np.abs(phih)**2                                   # transform of Phi = phi * phi~
dPhih = 1j * k * Phih
ells = np.array([1.0, 3.0, 8.0]); a0 = N // 2 - int(round(4 / dx)); ib = [a0 + int(round(l / dx)) for l in ells]
B = 50
res_J, res_flux, res_P, prof = [], [], [], []
def step(u): return np.fft.irfft(np.fft.rfft(u, axis=-1) * heat, n=N, axis=-1)
for _ in range(S // B):
    dW = np.fft.irfft(np.fft.rfft(rng.standard_normal((B, n, N)), axis=-1) * phih, n=N, axis=-1) * np.sqrt(dt / dx)
    E = np.exp(dW / nu)
    U = np.ones((n + 1, B, N))                            # U[i] : polymer weight from time i dt to T, before the kick i
    for i in range(n - 1, -1, -1):
        v = step(U[i + 1]) * E[:, i]; U[i] = v / v.mean(-1, keepdims=True)
        if i == 0: F = nu * np.log(v)                     # up to a constant per sample, irrelevant for differences
    prof.append(F)
    starts = [a0] + ib
    p = np.zeros((len(starts), B, N))
    for m, j in enumerate(starts): p[m, :, j] = 1 / dx
    J = np.zeros((len(ib), B)); fl = np.zeros((len(ib), B))
    for i in range(n):
        q = p * U[i][None]; q /= q.sum(-1, keepdims=True) * dx      # densities at time i dt
        al, be = q[0], q[1:]
        conv = np.fft.irfft(np.fft.rfft(be, axis=-1) * np.conj(dPhih), n=N, axis=-1)   # int be(y) Phi'(y-x) dy
        J -= (al[None] * conv).sum(-1) * dx * dt
        if i > 0:
            dal = np.gradient(al, dx, axis=-1); dbe = np.gradient(be, dx, axis=-1)
            fl += nu * (al[None] * dbe - dal[None] * be).sum(-1) * dx * dt
        p = step(p * E[None, :, i]); p /= p.sum(-1, keepdims=True) * dx
    q = p; al, be = q[0], q[1:]
    A = np.cumsum(al, -1) * dx - al * dx / 2
    res_P.append(2 * (be * A[None]).sum(-1) * dx - 1)            # 2 P - 1
    res_J.append(J); res_flux.append(fl)
J = np.concatenate(res_J, 1); fl = np.concatenate(res_flux, 1); P = np.concatenate(res_P, 1); F = np.concatenate(prof, 0)
def g(m): return ((F - np.roll(F, -m, -1))**2).mean(-1)            # one value per sample (translation average)
print(f"T={T}, samples={F.shape[0]}")
print("  l    g'(l) (finite diff.)     2 E J              nu*flux     2(1-P)     max J")
for m, l in enumerate(ells):
    r = int(round(l / dx)); d = (8 * (g(r + 1) - g(r - 1)) - (g(r + 2) - g(r - 2))) / (12 * dx); j = 2 * J[m]
    print(f"{l:4.1f}  {d.mean():7.4f} +- {d.std()/len(d)**.5:.4f}   {j.mean():7.4f} +- {j.std()/len(j)**.5:.4f}   "
          f"{fl[m].mean():7.4f}   {(1-P[m]).mean():7.4f}   {J[m].max():.3f}")
