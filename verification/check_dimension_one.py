"""Polymers in dimension one with Gaussian random kicks: test by simulation of the identities of Section 2.

(A) The probabilities of a first meeting in ]i,i+1], plus the probability of no meeting before time t, sum to 1.
    The density of the pairs that have not met is D_i, and the meeting probability is twice the probability of a crossing.
(B) Lower bound of the meeting probability q_i(x,y) by the second difference of log U_i.
(C) d/dl E W^2 = 2 E J and d/dl E W^4 = 12 E[W^2 J], where W = F(l) - F(0).
(D) E log <exp(theta gamma(t))> = nu theta^2 t / 2.
(E) Cov(F(0), X) = E of the energy collected in the strip, where X is the total noise of the strip.

Usage: python check_dimension_one.py SAMPLES [SEED]
"""
import sys, numpy as np
S = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
nu, t, dx, N = 1.0, 8, 0.2, 400
x = (np.arange(N) - N // 2) * dx
phi = np.where(np.abs(x) < 1, np.exp(-1 / np.maximum(1 - x**2, 1e-12)), 0.0); phi /= np.sqrt((phi**2).sum() * dx)
r = np.arange(-(N - 1), N) * dx
def bump(u): return np.interp(u, x, phi, left=0, right=0)
grid = np.arange(-400, 401) * 0.005
Phi_f = lambda d: (np.interp(grid + d, x, phi, left=0, right=0) * np.interp(grid, x, phi, left=0, right=0)).sum() * 0.005
Dm = x[:, None] - x[None, :]
P = bump(Dm)                                            # omega = P zeta sqrt(dx)
Cov = P @ P.T * dx                                      # discrete covariance, exact for the grid model
G = np.exp(-Dm**2 / (2 * nu)); G /= np.sqrt(2 * np.pi * nu) / dx
c0 = N // 2; ell = [5, 15, 30]                           # distances 1, 3, 6
row = Cov[c0]; d = np.arange(N) - c0
dPhi = (8 * (np.roll(row, -1) - np.roll(row, 1)) - (np.roll(row, -2) - np.roll(row, 2))) / (12 * dx)
Phip = np.zeros((N, N))
for m in range(-15, 16):
    if 0 <= c0 + m < N: Phip += np.diag(np.full(N - abs(m), dPhi[c0 + m]), m)   # Phip[i,j] = Phi'(x_j - x_i)
gapA, minratio, Js, W, logm, FX = 0, np.inf, [], [], [], []
theta = 0.7; strip = np.abs(x) <= 4
for _ in range(S):
    zeta = rng.standard_normal((t, N)); om = zeta @ P.T * np.sqrt(dx)
    U = [None] * (t + 1); U[t] = np.ones(N)               # U[i]: weight after time i, without the kick at time i
    lc = 0.0
    for i in range(t - 1, -1, -1):
        U[i] = G @ (np.exp(om[i + 1] / nu) * U[i + 1] if i + 1 < t else U[t])
    F = nu * np.log(U[0]) + om[0]
    starts = [c0] + [c0 + m for m in ell]
    dens = {}
    for s in starts:
        p = np.zeros(N); p[s] = 1.0; dens[s] = []
        for i in range(t + 1):
            e = np.exp(om[i] / nu) if i < t else 1.0
            q = p * e * U[i]; dens[s].append(q / q.sum())
            p = G.T @ (p * e); p /= p.sum()
    J = [-sum(dens[c0][i] @ Phip @ dens[s][i] for i in range(t)) for s in starts[1:]]
    Js.append(J); W.append([F[s] - F[c0] for s in range(c0 - 60, c0 + 61)])
    # (D)
    end = dens[c0][t]; logm.append(np.log((end * np.exp(theta * x)).sum()))
    # (E)
    X = zeta[:, strip].sum() * np.sqrt(dx)
    inside = sum(dens[c0][i] @ P[:, strip].sum(1) * dx for i in range(t)); FX.append((F[c0], X, inside))
    # (A), (B)
    if _ < 25:
        s = c0 + ell[1]; tot = 0
        for i in range(t):
            Ut = np.exp(om[i + 1] / nu) * U[i + 1] if i + 1 < t else U[t]
            M = G * Ut[None, :]; M /= M.sum(1, keepdims=True)
            cdf = np.cumsum(M, 1) - M                     # strictly below
            Q = 2 * (M @ cdf.T) + M @ M.T                  # crossing counted twice, equality once
            a, b = dens[c0][i], dens[s][i]
            D = np.triu(np.outer(a, b) - np.outer(b, a), 1)
            assert D.min() > -1e-12
            tot += (D * Q).sum()
            for m in (2, 6, 10):
                k = np.arange(100, 300); lu = np.log(U[i])
                low = np.exp(-(m * dx)**2 / (2 * nu)) / 8 * np.exp(2 * (2 * lu[k + m // 2] - lu[k] - lu[k + m]))
                minratio = min(minratio, (Q[k, k + m] / low).min())
        a, b = dens[c0][t], dens[s][t]
        tot += np.triu(np.outer(a, b) - np.outer(b, a), 1).sum()
        gapA = max(gapA, abs(tot - 1))
print(f"samples {S}, t = {t}")
print(f"(A) largest deviation from 1: {gapA:.1e}")
print(f"(B) smallest ratio q / lower bound: {minratio:.2f}  (must be at least 1)")
Js, W = np.array(Js), np.array(W); mid = 60
for m, l in enumerate(ell):
    w = lambda h: W[:, mid + l + h]; der = lambda f: (8 * (f(1) - f(-1)) - (f(2) - f(-2))) / (12 * dx)
    for k, coef in ((2, 2), (4, 12)):
        lhs = der(lambda h: w(h)**k); rhs = coef * w(0)**(k - 2) * Js[:, m]
        dif = lhs - rhs
        print(f"(C) l = {l*dx:.0f}, power {k}: derivative {lhs.mean():8.3f}, formula {rhs.mean():8.3f}, difference {dif.mean():7.3f} +- {dif.std()/S**.5:.3f}")
logm = np.array(logm); print(f"(D) {logm.mean():.4f} +- {logm.std()/S**.5:.4f}, expected {nu*theta**2*t/2:.4f}")
FX = np.array(FX); pr = (FX[:, 0] - FX[:, 0].mean()) * FX[:, 1]
print(f"(E) covariance {pr.mean():.3f} +- {pr.std()/S**.5:.3f}, formula {FX[:, 2].mean():.3f}")
