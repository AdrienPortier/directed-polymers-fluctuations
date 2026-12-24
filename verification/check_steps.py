# Numerical checks of the inequalities used in the proof, on small explicit examples (they are not part of the proof).
import sys
import numpy as np
rng = np.random.default_rng(1)


def lemma_br(trials):                       # modified Poincare inequality for random functions of independent finite variables
    worst = 0.
    for _ in range(trials):
        q = [rng.dirichlet(np.ones(m)*2) for m in rng.integers(2, 4, size=rng.integers(1, 6))]
        P = np.ones(())
        for a in q: P = np.multiply.outer(P, a)
        f = rng.standard_normal(P.shape)*rng.exponential(size=P.shape)**rng.integers(0, 4)
        beta, E = min(a.min() for a in q), lambda g: (P*g).sum()
        var, s1, s2 = E(f**2) - E(f)**2, 0., 0.
        for j, a in enumerate(q):
            g = f - np.expand_dims(np.tensordot(f, a, axes=(j, 0)), j)
            s1 += E(abs(g))**2; s2 += E(g**2)
        worst = max(worst, var*np.log(var/s1)/(4/beta*s2))
    return worst


def setup(nu, T, X=8., dx=0.1):             # kicked polymer in dimension one on a fine grid
    x = np.arange(-X, X + dx/2, dx)
    g = np.exp(-(x[:, None] - x[None])**2/(2*nu))/np.sqrt(2*np.pi*nu)*dx
    c = np.arange(-1, 1 + dx/2, dx); b = np.where(abs(c) < 1, np.cos(np.pi*c/2)**2, 0); b /= np.sqrt((b**2).sum())
    w = np.array([np.convolve(rng.standard_normal(len(x) + len(b) - 1), b, 'valid') for _ in range(T)])
    return x, g, w


def Zmat(g, w, nu):                         # matrix of partition functions Z(0,x;t,y)
    M = np.eye(len(g))
    for a in w: M = (M @ g)*np.exp(a/nu)[None]
    return M


def influence(trials):                      # F - F^G <= polymer average of (A - A^G)_+ (two slabs, noise changed in a block of slab 2)
    worst = -np.inf
    for _ in range(trials):
        nu = rng.choice([0.2, 0.5, 1.]); x, g, w = setup(nu, 6); m = len(x)//2
        Z1, Z2 = Zmat(g, w[:3], nu), Zmat(g, w[3:], nu)
        a = rng.integers(0, len(x) - 30); w2 = w[3:].copy(); w2[:, a:a+30] = rng.standard_normal((3, 30))
        Z2G = Zmat(g, w2, nu)
        F, FG = (nu*np.log((Z1[m] @ Z)[m]) for Z in (Z2, Z2G))
        p = Z1[m]*Z2[:, m]; p /= p.sum()
        worst = max(worst, F - FG - (p*np.maximum(nu*np.log(Z2[:, m]/Z2G[:, m]), 0)).sum())
    return worst


def comparison(trials):                     # Z(p;r,z) <= Gamma(r,z;b) Z(p;b)
    worst = 0.
    for _ in range(trials):
        nu = rng.choice([0.2, 0.5, 1.]); x, g, w = setup(nu, 8); m = len(x)//2
        Zp, Zr, Zb = Zmat(g, w[:3], nu), Zmat(g, w[3:4], nu), Zmat(g, w[3:], nu)
        z = rng.integers(m - 30, m + 30); cell = np.floor(x + 1e-9).astype(int)
        Gam = sum(Zr[cell == k, z].max()/Zb[cell == k, m].min() for k in np.unique(cell))
        worst = max(worst, (Zp[m] @ Zr[:, z])/(Gam*(Zp[m] @ Zb[:, m])))
    return worst


def gibbs(trials):                          # A <= polymer average of the sum of the slab energies
    worst = -np.inf
    for _ in range(trials):
        nu = rng.choice([0.2, 0.5, 1.]); x, g, w = setup(nu, 4); m = len(x)//2
        one = np.linalg.matrix_power(g, 2)
        A1, A2 = (nu*np.log(Zmat(g, v, nu)/one) for v in (w[:2], w[2:]))
        ref = one[m]*one[:, m]; ref /= ref.sum()
        e = (A1[m] + A2[:, m]); A = nu*np.log((ref*np.exp(e/nu)).sum()); p = ref*np.exp(e/nu); p /= p.sum()
        worst = max(worst, A - (p*e).sum())
    return worst


def arrays(trials, M=40, R=12):             # E sup_k sum (V_i(k_{i-1},k_i) - |k_i-k_{i-1}|^2) / M by dynamic programming
    k = np.arange(-R, R + 1); d2 = (k[:, None] - k[None])**2; out = []
    for L in (M, 4*M):
        s = []
        for _ in range(trials):
            v = np.where(k == 0, 0., -np.inf)
            for _ in range(L): v = (v[:, None] + (rng.pareto(9., d2.shape) + 1)/1.6 - d2).max(axis=0)   # finite moment of order 8
            s.append(v.max()/L)
        out.append(np.mean(s))
    return out


print('Lemma 3.3, largest quotient of the two sides (must be <= 1): %.4f' % lemma_br(4000))
print('Lemma 8.1 (a), largest difference of the two sides (must be <= 0): %.2e' % influence(150))
print('Lemma 5.2 (a), largest quotient of the two sides (must be <= 1): %.4f' % comparison(150))
print('Gibbs variational formula, largest difference (must be <= 0): %.2e' % gibbs(150))
print('Lemma 3.2, d = 1, expectation divided by M for M = 40 and 160: %.3f %.3f' % tuple(arrays(40)))
