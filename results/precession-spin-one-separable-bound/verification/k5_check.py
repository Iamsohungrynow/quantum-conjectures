"""K = 5 (and K = 3) for the pair {1, K/2}.

1. Lower bounds from explicit product states (any product state value is a valid lower bound):
   the paper (v3, p. 8) says P_sep({1, K/2}) = 1/2 for K = 3 and 5.
2. A sharper t <= 0 step that also covers beta = 4 (K = 5), so the Schur-complement proof
   of PROOF.md section 4 works for every odd K >= 5 (PROOF.md section 5).
"""
import numpy as np
import sympy as sp
from sepbound import QK, seesaw, p_one, spin_ops

# 1. explicit product states
for K in (3, 5):
    q = QK(K, 1, K / 2)
    d2 = K + 1
    a = np.array([0, 1, 0], dtype=complex)                 # |1, 0>
    best = 0
    for phi in np.linspace(0, 2 * np.pi, 721):
        b = np.zeros(d2, dtype=complex); b[0] = 1; b[-1] = np.exp(1j * phi); b /= np.sqrt(2)
        v = np.kron(a, b)
        best = max(best, (v.conj() @ q @ v).real)
    s, (aa, bb) = seesaw(q, 3, d2, starts=40, iters=2000)
    v = np.kron(aa, bb)
    print(f"K={K}: |1,0>(|K/2>+e^(i phi)|-K/2>)/sqrt2 gives {best:.12f}; seesaw state gives "
          f"{(v.conj() @ q @ v).real:.12f}; formula {p_one(K):.12f}; paper says 0.5")
    assert abs(best - 0.625) < 1e-12 and abs(p_one(K) - 0.625) < 1e-12
    if K == 3:  # authors' SDP upper bound, data/SDP-K3.csv in not-fred/arXiv-2311.00806
        assert abs((v.conj() @ q @ v).real - 0.6603513978987706) < 1e-9
    else:
        assert abs((v.conj() @ q @ v).real - 0.625) < 1e-6

# 2. sharper t <= 0 step.  s2 = (x+y)^2, p = xy, r = s2 - 2p, z^2 = 1 - r.
#    Need g = (r - p^2/2)(beta - p) - 2 z^2 s2 >= 0 for 0 <= p <= s2/4, 0 <= s2 <= 2.
beta, p, s2 = sp.symbols('beta p s2', nonnegative=True)
r = s2 - 2 * p
g = sp.expand((r - p**2 / 2) * (beta - p) - 2 * (1 - r) * s2)
dg = sp.expand(sp.diff(g, p))
print("g =", g)
print("dg/dp =", dg, " = -(beta-p)(2+p) - (r - p^2/2) - 4 s2 :",
      sp.simplify(dg - (-(beta - p) * (2 + p) - (r - p**2 / 2) - 4 * s2)) == 0)
gmin = sp.expand(g.subs(p, s2 / 4))
print("g(p = s2/4) =", sp.collect(gmin, s2))
print("beta = 4:", sp.factor(gmin.subs(beta, 4)))
# for beta >= 4: coefficient of s2 is beta/2 - 2 >= 0; if 7/8 - beta/32 < 0 use s2^2 <= 2 s2
lin = sp.Poly(gmin, s2).coeff_monomial(s2)
quad = sp.Poly(gmin, s2).coeff_monomial(s2**2)
print("s2 coeff:", lin, " s2^2 coeff:", quad, " lin + 2*quad =", sp.simplify(lin + 2 * quad))

# numeric sanity: g >= 0 on the region for beta = 4, 6, 50
for bv in (4, 6, 50):
    f = sp.lambdify((p, s2), g.subs(beta, bv))
    S = np.linspace(0, 2, 801)[:, None]; P = np.linspace(0, 1, 801)[None, :] * S / 4
    print(f"beta={bv}: min g on grid = {np.min(f(P, S)):.3e}")
    assert np.min(f(P, S)) > -1e-12

# t > 0 step at beta = 4: beta - 1 >= 4/(beta - 1/2) + (beta + 1)/8
print("t > 0 at beta=4:", 3, ">=", sp.Rational(4) / sp.Rational(7, 2) + sp.Rational(5, 8))
assert sp.factor(gmin.subs(beta, 4)) == sp.factor(s2**2 * (s2 + 96) / 128)
assert sp.simplify(lin + 2 * quad - (7 * beta / 16 - sp.Rational(1, 4))) == 0
assert 3 >= sp.Rational(4) / sp.Rational(7, 2) + sp.Rational(5, 8)
print("ok")
