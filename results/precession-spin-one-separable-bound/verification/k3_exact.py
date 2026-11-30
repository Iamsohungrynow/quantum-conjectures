"""K = 3, pair {1, 3/2}: exact Q_3, reduction to a two-angle problem, and the minimal polynomial.

Everything here is exact (sympy) except one cross-check of Q_3 against the numerical definition.

Q_3 = (1/3) sum_k pos(J_k) on spin 1 (x) spin 3/2 (dimension 12). The total Jx has eigenvalues
+-1/2, +-3/2, +-5/2 (never 0), so sgn(Jx) = s5(Jx) with s5 the odd degree-5 polynomial that
interpolates sgn on those six points. Averaging over the three rotations about z keeps the entries
with M - M' = 0 mod 3 (M = m1 + m2), and an odd polynomial in Jx has no M - M' = 0 entries, so
    Q_3 = 1/2 + (1/2) * [sgn(Jx) restricted to M - M' = +-3].

Ansatz (found numerically, see k3_highprec.py / k3_global.py):
    |a> = x(|1> + |-1>) + z|0>,   |b> = c(|3/2> + |-3/2>) - d(|1/2> + |-1/2>).
Then <a,b|Q_3|a,b> = 1/2 + F with F a biquadratic form. With X = sqrt2 x, C = sqrt2 c,
D = sqrt2 d (unit vectors u = (X, z), v = (C, D)), 32 F = u^T A(v) u for a 2x2 matrix A(v).
Writing p = C^2 - D^2, q = 2CD (a point on the unit circle):
    A11 = -1/2 - 3p/2 + sqrt3 q,  A22 = 2(1 + p),  A12 = 2 sqrt3 q.
Max over u gives lambda_max(A(p, q)); its critical values on the circle are eliminated with a
Groebner basis, which gives lam (lam - 4) S(lam) with S an irreducible sextic.
See PROOF.md section 6.

Run from this folder: python k3_exact.py   (a few seconds)
"""
import warnings

import numpy as np
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

from sepbound import QK  # numerical Q_K from the definition (eigendecomposition)

warnings.filterwarnings('ignore', category=DeprecationWarning)
R = sp.Rational
s2, s3, s6 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(6)


# ---------------------------------------------------------------- 1. Q_3 exactly
def spin_ops(j):
    d = int(2 * j + 1)
    m = [j - i for i in range(d)]
    jp = sp.zeros(d, d)
    for i in range(1, d):
        jp[i - 1, i] = sp.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    return (jp + jp.T) / 2, (jp - jp.T) / (2 * sp.I), m


x1, y1, m1 = spin_ops(1)
x2, y2, m2 = spin_ops(R(3, 2))
Jx = sp.kronecker_product(x1, sp.eye(4)) + sp.kronecker_product(sp.eye(3), x2)
labels = [(a, b) for a in m1 for b in m2]          # basis |m1, m2>, m1 = 1, 0, -1; m2 = 3/2..-3/2
Mtot = [a + b for a, b in labels]

t = sp.symbols('t')
s5 = sp.expand(sp.interpolate([(R(k, 2), sp.sign(k)) for k in (-5, -3, -1, 1, 3, 5)], t))
assert s5 == t**5 / 10 - 11 * t**3 / 12 + R(1067, 480) * t
sgnJx = sp.zeros(12, 12)
power = sp.eye(12)
for k in range(6):
    sgnJx += s5.coeff(t, k) * power
    power = power * Jx
sgnJx = sgnJx.applyfunc(sp.radsimp)
assert (sgnJx * sgnJx - sp.eye(12)).applyfunc(sp.simplify) == sp.zeros(12, 12)   # sgn^2 = 1
assert sgnJx == sgnJx.T and all(e.is_real for e in sgnJx)                       # real symmetric

Dm = sp.zeros(12, 12)
for i in range(12):
    for j in range(12):
        if (Mtot[i] - Mtot[j]) % 3 == 0:
            Dm[i, j] = sgnJx[i, j]
for i in range(12):
    for j in range(12):
        if Dm[i, j] != 0:
            assert abs(Mtot[i] - Mtot[j]) == 3       # only M - M' = +-3 survives
Q = sp.eye(12) / 2 + Dm / 2

# cross-check against the definition, built numerically by sepbound.QK
Qnum = QK(3, 1, 1.5)
err = np.max(np.abs(np.array(Q.evalf(30).tolist(), dtype=complex) - Qnum))
assert err < 1e-12, err
print(f"Q_3 exact vs numerical definition: max |diff| = {err:.1e}")

# the ten entries of Q_3 - 1/2, in units of -1/16 (= s c / (2(K+1)) at K = 3); this is the table of
# PROOF.md section 2 at K = 3 (gamma = sqrt6, delta = sqrt3, beta = 2)
table = {((1, R(3, 2)), (1, -R(3, 2))): 1, ((1, R(3, 2)), (0, -R(1, 2))): s6,
         ((1, R(3, 2)), (-1, R(1, 2))): s3, ((1, R(1, 2)), (0, -R(3, 2))): s6,
         ((1, R(1, 2)), (-1, -R(1, 2))): -1, ((1, -R(1, 2)), (-1, -R(3, 2))): s3,
         ((0, R(3, 2)), (0, -R(3, 2))): -2, ((0, R(3, 2)), (-1, -R(1, 2))): s6,
         ((0, R(1, 2)), (-1, -R(3, 2))): s6, ((-1, R(3, 2)), (-1, -R(3, 2))): 1}
found = {}
for i in range(12):
    for j in range(i + 1, 12):
        if Dm[i, j] != 0:
            found[(labels[i], labels[j])] = sp.radsimp(Dm[i, j] / 2 / R(-1, 16))
assert set(found) == set(table) and all(sp.simplify(found[k] - table[k]) == 0 for k in table)
print("Q_3 - 1/2: 10 entries (x2 by symmetry), equal to the PROOF.md section 2 table at K = 3, in units of -1/16")

# ---------------------------------------------------------------- 2. reduction to two angles
x, z, c, d = sp.symbols('x z c d', real=True)
avec = sp.Matrix([x, z, x])
bvec = sp.Matrix([c, -d, -d, c])
psi = sp.kronecker_product(avec, bvec)
val = sp.expand((psi.T * Q * psi)[0])
F = c**2 * z**2 / 4 + s6 / 2 * c * d * x * z + x**2 * (-c**2 / 4 + s3 / 4 * c * d + d**2 / 8)
assert sp.expand(val - (2 * x**2 + z**2) * (2 * c**2 + 2 * d**2) / 2 - F) == 0
X, C, D = sp.symbols('X C D', real=True)
Fs = sp.expand(F.subs({x: X / s2, c: C / s2, d: D / s2}))
A11c = -2 * C**2 + 2 * s3 * C * D + D**2
A12c = 4 * s3 * C * D
A22c = 4 * C**2
assert sp.expand(32 * Fs - (A11c * X**2 + 2 * A12c * X * z + A22c * z**2)) == 0
# in terms of p = C^2 - D^2, q = 2CD on the unit circle (C^2 + D^2 = 1)
p, q, lam, s = sp.symbols('p q lam s')
A11 = -R(1, 2) - R(3, 2) * p + s * q
A22 = 2 * (1 + p)
A12 = 2 * s * q
on_circle = {C**2: (1 + p) / 2}
assert sp.expand(A11c.subs(D**2, 1 - C**2).subs(on_circle).subs(C * D, q / 2)
                 - A11.subs(s, s3)) == 0
assert sp.expand(A22c - A22.subs(p, 2 * C**2 - 1)) == 0
assert sp.expand(A12c - A12.subs({s: s3, q: 2 * C * D})) == 0
print("reduction: <a,b|Q_3|a,b> = 1/2 + lambda/32 with lambda = u^T A(p,q) u   [sympy identity]")

# ---------------------------------------------------------------- 3. elimination
chi = sp.expand(lam**2 - (A11 + A22) * lam + A11 * A22 - A12**2)      # det(A - lam)
tang = sp.expand(q * sp.diff(chi, p) - p * sp.diff(chi, q))            # d chi / d(angle) = 0
circ = p**2 + q**2 - 1
G = sp.groebner([chi, tang, circ, s**2 - 3], p, q, lam, s, order='lex')
S = (26377 * lam**6 - 72519 * lam**5 - 813885 * lam**4 + 1287520 * lam**3
     + 6507744 * lam**2 + 372480 * lam - 6473984)
elim = [g for g in G.exprs if g.free_symbols <= {lam}]
assert len(elim) == 1 and sp.expand(elim[0] * 26377 - lam * (lam - 4) * S) == 0
print("eliminant in Q[lam]:  lam (lam - 4) S(lam),  S =", S)

# the discriminant of A never vanishes on the circle, so lambda_max is smooth in the angle and every
# critical value of lambda_max on the circle is a root of the eliminant
Delta = sp.expand((A11 - A22)**2 + 4 * A12**2)       # = (A11-A22)^2 + 48 q^2 at s^2 = 3
for pv in (1, -1):                                   # Delta = 0 needs q = 0, hence p = +-1
    assert (A11 - A22).subs({p: pv, q: 0}) != 0

SP = sp.Poly(S, lam)
assert SP.is_irreducible
roots = SP.real_roots()                              # exact isolation
assert len(roots) == 6
lam_star = roots[-1]
# an explicit rational point (C, D) = (3/5, 4/5): p = -7/25, q = 24/25
pv, qv = R(-7, 25), R(24, 25)
trv = (A11 + A22).subs({p: pv, q: qv, s: s3})
lam_test = (trv + sp.sqrt(sp.expand(Delta.subs({p: pv, q: qv, s: s3})))) / 2
assert sp.N(lam_test, 30) > sp.N(roots[-2], 30) + R(1, 10)
print(f"lambda_max at (C,D) = (3/5,4/5) is {sp.N(lam_test, 12)} > second root {sp.N(roots[-2], 12)}")
print("so the max over the ansatz is the largest root of S:", sp.N(lam_star, 60))

# ---------------------------------------------------------------- 4. polynomial for P
P = sp.symbols('P')
mP = sp.Poly(sp.expand(S.subs(lam, 32 * P - 16)), P)
cont = sp.gcd_list(mP.all_coeffs())
mP = sp.Poly([co / cont for co in mP.all_coeffs()], P)
expected = (110633156608 * P**6 - 341404680192 * P**5 + 435303690240 * P**4 - 293513768960 * P**3
            + 110378414976 * P**2 - 21949641120 * P + 1803185191)
assert sp.expand(mP.as_expr() - expected) == 0 and cont == 256
assert mP.is_irreducible and mP.LC() == 26377 * 2**22
Proots = mP.real_roots()
assert len(Proots) == 6
P_star = Proots[-1]
assert sp.simplify(sp.N(P_star - (R(1, 2) + lam_star / 32), 80)) == 0 or \
    abs(sp.N(P_star - (R(1, 2) + lam_star / 32), 80)) < sp.Float('1e-75')
print("minimal polynomial of P_sep:", expected, "  (P_sep = its largest real root)")
print("P_sep =", sp.N(P_star, 60))

# ---------------------------------------------------------------- 5. Galois group (no radicals)
Gname, _ = galois_group(SP, by_name=True)
assert str(Gname).endswith('S6'), Gname
# independent check (Dedekind + Jordan): irreducible => transitive; a prime with factor degrees
# (5,1) gives a 5-cycle => 2-transitive => primitive; a prime with (2,1,1,1,1) gives a
# transposition; primitive + transposition => S6, which is not solvable
disc = sp.discriminant(S, lam)
pat = {}
for pr in sp.primerange(3, 400):
    if disc % pr == 0 or 26377 % pr == 0:
        continue
    fl = sp.factor_list(S, lam, modulus=pr)[1]
    key = tuple(sorted((sp.degree(f, lam) for f, e in fl for _ in range(e)), reverse=True))
    pat.setdefault(key, pr)
assert (5, 1) in pat and (2, 1, 1, 1, 1) in pat
print(f"Galois group of S: {Gname} (sympy); 5-cycle mod {pat[(5, 1)]}, transposition mod "
      f"{pat[(2, 1, 1, 1, 1)]}  =>  S6, so P_sep is not expressible in radicals")

# ---------------------------------------------------------------- 6. the maximizer, exactly
Gp = sp.groebner([chi, tang, circ, s**2 - 3], q, lam, s, p, order='lex')
pol_p = [g for g in Gp.exprs if g.free_symbols <= {p}][0]
pol_p6 = (817687 * p**6 - 568540 * p**5 - 652137 * p**4 + 601520 * p**3 - 120539 * p**2
          + 4620 * p + 333)
assert sp.expand(pol_p * 817687 - (p - 1) * (p + 1) * pol_p6) == 0
assert sp.Poly(pol_p6, p).is_irreducible
print("p = C^2 - D^2 = 2(c^2 - d^2) at the optimum is a root of", pol_p6)
print("all assertions passed")
