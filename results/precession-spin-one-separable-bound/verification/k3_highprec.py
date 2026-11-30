"""K = 3, pair {1, 3/2}: high-precision maximization and comparison with the sextic.

1. Q_3 in mpmath (built from the definition: sgn(Jx) as a degree-5 polynomial in Jx, then the
   average over the three rotations about z).
2. Full product-state problem (a in C^3, b in C^4, no ansatz): double-precision seesaw from random
   starts, then the seesaw refined in mpmath at 120 digits.
3. Ansatz problem (two real angles): max_beta lambda_max(A(beta)) by Newton at 140 digits. This uses
   only the 2x2 eigenvalue formula, not the Groebner elimination.
4. Comparison with the largest root of the minimal polynomial (from k3_exact.py), and an independent
   integer-relation search (mpmath.findpoly = PSLQ) on the numerical value.
5. The ansatz maximizer is a stationary point of the full problem with both factors top eigenvectors,
   and the Hessian over the full product manifold (modulo the two global phases) is negative definite.
See PROOF.md section 6.

Run from this folder: python k3_highprec.py   (a few seconds)
"""
import mpmath as mp
import numpy as np

POLY_P = [110633156608, -341404680192, 435303690240, -293513768960, 110378414976,
          -21949641120, 1803185191]      # minimal polynomial of P_sep, highest degree first


def build_Q(dps):
    with mp.workdps(dps + 10):
        def ops(j, d):
            m = [j - i for i in range(d)]
            jp = mp.zeros(d, d)
            for i in range(1, d):
                jp[i - 1, i] = mp.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
            return (jp + jp.T) / 2, m
        x1, m1 = ops(mp.mpf(1), 3)
        x2, m2 = ops(mp.mpf(3) / 2, 4)
        Jx = mp.zeros(12, 12)
        for i in range(3):
            for j in range(4):
                for k in range(3):
                    for l in range(4):
                        Jx[4 * i + j, 4 * k + l] = x1[i, k] * (j == l) + (i == k) * x2[j, l]
        # Lagrange interpolation of sgn on the eigenvalues +-1/2, +-3/2, +-5/2 of the total Jx
        nodes = [mp.mpf(k) / 2 for k in (-5, -3, -1, 1, 3, 5)]
        S = mp.zeros(12, 12)
        I12 = mp.eye(12)
        for n in nodes:
            term = I12 * mp.sign(n)
            for o in nodes:
                if o != n:
                    term = term * (Jx - o * I12) / (n - o)
            S += term
        assert mp.mnorm(S * S - I12, 1) < mp.mpf(10) ** (-dps)
        Mt = [a + b for a in m1 for b in m2]
        Q = mp.zeros(12, 12)
        for r in range(12):
            for col in range(12):
                k3 = int(mp.nint(Mt[r] - Mt[col]))
                Q[r, col] = (r == col) / mp.mpf(2) + (S[r, col] / 2 if k3 % 3 == 0 else 0)
    return Q


def top(Mh):
    E, V = mp.eighe(Mh)
    i = max(range(len(E)), key=lambda k: E[k])
    return E[i], V[:, i]


def Ma_of(Q, a):      # 4x4: <a| Q |a> on the spin-3/2 factor
    M = mp.zeros(4, 4)
    for j in range(4):
        for l in range(4):
            M[j, l] = sum(mp.conj(a[i]) * a[k] * Q[4 * i + j, 4 * k + l] for i in range(3) for k in range(3))
    return M


def Mb_of(Q, b):      # 3x3: <b| Q |b> on the spin-1 factor
    M = mp.zeros(3, 3)
    for i in range(3):
        for k in range(3):
            M[i, k] = sum(mp.conj(b[j]) * b[l] * Q[4 * i + j, 4 * k + l] for j in range(4) for l in range(4))
    return M


def kron(a, b):
    return mp.matrix([a[i] * b[j] for i in range(3) for j in range(4)])


def expval(Q, v):
    return mp.re((v.H * Q * v)[0])


# ------------------------------------------------------------------ 2. full problem
mp.mp.dps = 120
Q80 = build_Q(120)
Qd = np.array([[complex(Q80[i, j]) for j in range(12)] for i in range(12)])
T = Qd.reshape(3, 4, 3, 4)
rng = np.random.default_rng(2026)
best = (-1, None, None)
for _ in range(200):
    b = rng.normal(size=4) + 1j * rng.normal(size=4)
    b /= np.linalg.norm(b)
    for _ in range(400):
        a = np.linalg.eigh(np.einsum('iajb,a,b->ij', T, b.conj(), b))[1][:, -1]
        w, V = np.linalg.eigh(np.einsum('iajb,i,j->ab', T, a.conj(), a))
        b = V[:, -1]
    if w[-1] > best[0]:
        best = (w[-1], a, b)
a = mp.matrix([mp.mpc(z) for z in best[1]])
b = mp.matrix([mp.mpc(z) for z in best[2]])
prev = mp.mpf(-1)
for it in range(5000):
    _, a = top(Mb_of(Q80, b))
    val, b = top(Ma_of(Q80, a))
    if abs(val - prev) < mp.mpf(10) ** (-115):
        break
    prev = val
V_full = val
print(f"full seesaw (120 digits): {it} iterations, value {mp.nstr(V_full, 70)}")

# ------------------------------------------------------------------ 3. ansatz problem
mp.mp.dps = 140
s3 = mp.sqrt(3)


def lam_max(beta):
    pc, qc = mp.cos(2 * beta), mp.sin(2 * beta)
    A11 = -mp.mpf(1) / 2 - 3 * pc / 2 + s3 * qc
    A22 = 2 * (1 + pc)
    A12 = 2 * s3 * qc
    return (A11 + A22 + mp.sqrt((A11 - A22) ** 2 + 4 * A12 ** 2)) / 2


beta0 = max((mp.mpf(k) / 2000 * mp.pi for k in range(2000)), key=lam_max)
beta_star = mp.findroot(lambda bb: mp.diff(lam_max, bb), beta0)
V_ans = mp.mpf(1) / 2 + lam_max(beta_star) / 32
print(f"ansatz max (140 digits):  {mp.nstr(V_ans, 70)}")

# ------------------------------------------------------------------ 4. comparisons
roots = mp.polyroots(POLY_P, maxsteps=400, extraprec=400)
P_root = max(mp.re(r) for r in roots if abs(mp.im(r)) < mp.mpf(10) ** (-100))
assert sum(1 for r in roots if abs(mp.im(r)) < mp.mpf(10) ** (-100)) == 6
assert abs(mp.polyval(POLY_P, P_root)) < mp.mpf(10) ** (-120)
d_ans = abs(V_ans - P_root)
d_full = abs(V_full - P_root)
dig = lambda e: str(int(-mp.log10(e))) if e > 0 else f'>= {mp.mp.dps}'
print(f"largest root of the minimal polynomial: {mp.nstr(P_root, 70)}")
print(f"|ansatz - root| = {mp.nstr(d_ans, 3)}  ({dig(d_ans)} digits)")
print(f"|full seesaw - root| = {mp.nstr(d_full, 3)}  ({dig(d_full)} digits)")
assert d_ans < mp.mpf(10) ** (-130)
assert d_full < mp.mpf(10) ** (-100)

# PSLQ: recover the polynomial from each numerical value alone (needs about 7 x 12 = 84 digits
# for degree 6 with coefficients up to 1e12; at 60-80 digits it returns spurious relations)
mp.mp.dps = 100
for name, V in (('ansatz', V_ans), ('full seesaw', V_full)):
    rel = mp.findpoly(+V, 6, maxcoeff=10**12, maxsteps=10**6)
    assert rel is not None and (rel == POLY_P or [-r for r in rel] == POLY_P), rel
    for deg in range(1, 6):
        assert mp.findpoly(+V, deg, maxcoeff=10**12, maxsteps=10**6) is None
    print(f"PSLQ (findpoly) on 100 digits of the {name} value recovers the same sextic; "
          "no relation of degree <= 5 with coefficients <= 1e12")
mp.mp.dps = 140

# ------------------------------------------------------------------ 5. the maximizer
Q = build_Q(140)
C, Dd = mp.cos(beta_star), mp.sin(beta_star)
pc, qc = mp.cos(2 * beta_star), mp.sin(2 * beta_star)
A = mp.matrix([[-mp.mpf(1) / 2 - 3 * pc / 2 + s3 * qc, 2 * s3 * qc], [2 * s3 * qc, 2 * (1 + pc)]])
E, U = mp.eigsy(A)
u = U[:, 0] if E[0] > E[1] else U[:, 1]
Xs, zs = u[0], u[1]
x, z, c, d = Xs / mp.sqrt(2), zs, C / mp.sqrt(2), Dd / mp.sqrt(2)
if x * z < 0:
    x = -x
if c * d < 0:
    d = -d
if c < 0:
    c, d = -c, -d
if z < 0:
    x, z = -x, -z
a_s = mp.matrix([x, z, x])
b_s = mp.matrix([c, -d, -d, c])
assert x > 0 and z > 0 and c > 0 and d > 0
assert abs(mp.norm(a_s) - 1) < mp.mpf(10) ** (-130) and abs(mp.norm(b_s) - 1) < mp.mpf(10) ** (-130)
v_s = kron(a_s, b_s)
assert abs(expval(Q, v_s) - P_root) < mp.mpf(10) ** (-130)
print(f"maximizer: |a> = x(|1>+|-1>) + z|0>,  |b> = c(|3/2>+|-3/2>) - d(|1/2>+|-1/2>)")
for nm, vv in (('x', x), ('z', z), ('c', c), ('d', d)):
    print(f"   {nm} = {mp.nstr(vv, 40)}")
print(f"   |a_0|^2 = z^2 = {mp.nstr(z**2, 30)},  |b_3/2|^2 = c^2 = {mp.nstr(c**2, 30)}")
# c^2 - d^2 = p/2 with p a root of the sextic printed by k3_exact.py
p6 = [817687, -568540, -652137, 601520, -120539, 4620, 333]
assert abs(mp.polyval(p6, 2 * (c**2 - d**2))) < mp.mpf(10) ** (-120)

# stationarity in the full space, both factors top eigenvectors (seesaw fixed point)
la, va = top(Mb_of(Q, b_s))
lb, vb = top(Ma_of(Q, a_s))
assert abs(la - P_root) < mp.mpf(10) ** (-130) and abs(lb - P_root) < mp.mpf(10) ** (-130)
assert mp.norm(Mb_of(Q, b_s) * a_s - P_root * a_s) < mp.mpf(10) ** (-130)
assert mp.norm(Ma_of(Q, a_s) * b_s - P_root * b_s) < mp.mpf(10) ** (-130)
Ea = sorted(mp.eighe(Mb_of(Q, b_s))[0])
Eb = sorted(mp.eighe(Ma_of(Q, a_s))[0])
print(f"   top eigenvalue gaps: M_b {mp.nstr(Ea[-1] - Ea[-2], 6)}, M_a {mp.nstr(Eb[-1] - Eb[-2], 6)}")

# the full-space seesaw maximizer is the ansatz state up to phases and a Z3 rotation about z
af = [abs(t) for t in a]
bf = [abs(t) for t in b]
assert max(abs(af[i] - abs(a_s[i])) for i in range(3)) < mp.mpf(10) ** (-30)
assert max(abs(bf[j] - abs(b_s[j])) for j in range(4)) < mp.mpf(10) ** (-30)


# Hessian on S^5 x S^7 (a in C^3, b in C^4) with the two global phases removed: 4 + 6 = 10 dims
def tangent_basis(v, n):
    vecs = [v, v * 1j]
    out = []
    for k in range(2 * n):
        e = mp.matrix(n, 1)
        e[k % n] = 1 if k < n else 1j
        for w in vecs + out:
            e = e - mp.re((w.H * e)[0]) * w
        nr = mp.norm(e)
        if nr > mp.mpf(1) / 10:
            out.append(e / nr)
    assert len(out) == 2 * n - 2
    return out


Ta = tangent_basis(a_s, 3)
Tb = tangent_basis(b_s, 4)
dirs = [(t, mp.matrix(4, 1)) for t in Ta] + [(mp.matrix(3, 1), t) for t in Tb]
Qg = Q - P_root * mp.eye(12)
psi0 = v_s


def hq(da, db):        # second derivative of <Q>/norm along (da, db) at a critical point
    psi1 = kron(da, b_s) + kron(a_s, db)
    psi2 = kron(da, db)
    return 2 * mp.re((psi1.H * Qg * psi1)[0]) + 4 * mp.re((psi0.H * Qg * psi2)[0])


n = len(dirs)
H = mp.zeros(n, n)
for i in range(n):
    H[i, i] = hq(*dirs[i])
for i in range(n):
    for j in range(i + 1, n):
        H[i, j] = H[j, i] = (hq(dirs[i][0] + dirs[j][0], dirs[i][1] + dirs[j][1]) - H[i, i] - H[j, j]) / 2
EH = sorted(mp.eigsy(H)[0])
print("   Hessian eigenvalues (10 directions):", [mp.nstr(e, 5) for e in EH])
assert EH[-1] < -mp.mpf(10) ** (-3)
print("strict local maximum in the full product-state manifold (modulo global phases)")
print("all assertions passed")
