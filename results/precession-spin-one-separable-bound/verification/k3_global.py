"""K = 3, pair {1, 3/2}: global optimality checks for P_sep = P* (largest root of the sextic).

1. Random-start seesaw over all product states (a in C^3, b in C^4, complex, no ansatz):
   20000 starts, batched. No start exceeds P*, and the best one reaches it.
2. The authors' public data (github.com/not-fred/arXiv-2311.00806, rows "3,4,3,..." of
   data/SDP-K3.csv and data/SPI-K3.csv; columns are d1, d2, K, value).
3. A rigorous upper bound from a decomposable witness: for any R >= 0,
       <a,b|Q|a,b> <= <a,b|Q + R^{T_B}|a,b> <= lambda_max(Q + R^{T_B}),
   because <a,b|R^{T_B}|a,b> = <a,conj(b)|R|a,conj(b)> >= 0. R = L L^T is optimized numerically
   (smoothed lambda_max, L-BFGS), then L is rounded to rationals and the bound is certified in exact
   rational arithmetic (Q replaced by a rational Q_r with an explicit error bound).
See PROOF.md section 6.

Run from this folder: python k3_global.py   (about 15 s)
"""
import time
from fractions import Fraction as Fr
from math import isqrt

import numpy as np
from scipy.optimize import minimize

from sepbound import QK

P_STAR = 0.6603513979123845067167719081381164835622841277097   # largest root (k3_exact.py)
P_STAR_LO = Fr(6603513979123845067167719081381164835622841277097, 10**49)   # truncation
P_STAR_HI = P_STAR_LO + Fr(1, 10**49)
Q = QK(3, 1, 1.5).real
assert np.max(np.abs(QK(3, 1, 1.5).imag)) < 1e-14

# ------------------------------------------------------------------ 1. random starts
t0 = time.time()
T = Q.reshape(3, 4, 3, 4)
TA = T.transpose(1, 3, 0, 2).reshape(16, 9)    # (b_j^* b_l) -> 3x3 block for a
TB = T.transpose(0, 2, 1, 3).reshape(9, 16)    # (a_i^* a_k) -> 4x4 block for b
rng = np.random.default_rng(20261128)
N = 20000
b = rng.normal(size=(N, 4)) + 1j * rng.normal(size=(N, 4))
b /= np.linalg.norm(b, axis=1, keepdims=True)
w_prev = np.full(N, -1.0)
for it in range(1500):
    bb = (b.conj()[:, :, None] * b[:, None, :]).reshape(N, 16)
    a = np.linalg.eigh((bb @ TA).reshape(N, 3, 3))[1][:, :, -1]
    aa = (a.conj()[:, :, None] * a[:, None, :]).reshape(N, 9)
    w, V = np.linalg.eigh((aa @ TB).reshape(N, 4, 4))
    b = V[:, :, -1]
    moving = np.sum(np.abs(w[:, -1] - w_prev) > 1e-14)
    if moving == 0:
        break
    w_prev = w[:, -1].copy()
vals = w[:, -1]
best = vals.max()
print(f"random-start seesaw: {N} starts, {it + 1} iterations ({time.time() - t0:.0f} s), "
      f"best {best:.16f}, best - P* = {best - P_STAR:+.1e}")
assert best <= P_STAR + 1e-13 and best >= P_STAR - 1e-13
hit = np.sum(vals > P_STAR - 1e-9)
print(f"   {hit} starts ({100 * hit / N:.1f}%) end within 1e-9 of P*; {moving} still moving "
      f"by > 1e-14 per iteration at the end")
uniq, cnt = np.unique(np.round(vals, 8), return_counts=True)
order = np.argsort(-uniq)
print("   final values (rounded to 1e-8) and counts:",
      ", ".join(f"{uniq[i]:.8f} x{cnt[i]}" for i in order[:8]))

# ------------------------------------------------------------------ 2. authors' data
SDP_UPPER = 0.6603513978987706     # data/SDP-K3.csv, row 3,4,3
SPI_LOWER = 0.6603513979123761     # data/SPI-K3.csv, row 3,4,3
print(f"authors' SDP value - P* = {SDP_UPPER - P_STAR:+.2e};  SPI value - P* = {SPI_LOWER - P_STAR:+.2e}")
assert abs(SDP_UPPER - P_STAR) < 2e-11
assert SPI_LOWER <= P_STAR + 1e-15 and P_STAR - SPI_LOWER < 1e-13


# ------------------------------------------------------------------ 3. witness upper bound
def ptB(Rm):
    return Rm.reshape(3, 4, 3, 4).transpose(0, 3, 2, 1).reshape(12, 12)


def soft(Lf, tau):
    Lm = Lf.reshape(12, 12)
    w, V = np.linalg.eigh(Q + ptB(Lm @ Lm.T))
    e = np.exp(tau * (w - w[-1]))
    Z = e.sum()
    W = (V * (e / Z)) @ V.T
    return w[-1] + np.log(Z) / tau, (2 * ptB(W) @ Lm).ravel()


t0 = time.time()
Lf = 0.01 * np.random.default_rng(0).normal(size=144)
for tau in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12]:
    Lf = minimize(soft, Lf, args=(tau,), jac=True, method='L-BFGS-B',
                  options={'maxiter': 20000, 'maxfun': 40000, 'gtol': 1e-16, 'ftol': 1e-18}).x
L = Lf.reshape(12, 12)
lam_float = np.linalg.eigvalsh(Q + ptB(L @ L.T))
print(f"witness (float, {time.time() - t0:.0f} s): lambda_max(Q + R^TB) - P* = {lam_float[-1] - P_STAR:.2e}; "
      f"top 4 eigenvalues - P*: {np.array2string(lam_float[-4:] - P_STAR, precision=2)}")

# exact certification
DEN = 2**52
Lr = [[Fr(int(round(L[i, j] * DEN)), DEN) for j in range(12)] for i in range(12)]
Rr = [[sum(Lr[i][k] * Lr[j][k] for k in range(12)) for j in range(12)] for i in range(12)]  # PSD
RTB = [[Fr(0)] * 12 for _ in range(12)]
for i in range(3):
    for j in range(4):
        for k in range(3):
            for l in range(4):
                RTB[4 * i + j][4 * k + l] = Rr[4 * i + l][4 * k + j]
# rational Q_r: Q - 1/2 has the ten entries of k3_exact.py, (-1/16) x {1, sqrt3, sqrt6, -1, -2}
E = 10**30
r3, r6 = Fr(isqrt(3 * E * E), E), Fr(isqrt(6 * E * E), E)       # 0 <= sqrt - r < 1e-30
lab = [(m1, m2) for m1 in (1, 0, -1) for m2 in (Fr(3, 2), Fr(1, 2), Fr(-1, 2), Fr(-3, 2))]
ix = {l: n for n, l in enumerate(lab)}
h = Fr(1, 2)
table = [((1, 3 * h), (1, -3 * h), 1), ((1, 3 * h), (0, -h), r6), ((1, 3 * h), (-1, h), r3),
         ((1, h), (0, -3 * h), r6), ((1, h), (-1, -h), -1), ((1, -h), (-1, -3 * h), r3),
         ((0, 3 * h), (0, -3 * h), -2), ((0, 3 * h), (-1, -h), r6), ((0, h), (-1, -3 * h), r6),
         ((-1, 3 * h), (-1, -3 * h), 1)]
Qr = [[Fr(1, 2) if i == j else Fr(0) for j in range(12)] for i in range(12)]
for l1, l2, v in table:
    Qr[ix[l1]][ix[l2]] = Qr[ix[l2]][ix[l1]] = Fr(-1, 16) * v
assert np.max(np.abs(np.array(Qr, dtype=float) - Q)) < 1e-15
# |Q - Q_r| entrywise <= 1e-30 * sqrt(6)/16 < 1e-30, so ||Q - Q_r||_2 <= ||.||_F < 12e-30
QERR = Fr(12, 10**30)


def is_pd(M):
    """Exact LDL^T: True iff every pivot is positive (M symmetric rational)."""
    M = [row[:] for row in M]
    n = len(M)
    for k in range(n):
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            if f:
                for j in range(k, n):
                    M[i][j] -= f * M[k][j]
    return True


cert = None
for k in range(1, 400):
    lam_c = P_STAR_HI + Fr(k, 10**13)
    M = [[(lam_c if i == j else 0) - Qr[i][j] - RTB[i][j] for j in range(12)] for i in range(12)]
    if is_pd(M):
        cert = lam_c
        break
assert cert is not None
bound = cert + QERR
gap = bound - P_STAR_LO
print(f"certified (exact rationals): P_sep <= P* + {float(gap):.2e}")
assert gap < Fr(1, 10**10)
print("all assertions passed")
