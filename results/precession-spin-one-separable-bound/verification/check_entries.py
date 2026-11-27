"""Check that Q_K - 1/2 on spin 1 (x) spin K/2 equals the 12-state table of PROOF.md section 2."""
# verify: slow
import numpy as np
from math import comb, sqrt
from sepbound import QK

def R_formula(K):
    d2 = K + 1; n = 3 * d2
    idx = lambda m1, m2: (1 - m1) * d2 + int(round(K / 2 - m2))
    h = K / 2
    c = 2.0 ** -(K - 1) * comb(K - 1, (K - 1) // 2) / (2 * (K + 1))
    s = (-1) ** ((K - 1) // 2)
    beta, g, d = K - 1, sqrt(2 * K), sqrt(K * (K - 1) / 2)
    R = np.zeros((n, n))
    ent = [((1, h), (1, -h), 1), ((1, h), (0, -(h - 1)), g), ((1, h), (-1, -(h - 2)), d),
           ((1, h - 1), (0, -h), g), ((1, h - 1), (-1, -(h - 1)), -1), ((1, h - 2), (-1, -h), d),
           ((0, h), (0, -h), -beta), ((0, h), (-1, -(h - 1)), g), ((0, h - 1), (-1, -h), g),
           ((-1, h), (-1, -h), 1)]
    for p, q, v in ent:
        i, j = idx(*p), idx(*q)
        R[i, j] = R[j, i] = s * c * v
    return R

worst = 0
for K in range(5, 102, 2):
    R = QK(K, 1, K / 2) - 0.5 * np.eye(3 * (K + 1))
    err = np.abs(R - R_formula(K)).max() / np.abs(R).max()
    worst = max(worst, err)
    if K < 12 or K % 20 == 1: print(f"K={K}: max relative deviation {err:.2e}")
print("worst over odd K in [5,101]:", f"{worst:.2e}")
assert worst < 1e-12, "table does not match Q_K"
print("ok")
