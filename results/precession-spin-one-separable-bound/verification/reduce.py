"""Check the 3x3 reduction of Conjecture 2 (pair {1, K/2}), PROOF.md sections 3-4.

In units of c/(2(K+1)), c = 2^-(K-1) C(K-1,(K-1)/2), and after a local phase on the
negative-m components of the spin-K/2 state, Q_K - 1/2 couples p=(b_{K/2},b_{K/2-1},b_{K/2-2})
to n=(b_{-K/2},b_{-K/2+1},b_{-K/2+2}) through  F = 2 Re p^dag M(a) n  with

    M(a) = [[t, g u, d w], [g u, -w, 0], [d w, 0, 0]]
    t = |a1|^2 + |a-1|^2 - beta |a0|^2,  u = a1* a0 + a0* a-1,  w = a1* a-1
    beta = K-1, g = sqrt(2K), d = sqrt(K(K-1)/2).

max over b of F = sigma_max(M(a)), so Conjecture 2  <=>  sigma_max(M(a)) <= K-1 for unit a.
"""
# verify: slow
import numpy as np
from math import comb, sqrt
from scipy.optimize import minimize
from sepbound import QK, seesaw, p_one


def coeffs(K):
    return K - 1, sqrt(2 * K), sqrt(K * (K - 1) / 2)


def M(a, K):
    beta, g, d = coeffs(K)
    a1, a0, am = a
    t = abs(a1) ** 2 + abs(am) ** 2 - beta * abs(a0) ** 2
    u = np.conj(a1) * a0 + np.conj(a0) * am
    w = np.conj(a1) * am
    return np.array([[t, g * u, d * w], [g * u, -w, 0], [d * w, 0, 0]])


def A_abs(x, y, z, K):
    beta, g, d = coeffs(K)
    t = abs(x * x + y * y - beta * z * z)
    return np.array([[t, g * z * (x + y), d * x * y], [g * z * (x + y), x * y, 0], [d * x * y, 0, 0]])


def max_sigma(K, starts=400, rng=np.random.default_rng(1)):
    best = 0
    f = lambda v: -np.linalg.norm(M((v[:3] + 1j * v[3:]) / np.linalg.norm(v), K), 2)
    for _ in range(starts):
        r = minimize(f, rng.normal(size=6), method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14, 'maxiter': 20000})
        best = max(best, -r.fun)
    return best


def max_abs(K, n=400):
    best, arg = 0, None
    th = np.linspace(0, np.pi / 2, n)
    for p in th:
        for q in th:
            x, y, z = np.sin(p) * np.cos(q), np.sin(p) * np.sin(q), np.cos(p)
            v = np.linalg.eigvalsh(A_abs(x, y, z, K))[-1]
            if v > best:
                best, arg = v, (x, y, z)
    return best, arg


if __name__ == '__main__':
    # 1. the reduction reproduces the full seesaw value
    for K in [5, 7, 9, 13]:
        c = 2.0 ** -(K - 1) * comb(K - 1, (K - 1) // 2)
        s = max_sigma(K, starts=60)
        full, _ = seesaw(QK(K, 1, K / 2), 3, K + 1, starts=60, iters=3000)
        print(f"K={K}: 1/2 + c/(2(K+1)) * max sigma = {0.5 + c / (2 * (K + 1)) * s:.12f}  seesaw = {full:.12f}  conj = {p_one(K):.12f}")
        assert abs(0.5 + c / (2 * (K + 1)) * s - p_one(K)) < 1e-9, "reduction does not give Eq. (32)"
        assert abs(full - p_one(K)) < 1e-6, "full seesaw does not give Eq. (32)"
    # 2. sigma_max vs beta, and the entrywise-abs relaxation
    for K in list(range(3, 30, 2)) + [51, 101, 201, 1001]:
        beta = K - 1
        s = max_sigma(K, starts=80) if K < 60 else float('nan')
        ab, arg = max_abs(K, n=300)
        print(f"K={K:5d} beta={beta:5d}  max sigma={s:12.8f}  max lam(|M|)={ab:12.8f}  at (x,y,z)={np.round(arg, 4)}  abs<=beta: {ab <= beta + 1e-9}")
        if K >= 5:
            assert ab <= beta + 1e-9 and (np.isnan(s) or s <= beta + 1e-6), "relaxation exceeds beta"
        else:  # K = 3: the reduction does not apply (PROOF.md section 6), and the relaxation fails
            assert ab > beta
    print("ok")
