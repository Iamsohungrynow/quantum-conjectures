"""Separable bound of the precession protocol for two fixed spins.

Paper: Huynh-Vu, Zaw, Scarani, Phys. Rev. A 109, 042402 (2024), arXiv:2311.00806.
Q_K = (1/K) sum_k pos(J_k),  J_k = cos(2 pi k/K) Jx + sin(2 pi k/K) Jy  (total J of j1 (x) j2)
P_sep({j1, j2}) = max over product states |a>|b> of <a,b|Q_K|a,b>.
"""
import numpy as np
from math import comb, sqrt


def spin_ops(j):
    d = int(round(2 * j + 1))
    m = j - np.arange(d)
    jp = np.zeros((d, d))
    for i in range(1, d):
        jp[i - 1, i] = sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    jx = (jp + jp.T) / 2
    jy = (jp - jp.T) / (2j)
    jz = np.diag(m)
    return jx, jy, jz


def pos(a, tol=1e-9):
    w, v = np.linalg.eigh(a)
    f = np.where(w > tol, 1.0, np.where(w < -tol, 0.0, 0.5))
    return (v * f) @ v.conj().T


def QK(K, j1, j2):
    x1, y1, _ = spin_ops(j1)
    x2, y2, _ = spin_ops(j2)
    i1, i2 = np.eye(len(x1)), np.eye(len(x2))
    jx = np.kron(x1, i2) + np.kron(i1, x2)
    jy = np.kron(y1, i2) + np.kron(i1, y2)
    q = sum(pos(np.cos(2 * np.pi * k / K) * jx + np.sin(2 * np.pi * k / K) * jy) for k in range(K)) / K
    return (q + q.conj().T) / 2


def seesaw(q, d1, d2, starts=200, iters=300, rng=None):
    """Lower bound on max over product states (alternating top eigenvectors)."""
    rng = rng or np.random.default_rng(0)
    t = q.reshape(d1, d2, d1, d2)
    best, arg = -1, None
    for _ in range(starts):
        b = rng.normal(size=d2) + 1j * rng.normal(size=d2)
        b /= np.linalg.norm(b)
        val = -1
        for _ in range(iters):
            ma = np.einsum('iajb,a,b->ij', t, b.conj(), b)
            w, v = np.linalg.eigh(ma); a = v[:, -1]
            mb = np.einsum('iajb,i,j->ab', t, a.conj(), a)
            w, v = np.linalg.eigh(mb); b = v[:, -1]
            if w[-1] - val < 1e-15:
                val = w[-1]; break
            val = w[-1]
        if val > best:
            best, arg = val, (a, b)
    return best, arg


def p_half(K):  # Eq. (31), proven in App. C, pair {1/2, (K+1)/2}
    if K == 3:
        return 23 / 32
    return 0.5 * (1 + 2.0 ** -(K + 1) / (K + 1) * comb(K - 1, (K - 1) // 2) * (K + sqrt(3 * K * K + 18 * K + 16)))


def p_one(K):  # Conjecture 2 as written in Result 4, pair {1, K/2}
    return 0.5 * (1 + 2.0 ** -(K - 1) * comb(K - 1, (K - 1) // 2) * (K - 1) / (K + 1))


if __name__ == '__main__':
    for K in [3, 5, 7, 9, 11, 13, 15]:
        q = QK(K, 0.5, (K + 1) / 2)
        a, _ = seesaw(q, 2, K + 2, starts=60)
        q1 = QK(K, 1, K / 2)
        b, _ = seesaw(q1, 3, K + 1, starts=60)
        print(f"K={K:3d}  {{1/2,(K+1)/2}} seesaw={a:.12f} eq31={p_half(K):.12f} | "
              f"{{1,K/2}} seesaw={b:.12f} conj2={p_one(K):.12f} diff={b - p_one(K):+.2e}")
        assert abs(a - p_half(K)) < 1e-9, "Eq. (31) not reproduced"
        if K >= 5:  # K = 5 converges slowly (flat maximum), so allow 1e-6 from below
            assert -1e-6 < b - p_one(K) < 1e-9, "Eq. (32) not reproduced"
        else:
            assert b > p_one(K) + 0.03, "K = 3 should beat Eq. (32)"
    print("ok")
