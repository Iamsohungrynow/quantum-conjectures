"""Check of the Clebsch-Gordan derivation of the 12-state table (PROOF.md section 2).

Q_K - 1/2 = (s/2) * sum over 2-state blocks  Psi_b (|J, mb><J, mb+K| + h.c.),  s = (-1)^((K-1)/2)
  J = h = K/2   : (mb = -h)                         Psi = c
  J = h+1       : (mb = -h)                         Psi = c/(K+1)
                  (mb = -h-1), (mb = -h+1)          Psi = c*sqrt((K+2)/(2(K+1)))
  J = h-1       : nothing (Q = 1/2 there)
(paper Eqs. (B1)-(B5) and (C2) in the arXiv v3 PDF; c = 2^-(K-1) C(K-1,(K-1)/2)).

1. symbolic: the hand-derived CG expansions give the table entries for symbolic K
2. exact: the same blocks built from sympy's CG coefficients equal the table for K = 5..41
"""
import sympy as sp
from sympy.physics.quantum.cg import CG

K = sp.symbols('K', positive=True)
h = K / 2
rho = sp.sqrt((K + 2) / (2 * (K + 1)))

# hand-derived CG coefficients (|m1, m2>, spin 1 first)
al, be = 1 / sp.sqrt(h + 1), sp.sqrt(h / (h + 1))          # |h,h> = -al|1,h-1> + be|0,h>
mu, nu = sp.sqrt(h / (h + 1)), 1 / sp.sqrt(h + 1)          # |h+1,h> = mu|1,h-1> + nu|0,h>
A = sp.sqrt((2 * h - 1) * 2 * h / ((2 * h + 1) * (2 * h + 2)))
B = sp.sqrt(4 * h / ((2 * h + 1) * (h + 1)))
C = sp.sqrt(2 / ((2 * h + 1) * (2 * h + 2)))               # |h+1,h-1> = A|1,h-2> + B|0,h-1> + C|-1,h>

# entries in units of s*c/2, then converted to units of s*c/(2(K+1)) (multiply by K+1)
hand = {
    '(0,h)-(0,-h)':           -be**2 + nu**2 / (K + 1),
    '(1,h-1)-(-1,-(h-1))':    -al**2 + mu**2 / (K + 1),
    '(0,h)-(-1,-(h-1))':      al * be + mu * nu / (K + 1),
    '(1,h-1)-(0,-h)':         al * be + mu * nu / (K + 1),
    '(1,h)-(1,-h)':           C * rho,
    '(-1,h)-(-1,-h)':         C * rho,
    '(1,h)-(0,-(h-1))':       B * rho,
    '(0,h-1)-(-1,-h)':        B * rho,
    '(1,h)-(-1,-(h-2))':      A * rho,
    '(1,h-2)-(-1,-h)':        A * rho,
}
table = {
    '(0,h)-(0,-h)': -(K - 1), '(1,h-1)-(-1,-(h-1))': -1,
    '(0,h)-(-1,-(h-1))': sp.sqrt(2 * K), '(1,h-1)-(0,-h)': sp.sqrt(2 * K),
    '(1,h)-(1,-h)': 1, '(-1,h)-(-1,-h)': 1,
    '(1,h)-(0,-(h-1))': sp.sqrt(2 * K), '(0,h-1)-(-1,-h)': sp.sqrt(2 * K),
    '(1,h)-(-1,-(h-2))': sp.sqrt(K * (K - 1) / 2), '(1,h-2)-(-1,-h)': sp.sqrt(K * (K - 1) / 2),
}
print("1. symbolic check (hand CG -> table), K symbolic:")
for k, v in hand.items():
    diff = sp.simplify(sp.radsimp(v * (K + 1) - table[k]))
    # radicals: compare squares as well, signs are positive except the two negative entries
    ok = diff == 0 or sp.simplify((v * (K + 1)) ** 2 - table[k] ** 2) == 0 and sp.sign(table[k].subs(K, 9)) == sp.sign((v * (K + 1)).subs(K, 9))
    print(f"   {k:22s} -> {sp.simplify(v * (K + 1))}   ok={ok}")
    assert ok


def R_from_blocks(Kv):
    """Exact R (in units of s*c/2) on |m1,m2> built from sympy CG and the paper's Psi values."""
    hv = sp.Rational(Kv, 2)
    blocks = [(hv, -hv, 1), (hv + 1, -hv, sp.Rational(1, Kv + 1)),
              (hv + 1, -hv - 1, sp.sqrt(sp.Rational(Kv + 2, 2 * (Kv + 1)))),
              (hv + 1, -hv + 1, sp.sqrt(sp.Rational(Kv + 2, 2 * (Kv + 1))))]
    R = {}

    def ket(J, M):
        out = {}
        for m1 in (1, 0, -1):
            m2 = M - m1
            if abs(m2) <= hv:
                v = CG(1, m1, hv, m2, J, M).doit()
                if v != 0:
                    out[(m1, m2)] = v
        return out

    for J, mb, psi in blocks:
        lo, hi = ket(J, mb), ket(J, mb + Kv)
        for p, vp in lo.items():
            for q, vq in hi.items():
                for x, y in ((p, q), (q, p)):
                    R[(x, y)] = R.get((x, y), 0) + psi * vp * vq
    return {k: sp.nsimplify(sp.simplify(v)) for k, v in R.items() if sp.simplify(v) != 0}


def R_table(Kv):
    hv = sp.Rational(Kv, 2)
    t = {((0, hv), (0, -hv)): -(Kv - 1), ((1, hv - 1), (-1, -(hv - 1))): -1,
         ((0, hv), (-1, -(hv - 1))): sp.sqrt(2 * Kv), ((1, hv - 1), (0, -hv)): sp.sqrt(2 * Kv),
         ((1, hv), (1, -hv)): 1, ((-1, hv), (-1, -hv)): 1,
         ((1, hv), (0, -(hv - 1))): sp.sqrt(2 * Kv), ((0, hv - 1), (-1, -hv)): sp.sqrt(2 * Kv),
         ((1, hv), (-1, -(hv - 2))): sp.sqrt(sp.Rational(Kv * (Kv - 1), 2)),
         ((1, hv - 2), (-1, -hv)): sp.sqrt(sp.Rational(Kv * (Kv - 1), 2))}
    out = {}
    for (p, q), v in t.items():
        out[(p, q)] = out[(q, p)] = sp.Rational(1, Kv + 1) * v   # units of s*c/2
    return out


print("2. exact check with sympy CG coefficients:")
for Kv in range(5, 42, 2):
    a, b = R_from_blocks(Kv), R_table(Kv)
    keys = set(a) | set(b)
    bad = [k for k in keys if sp.simplify(a.get(k, 0) - b.get(k, 0)) != 0]
    print(f"   K={Kv}: {len(a)} nonzero entries, mismatches: {len(bad)}")
    assert not bad
print("all good")
