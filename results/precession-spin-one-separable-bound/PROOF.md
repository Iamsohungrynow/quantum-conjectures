# Proof

Pair $\{1, K/2\}$, $K$ odd. Write $h = K/2$, $s = (-1)^{(K-1)/2}$, and

$$c = \frac{1}{2^{K-1}}\binom{K-1}{\frac{K-1}{2}}, \qquad \beta = K-1, \qquad \gamma = \sqrt{2K}, \qquad \delta = \sqrt{K(K-1)/2}.$$

Conjecture 2 reads $P_{\mathrm{sep}} = \tfrac12 + \tfrac c2 \cdot \tfrac{K-1}{K+1}$.

Product basis states are written $|m_1, m_2\rangle$, spin 1 first.

## 1. Lower bound

For $|a\rangle = |1, 0\rangle$ and $|b\rangle = (|h, h\rangle + e^{i\varphi}|h, -h\rangle)/\sqrt2$ with a suitable $\varphi$, the score is exactly the conjectured value. For $K \ge 5$ this follows from §3, where $a = (0, 1, 0)$ gives $\sigma_{\max}(M) = \beta$. `k5_check.py` evaluates the state directly at $K = 3$ and $K = 5$. So the conjectured value is always a lower bound, and only the upper bound needs proof.

## 2. Structure of $Q_K - \tfrac12$

$Q_K$ is a function of the total $\mathbf J$, so it acts block by block on $1 \otimes h = (h-1) \oplus h \oplus (h+1)$. By the paper's Eqs. (B1)–(B5):

- on $J = h - 1 < K/2$, $Q_K = \tfrac12$;
- on $J \in \{h, h+1\}$ (so $K/2 \le J < K$),
  $$Q_K - \tfrac12 = \frac s2 \sum_b \Psi_b \big( |J, \bar m_b\rangle\langle J, \bar m_b + K| + \mathrm{h.c.} \big)$$
  over the two-state blocks $\{\bar m_b, \bar m_b + K\}$ that fit inside $[-J, J]$. One-state blocks contribute nothing, because $\mathrm{sgn}(J_x)$ has zero diagonal.

This leaves one block for $J = h$ ($\bar m = -h$, $\Psi = c$) and three for $J = h + 1$ ($\bar m = -h$ with $\Psi = c/(K+1)$, and $\bar m = -h \mp 1$ with $\Psi = c\sqrt{(K+2)/(2(K+1))}$). All of these come from the paper's Eq. (C2).

Expanding with the spin-1 Clebsch–Gordan table puts $Q_K - \tfrac12$ on just 12 product states for every $K \ge 5$. In units of $s\,c/(2(K+1))$, its nonzero matrix elements (and their transposes) are:

| $\langle m_1, m_2 \vert$ | $\vert m_1', m_2' \rangle$ | value |
|---|---|---|
| $(1, h)$ | $(1, -h)$ | $1$ |
| $(1, h)$ | $(0, -(h-1))$ | $\gamma$ |
| $(1, h)$ | $(-1, -(h-2))$ | $\delta$ |
| $(1, h-1)$ | $(0, -h)$ | $\gamma$ |
| $(1, h-1)$ | $(-1, -(h-1))$ | $-1$ |
| $(1, h-2)$ | $(-1, -h)$ | $\delta$ |
| $(0, h)$ | $(0, -h)$ | $-\beta$ |
| $(0, h)$ | $(-1, -(h-1))$ | $\gamma$ |
| $(0, h-1)$ | $(-1, -h)$ | $\gamma$ |
| $(-1, h)$ | $(-1, -h)$ | $1$ |

For example, the $(0, h)$–$(0, -h)$ entry is $\tfrac{sc}2\big[-\tfrac{h}{h+1} + \tfrac{1}{(h+1)(K+1)}\big] = -\tfrac{sc(K-1)}{2(K+1)}$.

`cg_derivation.py` checks every entry symbolically for general $K$, and exactly with sympy's CG coefficients for $K = 5, \dots, 41$. `check_entries.py` compares the table with the full $Q_K$, built numerically from scratch, for every odd $K \le 101$. The worst relative deviation is $1.8 \times 10^{-14}$.

The six $m_2$ values $\pm h, \pm(h-1), \pm(h-2)$ are distinct only when $h - 2 > 0$, that is $K \ge 5$. At $K = 3$ the table still gives $Q_3$ exactly (`k3_exact.py` checks this), but the $m_2$ values collide, so the reduction of §3 fails there (§6).

## 3. Reduction to a 3×3 matrix

Let $a = (a_1, a_0, a_{-1})$ and $b = (b_{m})_{m=-h}^{h}$ be unit vectors. Every entry in the table pairs a positive $m_2$ with a negative $m_2'$. Collecting terms gives

$$\langle a, b | Q_K | a, b\rangle - \tfrac12 = \frac{c}{2(K+1)} \cdot 2\,\mathrm{Re}\; p^\dagger M(a)\, n,$$

with $p = (b_h, b_{h-1}, b_{h-2})$ and $n = (b_{-h}, b_{-h+1}, b_{-h+2})$. The sign $s$ has been absorbed into a phase on $n$, and

$$M(a) = \begin{pmatrix} t & \gamma u & \delta w \\ \gamma u & -w & 0 \\ \delta w & 0 & 0 \end{pmatrix}, \qquad t = |a_1|^2 + |a_{-1}|^2 - \beta |a_0|^2, \quad u = a_1^* a_0 + a_0^* a_{-1}, \quad w = a_1^* a_{-1}.$$

Since $p$ and $n$ are disjoint parts of the unit vector $b$, the maximum of $2\,\mathrm{Re}\, p^\dagger M n$ over $b$ is $\sigma_{\max}(M(a))$. It is reached with $|p| = |n| = 1/\sqrt2$ along the top singular vectors. Therefore

$$P_{\mathrm{sep}}(\{1, K/2\}) = \frac12 + \frac{c}{2(K+1)} \max_{\|a\| = 1} \sigma_{\max}(M(a)),$$

and **Conjecture 2 is equivalent to $\sigma_{\max}(M(a)) \le \beta$ for every unit vector $a$**. Equality holds at $a = (0, 1, 0)$, where $M = \mathrm{diag}(-\beta, 0, 0)$. `reduce.py` checks that this formula reproduces the full seesaw for $K = 5, 7, 9, 13$.

## 4. Upper bound for odd K ≥ 7

Write $x = |a_1|$, $y = |a_{-1}|$, $z = |a_0|$, $r = x^2 + y^2 = 1 - z^2$ and $p = xy$. Then $p \le r/2 \le 1/2$ and $(x+y)^2 \le 2r$.

Since $|u| \le z(x+y)$ and $|w| = p$, every entry of $M(a)$ is bounded in absolute value by the corresponding entry of the nonnegative symmetric matrix

$$A = \begin{pmatrix} |t| & \gamma z(x+y) & \delta p \\ \gamma z(x+y) & p & 0 \\ \delta p & 0 & 0 \end{pmatrix}.$$

For any matrix, $\sigma_{\max}(M) \le \sigma_{\max}(|M|)$, and the spectral norm is monotone on nonnegative matrices. So $\sigma_{\max}(M(a)) \le \lambda_{\max}(A)$, and it is enough to show $\beta I - A \succeq 0$. The lower-right block $\mathrm{diag}(\beta - p, \beta)$ is positive, so by the Schur complement this is equivalent to

$$\beta - |t| \;\ge\; \frac{\gamma^2 z^2 (x+y)^2}{\beta - p} + \frac{\delta^2 p^2}{\beta}. \tag{$*$}$$

Use $\gamma^2 = 2(\beta + 1)$ and $\delta^2 = \beta(\beta+1)/2$.

**Case $t \le 0$.** Then $\beta - |t| = \beta - (\beta z^2 - r) = (\beta+1) r$. Dividing $(*)$ by $\beta + 1$, it becomes

$$r - \frac{p^2}2 \;\ge\; \frac{2 z^2 (x+y)^2}{\beta - p}.$$

The left side is at least $r - r/8 = 7r/8$, because $p^2 \le r^2/4 \le r/4$. The right side is at most $4r/(\beta - \tfrac12)$, using $z^2 \le 1$, $(x+y)^2 \le 2r$ and $p \le \tfrac12$. So the inequality holds once $\beta \ge \tfrac12 + \tfrac{32}{7} \approx 5.07$, that is for $K \ge 7$.

**Case $t > 0$.** Then $(\beta+1) r > \beta$, so $z^2 < 1/(\beta+1)$. The left side of $(*)$ is $2\beta - (\beta+1) r \ge \beta - 1$. The right side is at most $\tfrac{4}{\beta - 1/2} + \tfrac{\beta+1}{8}$. The inequality $\beta - 1 \ge \tfrac{4}{\beta - 1/2} + \tfrac{\beta + 1}8$ holds for every $\beta \ge 4$ (at $\beta = 4$ it reads $3 \ge 99/56$), and the gap grows with $\beta$.

So $\sigma_{\max}(M(a)) \le \beta$ for every odd $K \ge 7$. Together with §1 this proves Conjecture 2 for odd $K \ge 7$. `reduce.py` also scans $\lambda_{\max}(A)$ on a grid for $K$ up to 1001.

## 5. K = 5

Here $\beta = 4$. The case $t > 0$ is already covered by §4. For $t \le 0$, the bound $7r/8 \ge 4r/(\beta - \tfrac12)$ fails at $\beta = 4$, so keep $z^2 = 1 - r$ and $(x+y)^2$ exact.

Write $s_2 = (x+y)^2$, so that $r = s_2 - 2p$, with $0 \le p \le s_2/4$ and $0 \le s_2 \le 2$. Multiplying the $t \le 0$ inequality by $\beta - p > 0$, it becomes

$$g(p, s_2) = \Big(r - \frac{p^2}{2}\Big)(\beta - p) - 2(1 - r)\, s_2 \;\ge\; 0.$$

- $\partial g / \partial p = -(\beta - p)(2 + p) - (r - p^2/2) - 4 s_2 < 0$, because $r - p^2/2 \ge 2p - p/4 \ge 0$. So the minimum over $p$ is at $p = s_2/4$:
  $$g\big(\tfrac{s_2}4, s_2\big) = \Big(\frac\beta2 - 2\Big) s_2 + \Big(\frac78 - \frac{\beta}{32}\Big) s_2^2 + \frac{s_2^3}{128}.$$
- For $\beta \ge 4$ this is nonnegative. When $\tfrac78 - \tfrac\beta{32} \ge 0$, every term is nonnegative. Otherwise use $s_2^2 \le 2 s_2$: the sum is at least $(\tfrac{7\beta}{16} - \tfrac14)\, s_2 \ge 0$.
- At $\beta = 4$ it equals $s_2^2 (s_2 + 96)/128$. The margin is fourth order in $|a - (0,1,0)|$, which fits the slow convergence of the seesaw at $K = 5$.

So $\sigma_{\max}(M(a)) \le 4$, and $P_{\mathrm{sep}}(\{1, 5/2\}) = \tfrac12 + \tfrac{c}{2} \cdot \tfrac46 = \tfrac58$, since $c = \tfrac{6}{16}$ at $K = 5$. `k5_check.py` checks the algebra with sympy and evaluates $g$ on a grid for $\beta = 4, 6, 50$.

With §4, Conjecture 2 holds for every odd $K \ge 5$.

## 6. K = 3

At $K = 3$, $h - 2 = -\tfrac12 = -(h - 1)$, so the vectors $p$ and $n$ of §3 overlap and the reduction does not apply. The value is

$$P_{\mathrm{sep}}(\{1, \tfrac32\}) = P^* = 0.66035139791238450671677190813811648356228412770971\ldots,$$

the largest real root of the irreducible polynomial

$$m(P) = 110633156608\,P^6 - 341404680192\,P^5 + 435303690240\,P^4 - 293513768960\,P^3 + 110378414976\,P^2 - 21949641120\,P + 1803185191 .$$

Eq. (32) would give $0.625$. Of the value above:

- the lower bound $P_{\mathrm{sep}} \ge P^*$ is proved (§6.1–6.3);
- the upper bound is proved up to $1.2 \times 10^{-12}$ (§6.5);
- exact equality is numerical (§6.6).

### 6.1 $Q_3$ exactly

For $1 \otimes \tfrac32$ the total spin is $J \in \{\tfrac12, \tfrac32, \tfrac52\}$, so $J_x$ has the eigenvalues $\pm\tfrac12, \pm\tfrac32, \pm\tfrac52$ and none at zero. Hence $\mathrm{pos}(J_k) = \tfrac12(1 + \mathrm{sgn}\,J_k)$. On those six points, $\mathrm{sgn}$ agrees with the odd polynomial

$$\mathrm{sgn}(J_x) = \tfrac1{10} J_x^5 - \tfrac{11}{12} J_x^3 + \tfrac{1067}{480} J_x .$$

Since $J_k = e^{-i\varphi_k J_z} J_x e^{i\varphi_k J_z}$ with $\varphi_k = 2\pi k/3$, the $(M, M')$ entry of $\mathrm{sgn}(J_k)$ carries the phase $e^{-i(M - M')\varphi_k}$, where $M = m_1 + m_2$. Averaging over $k$ keeps exactly the entries with $M - M' \equiv 0 \pmod 3$. An odd polynomial in $J_x$ only connects $M$ and $M'$ that differ by an odd integer, and $|M - M'| \le 5$. So only $M - M' = \pm 3$ survives:

$$Q_3 = \tfrac12 + \tfrac12\,\big[\mathrm{sgn}(J_x)\big]_{M - M' = \pm 3}.$$

Its ten independent nonzero entries are the table of §2 at $K = 3$, in units of $sc/(2(K+1)) = -\tfrac1{16}$, with $\gamma = \sqrt6$, $\delta = \sqrt3$ and $\beta = 2$.

### 6.2 A two-angle family

Order the bases as $m_1 = 1, 0, -1$ and $m_2 = \tfrac32, \tfrac12, -\tfrac12, -\tfrac32$, and take the real product states

$$|a\rangle = x\,(|1\rangle + |{-1}\rangle) + z\,|0\rangle, \qquad |b\rangle = c\,(|\tfrac32\rangle + |{-\tfrac32}\rangle) - d\,(|\tfrac12\rangle + |{-\tfrac12}\rangle),$$

with $2x^2 + z^2 = 1$ and $2c^2 + 2d^2 = 1$. Write $u = (\sqrt2\,x, z)$, a unit vector, and $(\sqrt2\,c, \sqrt2\,d) = (\cos\theta, \sin\theta)$. Then, as a sympy identity,

$$\langle a, b | Q_3 | a, b \rangle = \frac12 + \frac1{32}\, u^{\mathsf T} A(\theta)\, u, \qquad A(\theta) = \begin{pmatrix} -\tfrac12 - \tfrac32\cos 2\theta + \sqrt3 \sin 2\theta & 2\sqrt3 \sin 2\theta \\ 2\sqrt3 \sin 2\theta & 2(1 + \cos 2\theta) \end{pmatrix}.$$

Maximizing over $u$, the best value in the family is $\tfrac12 + \Lambda/32$ with $\Lambda = \max_\theta \lambda_{\max}(A(\theta))$. The state of §1 is $\theta = 0$, $u = (0, 1)$, which gives $\lambda = 4$ and the value $0.625$.

### 6.3 Elimination

The discriminant $(A_{11} - A_{22})^2 + 4A_{12}^2$ can vanish only where $\sin 2\theta = 0$. There $A_{11} - A_{22}$ equals $-6$ (at $\cos 2\theta = 1$) or $1$ (at $\cos 2\theta = -1$), so it never vanishes. Hence $\lambda_{\max}(A(\theta))$ is a simple eigenvalue and smooth in $\theta$, and its maximum is reached at a critical point. At a critical point, both $\det(A(\theta) - \lambda) = 0$ and $\partial_\theta \det(A(\theta) - \lambda) = 0$ at fixed $\lambda$.

Put $p = \cos 2\theta$, $q = \sin 2\theta$ and $s = \sqrt3$. A lex Gröbner basis of

$$\{\det(A - \lambda),\ q\,\partial_p \det(A - \lambda) - p\,\partial_q \det(A - \lambda),\ p^2 + q^2 - 1,\ s^2 - 3\}$$

has exactly one element in $\lambda$ alone. It is proportional to $\lambda(\lambda - 4)\,S(\lambda)$, where

$$S(\lambda) = 26377\lambda^6 - 72519\lambda^5 - 813885\lambda^4 + 1287520\lambda^3 + 6507744\lambda^2 + 372480\lambda - 6473984 .$$

$S$ is irreducible over $\mathbb Q$ and has six real roots. The two largest are $4.2867\ldots$ and $\lambda^* = 5.13124473319630421493670106\ldots$

At the rational point $(\cos\theta, \sin\theta) = (\tfrac35, \tfrac45)$, $\lambda_{\max} = 4.8377\ldots$, which is above $4.2867$. So $\Lambda = \lambda^*$, and the best value in the family is

$$P^* = \frac12 + \frac{\lambda^*}{32}.$$

Substituting $\lambda = 32P - 16$ into $S$ and dividing by $256$ gives $m(P)$. Since every state in the family is a product state, this proves $P_{\mathrm{sep}} \ge P^*$.

The maximizer has

$$x = 0.45257497987999495616\ldots, \quad z = 0.76834352679855663714\ldots, \quad c = 0.53297867849265024146\ldots, \quad d = 0.46468669904810936705\ldots$$

So $|a_0|^2 = z^2 = 0.5904$, far from the state $|1, 0\rangle$ that is optimal for $K \ge 5$.

### 6.4 No expression in radicals

The Galois group of $S$ is $S_6$. sympy's `galois_group` gives this, and `k3_exact.py` also checks it directly:

- $S$ is irreducible, so the group is transitive.
- Modulo 7, which divides neither the discriminant nor the leading coefficient, $S$ factors into degrees $(5, 1)$. By Dedekind's theorem the group contains a 5-cycle. The stabilizer of a point is then transitive on the other five points, so the group is 2-transitive and hence primitive.
- Modulo 109, the factor degrees are $(2, 1, 1, 1, 1)$, so the group contains a transposition.
- By Jordan's theorem, a primitive group that contains a transposition is the full symmetric group.

$S_6$ is not solvable, so $\lambda^*$ and $P^*$ cannot be written with radicals. The minimal polynomial $m(P)$ is the closed form. Its leading coefficient is $26377 \cdot 2^{22}$.

### 6.5 Upper bound

For any $R \succeq 0$ and any product state, $\langle a, b | R^{T_B} | a, b\rangle = \langle a, \bar b | R | a, \bar b\rangle \ge 0$. Therefore $P_{\mathrm{sep}} \le \lambda_{\max}(Q_3 + R^{T_B})$.

`k3_global.py` turns this into a certified bound:

1. It optimizes $R = LL^{\mathsf T}$ numerically.
2. It rounds $L$ to rationals, so $R \succeq 0$ holds exactly.
3. It replaces $Q_3$ by a rational $Q_r$, with $\sqrt3$ and $\sqrt6$ truncated to 30 decimals. This costs at most $1.2 \times 10^{-29}$ in spectral norm.
4. An exact rational $LDL^{\mathsf T}$ factorization shows that $\lambda' I - Q_r - R^{T_B}$ is positive definite for a rational $\lambda'$ just above $P^*$.

Together,

$$P^* \le P_{\mathrm{sep}}(\{1, \tfrac32\}) \le P^* + 1.2 \times 10^{-12}.$$

### 6.6 Equality (numerical)

The evidence that $P_{\mathrm{sep}} = P^*$ exactly:

- **Random starts.** 20000 random complex starts of the unrestricted seesaw ($a \in \mathbb C^3$, $b \in \mathbb C^4$) all end within $10^{-9}$ of $P^*$. The best is $P^* + 8 \times 10^{-16}$, which is double-precision rounding. No other local maximum appeared.
- **High precision.** Refined at 120 digits, the unrestricted seesaw agrees with $P^*$ to 115 digits. Its maximizer is the real state of §6.3 up to phases and the rotation by $2\pi/3$ about $z$, which is a symmetry of $Q_3$.
- **Local maximum.** At that state, both factors are top eigenvectors of their reduced operators, with gaps $0.218$ and $0.105$. On the product-state manifold with the two global phases removed (10 directions), the Hessian has eigenvalues in $[-0.907, -0.157]$, so the state is a strict local maximum.
- **Witness.** The bound of §6.5 can be pushed to $P^* + 10^{-12}$, and then $Q_3 + R^{T_B}$ has a threefold top eigenvalue, one for each of the three rotated maximizers.
- **Cross-check, not used in the proof.** PSLQ (`mpmath.findpoly`) on 100 digits of either numerical maximum returns $m(P)$. It finds no relation of lower degree with coefficients up to $10^{12}$.
- **The authors' data** ([`data/`](https://github.com/not-fred/arXiv-2311.00806/tree/main/data), row `3,4,3`). The SPI lower bound $0.6603513979123761$ is $8.4 \times 10^{-15}$ below $P^*$. The SDP value $0.6603513978987706$ is $1.4 \times 10^{-11}$ below $P^*$, which is within solver tolerance.

What would make equality a theorem is an exact dual certificate over $\mathbb Q(\lambda^*)$: an $R \succeq 0$ with $\lambda^* I - Q_3 - R^{T_B} \succeq 0$. By complementary slackness, for each of the three maximizers $(a, b)$, $R$ must vanish on $a \otimes \bar b$, and $\lambda^* I - Q_3 - R^{T_B}$ must vanish on $a \otimes b$. These are linear conditions over $\mathbb Q(\lambda^*)$. This has not been attempted.
