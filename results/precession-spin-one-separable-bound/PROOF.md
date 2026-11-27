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

The six $m_2$ values $\pm h, \pm(h-1), \pm(h-2)$ are distinct only when $h - 2 > 0$, that is $K \ge 5$. At $K = 3$ they collide and the table no longer applies (§6).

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

At $K = 3$, $h - 2 = -\tfrac12 = -(h - 1)$, so the vectors $p$ and $n$ of §3 overlap and the reduction does not apply. Numerically:

- the product state $|1, 0\rangle \otimes (|\tfrac32, \tfrac32\rangle + e^{i\varphi} |\tfrac32, -\tfrac32\rangle)/\sqrt2$ scores $0.625$, the value Eq. (32) would give;
- a seesaw finds a product state scoring $0.660351397912$ (`k5_check.py`);
- the authors' SDP upper bound is $0.6603513978987706$ ([`data/SDP-K3.csv`](https://github.com/not-fred/arXiv-2311.00806/blob/main/data/SDP-K3.csv)).

So $P_{\mathrm{sep}}(\{1, 3/2\}) \approx 0.6603513979$, with the lower and upper bounds agreeing to about $10^{-10}$. This makes $K = 3$ a real exception to Eq. (32), but the value is not $1/2$. This part is numerical, with no closed form.
