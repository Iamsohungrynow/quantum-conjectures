# Separable bound of the precession protocol for spins {1, K/2}

**Paper.** K.-N. Huynh-Vu, L. H. Zaw, V. Scarani, *Certification of genuine multipartite entanglement in spin ensembles with measurements of total angular momentum*, [Phys. Rev. A 109, 042402 (2024)](https://doi.org/10.1103/PhysRevA.109.042402), [arXiv:2311.00806](https://arxiv.org/abs/2311.00806) (v3, 9 Nov 2026).

**Status.** ✉️ authors confirmed (November 2026) · 🧮 written proof with symbolic and exact-arithmetic checks · no Lean formalization of the K = 5 case.

## The claim in the paper

For two spins $j_1, j_2$ with total angular momentum $\mathbf J$, the precession protocol with $K$ (odd) measurement directions uses

$$Q_K = \frac1K \sum_{k=0}^{K-1} \mathrm{pos}\big(\cos\tfrac{2\pi k}{K} J_x + \sin\tfrac{2\pi k}{K} J_y\big),$$

where $\mathrm{pos}(X)$ is the projector onto the positive eigenspace of $X$. The separable bound is the best score of a product state,

$$P_{\mathrm{sep}}(\{j_1, j_2\}) = \max_{|a\rangle, |b\rangle} \langle a, b | Q_K | a, b\rangle .$$

Conjecture 2 (Eq. 32) says that for the pair $\{1, K/2\}$ and odd $K \ge 7$

$$P_{\mathrm{sep}}(\{1, K/2\}) = \frac12\left[1 + \frac{1}{2^{K-1}}\binom{K-1}{\frac{K-1}{2}} \frac{K-1}{K+1}\right].$$

Page 8 explains why $K = 3$ and $K = 5$ are left out: it says $P_{\mathrm{sep}}(\{1, K/2\}) = 1/2$ for both.

## What is shown here

1. **K = 5: the formula holds.** $P_{\mathrm{sep}}(\{1, 5/2\}) = 5/8 = 0.625$, which is what Eq. (32) gives at $K = 5$. [PROOF.md §5](PROOF.md#5-k--5) has the proof. With the K ≥ 7 case below, Conjecture 2 therefore holds for every odd $K \ge 5$.
2. **K = 3: the formula fails, and the value is not 1/2.** A seesaw product state scores $0.660351397912$. This matches the authors' own SDP upper bound $0.6603513978987706$ and lower bound $0.6603513979123761$ in their data repository ([`data/SDP-K3.csv`, `data/SPI-K3.csv`](https://github.com/not-fred/arXiv-2311.00806/tree/main/data)). Eq. (32) would give $0.625$. This value is numerical (🔢).
3. **The sentence on p. 8 is a typo.** Both values are above 1/2: with a suitable phase $\varphi$, the state $|1,0\rangle \otimes (|\tfrac K2, \tfrac K2\rangle + e^{i\varphi} |\tfrac K2, -\tfrac K2\rangle)/\sqrt2$ already scores $0.625$ at $K = 3$ and at $K = 5$. The paper's plots and data have the right values. Only the sentence is wrong, and the authors confirmed this.
4. **A short written proof for every odd K ≥ 7** ([PROOF.md §4](PROOF.md#4-upper-bound-for-odd-k--7)). This part is not new, because a Lean proof came first (see below). The argument here is different and fits on a page: it reduces the problem to a 3×3 matrix and applies one Schur complement.

## Prior work

- **K ≥ 7 in Lean.** The Omega Institute's [`trureturing`](https://github.com/the-omega-institute/trureturing) library (branch `dev`) proves Conjecture 2 for every odd $K \ge 7$ as `theorem result : claim` in [`D5/S3/Quantum/Entanglement/PrecessionSpinOneSeparableBound.lean`](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Entanglement/PrecessionSpinOneSeparableBound.lean). The file was there by 4 October 2026. Its [blueprint](https://github.com/the-omega-institute/trureturing/blob/dev/Blueprint/D5/S3/Quantum/Entanglement/PrecessionSpinOneSeparableBound.md) uses a different method from §4 here: a six-index off-diagonal block and a squared Frobenius estimate.
- **Conjecture 3** was refuted by H. Ma and W. Zhang (singlet padding). The authors' erratum, [Phys. Rev. A 114, 059901 (2026)](https://doi.org/10.1103/vqpq-8x8m), and arXiv v3 add the missing assumption. That is unrelated to the K = 3, 5 sentence.

## What the proof relies on

- The block form of $Q_K$ from the paper, Eqs. (B1)–(B5) and (C2) (the values $\Psi$, derived in the paper's ref. [42]). These values were not re-derived here. `check_entries.py` builds $Q_K$ from scratch and confirms the resulting 12-entry table for every odd $K \le 101$.
- Standard Clebsch–Gordan coefficients for $1 \otimes K/2$, checked against sympy's exact `CG` in `cg_derivation.py`.

## Reproduce

From the repository root, `python scripts/verify.py` runs all of these. Each script can also be run on its own from this folder's `verification/` directory.

| Script | What it checks | Time |
|---|---|---|
| `sepbound.py` | $Q_K$, seesaw, Eq. (31) for $\{1/2, (K+1)/2\}$ and Eq. (32) for $\{1, K/2\}$ at K = 3…15 | seconds |
| `cg_derivation.py` | The CG step of §2, symbolically for general K and exactly for K = 5…41 | seconds |
| `k5_check.py` | The K = 3, 5 product-state values, the K = 3 seesaw value, and the K = 5 inequality of §5 | seconds |
| `check_entries.py` | The 12-entry table of §2 against the full $Q_K$ for every odd K in [5, 101] | ~2 min |
| `reduce.py` | The 3×3 reduction of §3 against the full seesaw, and the relaxation of §4 for K up to 1001 | ~12 min |
