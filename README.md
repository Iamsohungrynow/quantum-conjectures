# Conjectures and corrections in quantum information

Proofs, counterexamples and corrections for published claims in quantum information. Every result comes with a written argument and with scripts that reproduce each number and check each algebraic step.

Curated by Martina Zhe Ying Lee. These are unrefereed notes, not peer-reviewed papers.

## Results

| # | Result | Paper | Status |
|---|---|---|---|
| **1.** | [Separable bound of the precession protocol for spins {1, K/2}: Conjecture 2 holds at K = 5, and the K = 3, 5 values on p. 8 are corrected](results/precession-spin-one-separable-bound/) | Huynh-Vu, Zaw, Scarani, [Phys. Rev. A 109, 042402](https://doi.org/10.1103/PhysRevA.109.042402) (2024) | ✉️ 🧮 |

**Status**

| Mark | Meaning |
|---|---|
| ✉️ | The paper's authors confirmed the result |
| 📄 | An erratum or a new version of the paper has been published |
| ✅ | Lean-verified |
| 🧮 | Written proof, with every algebraic step checked symbolically or in exact arithmetic |
| 🔢 | Numerical evidence only |

## How results get here

1. Before a result is listed, the paper's authors are told about it by email. It is published here once they reply, or 14 days after the email.
2. Prior work is credited in each result's README. If someone else proved a statement first, the result says so.
3. Every result folder has a `verification/` directory, and `scripts/verify.py` runs all of them.

## Layout

```
results/<slug>/README.md       what the paper claims, what is new here, status, prior work
results/<slug>/PROOF.md        the written argument
results/<slug>/verification/   scripts that reproduce every number in the README and PROOF
scripts/verify.py              runs every verification script and fails on any mismatch
```

## Verification

Python 3.12 is used in CI.

```
pip install -r requirements.txt
python scripts/verify.py           # every check, about 15 minutes
python scripts/verify.py --quick   # skips the long parameter scans, under a minute
```

## Methods

Search and computations were AI-assisted. I checked every result myself, and so do the scripts in its folder.

## How to cite

See [CITATION.cff](CITATION.cff), or cite the result folder directly, for example:

```
M. Z. Y. Lee, "Separable bound of the precession protocol for spins {1, K/2}",
quantum-conjectures (2026), https://github.com/Iamsohungrynow/quantum-conjectures/tree/main/results/precession-spin-one-separable-bound
```

## License

[MIT](LICENSE).
