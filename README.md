# A 1254/449 Universal Upper Bound for Tuza's Conjecture

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24633227.svg)](https://doi.org/10.5281/zenodo.24633227)
[![License: CC BY 4.0 / MIT](https://img.shields.io/badge/License-CC--BY--4.0%20%2F%20MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB.svg)](verify_tuza_1254_449.py)

Manuscript, LaTeX source, and independent verification suite for:

> **A 1254/449 Universal Upper Bound for Tuza's Conjecture via Blue-Edge Conflict Dichotomy and Surviving-Triangle Opposite-Edge Elimination**
> **Author:** Sen Cao
> **Date:** November 2026
> **DOI:** [10.5281/zenodo.24633227](https://doi.org/10.5281/zenodo.24633227)

## Main Results

1. **Theorem 1.1 (Full 1-Red-2-Blue Triangle Families):** For every red-blue edge-colored finite simple graph $H$ and its full $1$-red-$2$-blue triangle family $\mathcal{F}(H)$,
   $$\tau(\mathcal{F}(H)) \le \frac{5}{2}\nu(\mathcal{F}(H)) - \frac{1}{2}u,$$
   where $u$ is the number of triangles in a maximum packing $M$ whose red edge lies in no other triangle of $\mathcal{F}(H)$.
2. **Theorem 1.2 (Universal Tuza Bound):** Every finite simple graph $G$ satisfies
   $$\tau(G) \le \frac{1254}{449}\nu(G) \approx 2.79287305\,\nu(G),$$
   certified by the exact non-negative integer dual identity $898\,\tau(G) \le 2508\,\nu(G) - 18 r_2 - 152 s_1 - 152 s_2 \le 2508\,\nu(G)$.

| Reference | Colored Family $\tau(\mathcal{F})/\nu(\mathcal{F})$ | Universal Bound $c$ | Decimal |
| :--- | :--- | :--- | :--- |
| Haxell (1999) | — | $66/23$ | `2.86956522` |
| Yi (Aug 2026) | $1+\sqrt{3} \approx 2.7321$ (2-col.) | $(162+4\sqrt{3})/59$ | `2.86319036` |
| Wang (Sep 2026) | $8/3 \approx 2.6667$ (full 1R2B) | $165/59$ | `2.79661017` |
| Hughes (Nov 2026) | unmerged (8/3 framework) | $81/29$ | `2.79310345` |
| **This work (Nov 2026)** | **$5/2 = 2.5000$ (full 1R2B)** | **$1254/449$** | **`2.79287305`** |

## Repository Structure

```text
.
├── paper/
│   ├── A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.pdf
│   └── A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.tex
├── .github/
│   └── workflows/
│       └── verify.yml
├── verify_tuza_1254_449.py
├── verification_log.txt
├── requirements.txt
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
```

## Quick Start

### Run the Independent Verification Suite

```bash
python3 -m pip install -r requirements.txt
python3 verify_tuza_1254_449.py
```

The script independently checks:
1. Exact symbolic rational dual LP identity `898 * tau(G) <= 2508*n - 18*r2 - 152*s1 - 152*s2` (`1254/449 < 81/29 < 165/59`).
2. Exhaustive verification of Lemma 2.4 (opposite-edge elimination on conflicting $M_1$ triangles), cross-checked by a standalone exact recursive branch-and-bound solver and OR-Tools CP-SAT (`OPTIMAL` status verified).
3. Exhaustive verification of Lemma 2.5 (Blue-Edge Conflict Degree Dichotomy), covering all $K_3$ $3$-/$4$-/$5$-triangle extensions and all $K_{1,3}$ claw configurations with non-packing red-edge coincidences allowed, cross-checked by both exact solvers.
4. Exact enumeration of all $16$ bipartition bit assignments confirming the $6/16 = 3/8$ opposite-edge probability.
5. Direct construction and validity audit of $C_1$, $C_{2B}$, Theorem 1.1, and Lemma 2.5 on explicit active gadgets and 250 random red-blue graphs.
6. Direct construction and validity audit of Lemma 4.1 (`|C_T5| <= 3n - s0 - 2(s1 + s2)`) on an explicit 3-page book graph ($s_1 = 1$) and 120 random general graphs.

### Compile the Manuscript from LaTeX Source

```bash
cd paper
pdflatex A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.tex
pdflatex A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.tex
```

## Citation

If you use this manuscript or verification suite, please cite:

```bibtex
@misc{cao2026tuza1254,
  author       = {Sen Cao},
  title        = {A 1254/449 Universal Upper Bound for Tuza's Conjecture via Blue-Edge Conflict Dichotomy and Surviving-Triangle Opposite-Edge Elimination},
  month        = nov,
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24633227},
  url          = {https://doi.org/10.5281/zenodo.24633227}
}
```

## License

- Manuscript (`paper/*.pdf`, `paper/*.tex`) and documentation (`README.md`, `verification_log.txt`): **CC-BY-4.0**.
- Verification code (`verify_tuza_1254_449.py`): **MIT License**.
