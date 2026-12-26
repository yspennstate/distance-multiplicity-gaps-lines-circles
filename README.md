# Distance multiplicity gaps on lines and circles

Zenodo: [doi:10.5281/zenodo.24733413](https://doi.org/10.5281/zenodo.24733413) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
This repository contains the LaTeX manuscript, exact JSON certificate (`exact_certificate.json`), and standalone zero-dependency Python verification script (`verify.py`) determining the exact maximum top-two distance-multiplicity gap $\gap(P) = a_1(P) - a_2(P)$ on lines and circles:
1. **Collinear sets:** $L(3) = 1$, $L(n) = \lfloor n/2 \rfloor - 1$ for $n \ge 4$, with unique even-order extremal graph $P_4 \sqcup (m-2)P_2$ ($n = 2m \ge 6$).
2. **Cocircular sets:** $C(3) = 1$, $C(4) = C(5) = 2$, and $C(n) = n - 3$ ($3 \mid n$) or $n - 4$ ($3 \nmid n$) for $n \ge 6$, controlled by $2\pi/3$-rotation orbits for $n \ge 9$.
3. **Equilateral-free circles:** $C_0(n) = \lfloor n/2 \rfloor$ for all $n \ge 3$, realized by rational $\pi/2$-rotated squares.

## Contents
- `main.tex` / [`main.pdf`](main.pdf) — self-contained manuscript.
- `exact_certificate.json` — exact algebraic witnesses in $\mathbb{Q}$ and $\mathbb{Q}(\sqrt{3})$ for $3 \le n \le 60$.
- `verify.py` — standalone standard-library exact verifier (`python verify.py`, `rc=0`).
