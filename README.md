# Explicit sublinear extension complexity for convex 3-polytopes and nonnegative rank for rank-four matrices

Qian Peng and Peiwei Wu · January 1, 2027

[GitHub repository](https://github.com/zxcipo753/sublinear-extension-complexity-convex-3-polytopes-rank4-nonnegative-rank) · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Results

For a convex three-dimensional polytope with $V$ vertices and $F$ facets, the manuscript proves

$$
\operatorname{xc}(P) \le 2500\min(V,F)^{1-2^{-741}}.
$$

For any real nonnegative $m\times n$ matrix of ordinary rank at most four, it proves

$$
\operatorname{rank}_+(M) \le 2500\min(m,n)^{1-2^{-741}}.
$$

The proof groups rows into tetrahedra, uses a planar graph to isolate the columns that require special treatment, and finds compatible positive scalings so several columns can share a factor. The main argument uses a volume bound in dimension four. Appendix A replaces it with a determinant estimate and improves the exponent saving to $2^{-309}$ in both results.

A rational perturbation of the integer moment curve gives $n$-vertex polytopes with extension complexity at least $\sqrt{12n}-4$ and the same vertex–facet incidences as examples with logarithmic extension complexity. Every nonnegative matrix of ordinary rank at most four admits a cover of its positive support by $O(\log(2+\min(m,n)))$ all-positive rectangles. The sharp worst-case exponent remains open.

## Finite verification

Use Python 3.9 or later with the standard library. From the directory containing the script, run

```sh
python3 -I -B verify.py
```

To treat warnings as errors, run `python3 -I -B -W error verify.py`. Assertions must be enabled. A successful run prints a final line beginning with `PASS` and exits with status zero.

The script checks exact finite examples of the comparison procedure, ordered positions, price cycles, contact edges, factor reconstruction, folding, incidence orientations, and perturbation estimates. Its constants line reports the **Appendix A** parameters $\beta=2^{-302}$ and $\varepsilon=2^{-309}$. The main proof uses $\beta=2^{-734}$ and $\varepsilon=2^{-741}$. In the default run only the coarse comparison examples reach the second stream. The script does not construct the extremely large sample or rational coordinates, prove the volume bound, or certify the universal theorems. All proofs are in the manuscript.

A separate finite test reaches both streams with the fine rule. To reproduce it, use the increasing-order loop from `check_streams(True)` with `data = {i: around(2**(224*(i+1))) for i in range(56)}` and only `mode = 0`. Keep one unused test as in the default loop. The counts are 51 first-stream comparisons, 9 second-stream comparisons, a longest output of 3, and 4 pairs of later tests satisfying both ratio bounds.

## Files

| File | Contents |
| --- | --- |
| [main.tex](main.tex) | Complete manuscript with bibliography and appendix |
| [verify.py](verify.py) | Exact finite checks |
| [CITATION.cff](CITATION.cff) | Citation and contact information for the software |
| [.zenodo.json](.zenodo.json) | Preprint metadata |
| [README.md](README.md) | Results and verification instructions |
| [LICENSE](LICENSE) | MIT License for the verification code |

## Licenses

The manuscript is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The verification code is licensed under the [MIT License](LICENSE).
