# Asymptotic list bounds for distinguishing and acyclic colorings

Qian Peng and Peiwei Wu · December 9, 2026 · Version 1.0.0

[Manuscript](list_avd_acyclic_colorings.pdf) · [LaTeX source](list_avd_acyclic_colorings.tex) · [Citation metadata](CITATION.cff)

For every fixed positive surplus $E$ and all sufficiently large $D$, lists of size $\lfloor(1+E)D\rfloor$ suffice for the following colorings of finite graphs of maximum degree at most $D$. The degree thresholds are uniform in graph order and in the union of the lists.

| Result | Coloring from the original lists |
| --- | --- |
| Theorem 1 | A proper acyclic edge coloring of every simple graph without isolated edges, with different incident color sets at adjacent vertices. |
| Theorem 2 | A proper total coloring of every simple graph, with different adjacent total color sets, at least three edge colors on every cycle, and at least four colors in total on every cycle. |
| Theorem 3 | A proper edge coloring of every loopless multigraph of fixed maximum multiplicity, excluding bichromatic vertex-simple cycles of length at least four. Adjacent star distinction also holds whenever there is no two-vertex component. |
| Proposition 4 | The acyclic indices of the uniformly multiplied complete graphs on four and five vertices are both $5\mu$. A linear uniform hypergraph can have $(r-1)^d$ distinct alternating traces from one root in two matching colors. |

The proof uses the final-time inclusion bound of CFJM for large stars, a fixed witness edge for small stars, and the periodic structure of a three-colored total cycle. In multigraphs a categorical sample on each endpoint pair and color separates parallel assignments before pruning and inspection. [Peng and Wu, *Joint estimates for conflict-free matchings and asymptotic acyclic colorings*, v1.0.0](https://doi.org/10.5281/zenodo.25003854)

## Finite verification

The standalone verifier uses Python 3.8 or later and the standard library. It checks finite models with exact integer or rational weights. The joint probability estimates for arbitrary graphs and the large-degree existence theorems are analytic. [Verifier](scripts/verify_list_avd_acyclic.py) · [Deterministic results](verification_summary.json)

| Check | Instances |
| --- | --- |
| Parameter inequalities | Four simple-graph rows for both distinguishing theorems and nine bounded-multiplicity rows. Every computed weight-two charge is at most 0.09383008 after rounding upwards. |
| Distinguishing witnesses | 3,200 factorial identities on two stars, all 1,024 simple graphs on five labeled vertices in two orientations, all 64 orientations of $K_4$, and eight frozen middle-edge comparisons. |
| Total coloring | Three-color total words on cycles of lengths 3 through 9, reciprocal overlap on 1,536 branching-tree colorings, and a joint erasure in which the two certificates share a job. |
| Parallel classes | Every pin subset in six exact real and inspection experiments, with equal and unequal class sizes. Rank-four and rank-six alternating petals are enumerated on the doubled $K_6$. |
| Closing bridges and bundles | Ninety comparisons of deterministic traces with cycle enumeration at multiplicities 2, 3 and 5. Successor witnesses are checked on 729 four-vertex multigraphs. |
| Sharp examples | Primal and dual rational LP certificates on $K_4$, exhaustive searches with nine and ten colors on its double, all six near-one-factorizations of $K_5$, and six loose trees of ranks 3 and 4. |

The cutoffs $h,g$ in Table 1 of the paper and in the JSON are sufficient fixed lengths in the proof. The finite degree examples illustrate list rounding and absorption of the explicit polylogarithmic erasures. The subsequent onset of the sampling estimates depends on the calendar.

## Reproduction

From the repository root, the first command regenerates the recorded JSON. The second compares a run under another hash seed byte for byte. The third rebuilds the manuscript with Tectonic 0.17.0.

~~~sh
OMP_NUM_THREADS=1 PYTHONHASHSEED=0 python3 -B scripts/verify_list_avd_acyclic.py
OMP_NUM_THREADS=1 PYTHONHASHSEED=98765 python3 -B scripts/verify_list_avd_acyclic.py --output - | cmp verification_summary.json -
SOURCE_DATE_EPOCH=1796774400 tectonic list_avd_acyclic_colorings.tex
~~~

## Authors and license

Qian Peng is the corresponding author at qianpeng@student.unimelb.edu.au. [Qian Peng's ORCID](https://orcid.org/0009-0009-2486-2485) · [Peiwei Wu's ORCID](https://orcid.org/0009-0008-3096-1669)

The manuscript, figure, documentation and JSON files use CC BY 4.0. The Python verifier uses the MIT License. [License terms](LICENSE)
