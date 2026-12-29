# NPO(7) = 29

The [combined manuscript](verification/adjacency-rank.pdf) ([LaTeX](verification/adjacency-rank.tex)) gives a computer-assisted proof that every graph on 29 vertices has at least seven nonpositive adjacency eigenvalues. The rank formulation is $f(6)=28$. The calculation depends on the [order-22 result](../npo-6/README.md).

## The witness at order 28

Use the graph $W(7)$ of [Charles, Farber, Johnson and Kennedy-Shaffer, Theorem 5.1](https://arxiv.org/pdf/1108.4810v3#page=17). Its seven points form a clique. The other vertices are the 21 pairs of points. Two pairs are adjacent if they are disjoint, and a point is adjacent to each pair containing it.

The point block $J_7-I_7$ has one positive and six negative eigenvalues. Taking its Schur complement leaves $I_{21}+J_{21}/3$, which is positive definite. Thus $W(7)$ has inertia $(22,6,0)$. The [integer checker](verification/audit_data.py) also obtains determinant 48.

## Why the search can stop at links of order 18

Assume a graph on 29 vertices has at most six nonpositive eigenvalues. It must be nonsingular with six negative eigenvalues. Otherwise its rank is at least 23 with at most five negatives, contrary to $f(5)=21$. Add one index to form

$$
T=\begin{pmatrix}1&\mathbf 1^\top\\ \mathbf 1&J-2A_G\end{pmatrix}.
$$

Its inertia is $(7,23,0)$ by a Schur complement. A triple is **balanced** when the product of its three signs is positive. Let $t_{ij}$ count such triples containing a given pair. Switching the signs of matching rows and columns preserves triple products. Make row $i$ positive, delete $i$, and read the negative entries as edges. The graph on the $t_{ij}$ nonneighbors of $j$ is the **link** of the pair. It has at most five nonpositive eigenvalues, so $t_{ij}\le21$.

The following steps give the contradiction. Section numbers refer to the combined manuscript.

| Sections | Mathematical reduction | Verification stages |
| --- | --- | --- |
| 2–4 | Restrict both signs of every pair count. In the surviving case $10\le t_{ij}\le18$. | `high`, `inner19`, `inner18`, `generate`, `odd`, `links` |
| 5 | Use a lower bound on $\mathop{\mathrm{tr}}((T^2+T)^2)$ to force a balanced triple with counts $(18,18,18)$ or $(18,18,16)$. | [Rational inequalities](verification/qminus1.py) |
| 6 | Test individual links of order 18 with large absolute determinant for an extension by ten neighbors. | [Six batches](verification/large/) and `large` |
| 7–8 | Apply restrictions on even integral forms and compare the two links through the same triple. The remaining small determinants force a common core of absolute determinant four. | Mathematical argument in the [manuscript](verification/adjacency-rank.pdf) |
| 9 | Generate the permissible common cores and try to extend both links at once. Neither triple type survives. | [Core generation](verification/finalinner/prep.py), [first case](verification/finalinner/arms5.cpp), [second case](verification/finalinner/full6.cpp) |

For the middle three values of the inner minimum $s$, the determinant test has the following sizes. Here $D$ is the absolute adjacency determinant of the link. The separate cases $s=2,6$ are handled in `links`.

| $s$ | $8\le D<16$ | $D\ge16$ | Total |
| ---: | ---: | ---: | ---: |
| 3 | 2,861 | 155 | 3,016 |
| 4 | 12,506 | 1,746 | 14,252 |
| 5 | 1,176 | 570 | 1,746 |
| **Total** | **16,543** | **2,471** | **19,014** |

The other link tests use 3,000 signed classes of order 19, followed by 3,837 and 3 classes of order 18. The two final core lists have 1,403 and 6,766 rows.

## Reproduction

Run these commands from the repository root with Python 3.10 or later. The first only needs the standard library. The second requires a 64-bit GNU C++17 compiler supporting signed 128-bit integers and may take many hours on one CPU.

~~~sh
python -B npo-7/verification/verify.py records examples moment
python -B npo-7/verification/verify.py all
~~~

The [stage guide](verification/README.md) gives individual commands, file formats and implementation differences between the saved runs and the replay. The [driver](verification/verify.py) works in a temporary directory. Its `previous` stage executes the order-22 search.

The [manifest](verification/SHA256SUMS) covers 78 files in this self-contained supplement. Keep Git's file attributes intact. In particular, the archived [order-22 program](verification/previous/verify.cpp) and [transcript](verification/previous/verification.txt) preserve the original line endings. The [root driver](../verify.py) checks that these agree with the standalone copies after newline normalization.

**Verification status.** The record check accounts for all 19,014 input rows in the six recorded batches. Selected replays are preserved for [large links and unbalanced counts](verification/replay-high.log), [determinant generation](verification/replay-generate.log) and [coupled links](verification/replay-coupled.log). These checks leave the exhaustiveness of the search dependent on the mathematical reductions and the enumeration programs. A full rerun from the packaged sources and independent review are still desirable.
