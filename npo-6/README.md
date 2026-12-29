# NPO(6) = 22 by an exhaustive extension search

Every simple graph on 22 vertices has at least six nonpositive adjacency eigenvalues, counted with multiplicity. The 21-vertex graph $W(6)$ has exactly five. Equivalently, $f(5)=21$.

Zachary B. Charles, Miriam Farber, Charles R. Johnson and Lee Kennedy-Shaffer constructed $W(6)$ and suggested this exact threshold in [*Nonpositive eigenvalues of the adjacency matrix and lower bounds for Laplacian eigenvalues*](https://doi.org/10.1016/j.disc.2013.03.010) (2013). See [Theorems 5.1–5.2 and Section 5.1 of the preprint](https://arxiv.org/pdf/1108.4810v3#page=17). The calculation here supplies the upper bound.

Read the [standalone proof](proof.pdf) or its [LaTeX source](proof.tex) for the reductions and elimination formulas. The final paragraph also gives a short proof of $f(5)\le31$ using only $\mathop{\mathrm{NPO}}(5)=16$. Appendix A of the [combined paper](../npo-7/verification/adjacency-rank.pdf) ([source](../npo-7/verification/adjacency-rank.tex)) includes the same order-22 calculation.

[Dylan Ireland](https://hexagonmath.org/2612.07599v1) also obtained the threshold and classified the 28 extremal graphs of order 21. See the [comparison of the two methods](../README.md#comparison-with-dylan-irelands-work) and the [separate check of all 28 graphs](extremal/README.md).

## Reproduce the calculation

From the repository root, use a C++17 compiler supporting the GNU integer overflow and bit-counting builtins. The program uses one thread, takes no input files and requires no external graph or linear algebra libraries.

On Linux or macOS with GNU C++, run

~~~sh
g++ -std=c++17 -O3 npo-6/verify.cpp -o verify-6
./verify-6
~~~

On Windows with GNU C++ in PowerShell, run

~~~powershell
g++ -std=c++17 -O3 npo-6/verify.cpp -o verify-6.exe
.\verify-6.exe
~~~

[verify.cpp](verify.cpp) generates both graph lists, searches for extensions and checks the lower bound. Compare the output with [verification.txt](verification.txt). A successful run exits with status 0 and ends with

~~~text
W(6): 16 positive, 5 negative, 0 zero.
Verified: NPO(6) = 22 and f(5) = 21.
~~~

A full run with 64-bit GCC 10.3.0 on Windows took about 3 minutes 21 seconds, excluding compilation. Its output matched all 50 lines of the transcript after normalizing line endings. To verify the exclusion, rerun the program. The program stops with status 1 if any required arithmetic check fails or if a candidate survives the necessary conditions. A survivor would require further examination.

## The graph of order 21

Use six points and their 15 unordered pairs. The points form a clique, two pairs are adjacent when disjoint, and a point is adjacent to the pairs containing it. Let $R$ be the point-by-pair incidence matrix and $J$ the all-ones matrix of the indicated size. The adjacency matrix is

$$
\begin{pmatrix}
J-I & R\\
R^\top & J+I-R^\top R
\end{pmatrix}.
$$

The point block has one positive and five negative eigenvalues. Its inverse is $J/5-I$, so the Schur complement is $I+J/5$, which is positive definite. This gives 16 positive and five negative eigenvalues. The function `lower_bound` constructs the graph and verifies its inertia directly.

## Why two searches suffice at order 22

Write $\nu(G)$ for the number of negative and zero adjacency eigenvalues, called `q` in the code. Suppose a graph $G$ on 22 vertices has $\nu(G)\le5$. Interlacing gives the same inequality for every induced subgraph.

The verifier generates two lists up to isomorphism. The ordinary list contains the graphs $B$ with $\nu(B)\le4$. The cone list contains the graphs $X$ with $\nu(K_1\vee X)\le5$, where the join adds a universal vertex. The size of $X$ excludes that vertex. Both lists start at the empty graph. To see why the extensions cover every child, delete a minimum-degree vertex of the child. If the parent has minimum degree $a$, the deleted vertex had degree at most $a+1$, with equality possible only when it was adjacent to every parent vertex of degree $a$. The program tries all such neighborhoods and checks an explicit isomorphism before removing a duplicate.

The ordinary list ends with two graphs on 15 vertices and none on 16. This recovers [Theorem 4.7 of Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=16) within the calculation. See also the [fourth-moment proof](../npo-5/).

Two pair tests use the bound of 15 vertices.

* For nonadjacent $u,v$, retain both and all other vertices adjacent to both or to neither. Their rows now agree. Deleting $u$ splits off a zero eigenvalue by congruence, so at most 15 vertices remain.
* For adjacent $u,v$, retain both and every other vertex adjacent to exactly one of them. Eliminate the edge block and negate the coordinates of one exclusive neighbor set. This gives the adjacency matrix of a graph with $\nu\le4$. Counting its vertices gives $d(u)+d(v)-2|N(u)\cap N(v)|\le17$.

### Minimum degree at most 10

Choose a vertex $v$ of minimum degree $d$, let $C=N(v)$, and let $B$ be the graph on its $h=21-d$ nonneighbors. Since $v$ is isolated on $B\cup\{v\}$, $B$ belongs to the ordinary list. Thus $11\le h\le15$. A vertex of degree $k$ in $B$ needs at least $d-k$ neighbors in $C$ and the nonadjacent pair test with $v$ permits at most $15-h+k$. If $k=3$ these bounds agree, and the test produces an order-15 graph in which $v$ has degree $d-3$. The only degrees observed at order 15 are 5, 6 and 8.

For each remaining $B$ the program verifies that $A_B$ is invertible and $\nu(B)=4$. Let $Y$ record edges from $B$ to $C$, one column per vertex of $C$. Eliminating $A_B$ leaves

$$
\begin{pmatrix}
0 & \mathbf 1^\top\\
\mathbf 1 & T
\end{pmatrix},
\qquad T=A_{G[C]}-Y^\top A_B^{-1}Y.
$$

Here $T$ must be positive definite on $\mathbf 1^\perp$. Otherwise a nonzero vector in that subspace with nonpositive quadratic form, together with the coordinate of $v$, spans a two-dimensional nonpositive subspace. The search adds columns and their incident edge choices, checking the degree bounds and positive pivots in the basis $e_i-e_0$ of $\mathbf 1^\perp$. No branch reaches depth $d$.

| $h$ | $d$ | Ordinary graphs | Bases tested | Full extensions |
|---:|---:|---:|---:|---:|
| 11 | 10 | 10,810 | 1,065 | 0 |
| 12 | 9 | 4,473 | 3,962 | 0 |
| 13 | 8 | 993 | 993 | 0 |
| 14 | 7 | 110 | 110 | 0 |
| 15 | 6 | 2 | 2 | 0 |

### Minimum degree at least 11

Choose a vertex $v$ of **maximum** degree $m$. Its neighborhood $X$ belongs to the cone list, which is empty at size 17. Apply the adjacent pair test to every edge from $v$ into $X$. Each $i\in X$ must satisfy $m+11-2d_X(i)\le17$.

For every eligible cone the program verifies that its adjacency matrix $A$ is invertible with five negative eigenvalues. The remaining Schur complement must be positive definite. Each vertex outside the cone gives a binary column $u$ on $X$ with a zero appended at $v$. Two columns cannot coincide because the difference of their coordinate vectors would have nonpositive quadratic form. The diagonal and two-by-two principal minors require

$$
a_u=-u^\top A^{-1}u>0,
\qquad (\varepsilon-u^\top A^{-1}z)^2<a_u a_z,
$$

where $\varepsilon$ records the edge between the vertices giving columns $u,z$. Join columns when some edge choice works. A completion would yield a clique of size $21-m$ whose possible and forced edges allow every vertex to have degree in $[11,m]$. The clique search finds none.

| $m$ | Cone bases | Eligible cones | Survivors |
|---:|---:|---:|---:|
| 11 | 71,328 | 18,059 | 0 |
| 12 | 32,195 | 10,739 | 0 |
| 13 | 8,703 | 694 | 0 |
| 14 | 1,424 | 189 | 0 |
| 15 | 114 | 2 | 0 |
| 16 | 2 | 0 | 0 |

Both searches use fraction-free integer elimination with exact division checks and bounds on intermediate values. The program also multiplies each scaled inverse by its original matrix to verify the result. The exclusion depends on the coverage of the two lists and the validity of the pruning tests, as detailed in [Sections 2–4 of the proof](proof.pdf).
