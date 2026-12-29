# NPO(5) = 16 by a fourth-moment argument

Every simple graph on 16 vertices has at least five nonpositive adjacency eigenvalues, counted with multiplicity. A graph on 15 vertices has exactly four. In the rank formulation the same result is $f(4)=15$.

Zachary B. Charles, Miriam Farber, Charles R. Johnson and Lee Kennedy-Shaffer proved this value in [Theorem 4.7](https://arxiv.org/pdf/1108.4810v3#page=16) of [*Nonpositive eigenvalues of the adjacency matrix and lower bounds for Laplacian eigenvalues*](https://doi.org/10.1016/j.disc.2013.03.010) (2013). They used a computational enumeration for the upper bound. The proof here obtains two incompatible bounds on a trace. It requires no graph enumeration.

Read [Sections 2–3 of the research note](../notes/nonpositive-thresholds.pdf) or the [LaTeX source](../notes/nonpositive-thresholds.tex) for the full argument.

## Optional arithmetic check

From the repository root, run

```sh
python npo-5/verify.py
```

[verify.py](verify.py) uses Python 3.8 or later and the standard library. It builds four explicit graphs, computes their inertias by rational symmetric elimination, checks two polynomial identities for each quartic, and reproduces the table below. The final line is **All checks passed for NPO(5) = 16.** The script checks the finite calculations. The general argument about all graphs follows below.

## Why order 16 is impossible with four nonpositive eigenvalues

Write $g_k=\mathop{\mathrm{NPO}}(k)$ and let $\nu(G)$ count negative and zero adjacency eigenvalues. The base cases are $g_1=1$ by zero trace and $g_2=3$ because every three-vertex graph contains an independent pair or is a triangle. Interlacing lets us pass from a threshold to every larger order.

### A bound for each pair of rows

Suppose a graph $G$ on $N-1$ vertices satisfies $\nu(G)\le k-1$. Adjoin one index and form the symmetric sign matrix

$$
T=\begin{pmatrix}
1&\mathbf{1}^{\mathsf T}\\
\mathbf{1}&J-2A_G
\end{pmatrix}.
$$

Here $J$ is the all-ones matrix. The Schur complement of the first entry is $-2A_G$, so $T$ has at most $k$ nonnegative eigenvalues. Changing the signs of any rows and their matching columns preserves inertia and every triple product $T_{ij}T_{j\ell}T_{\ell i}$. Thus we can choose any index $i$ as the first index, make its row positive and recover a graph with the same inertia as $G$.

For distinct $i,j$, let $d_{ij}$ count the third indices giving a negative triple product. Put $b=g_{k-1}$. We claim

$$
N-1-b\le d_{ij}\le b.
$$

* In the graph recovered at $i$, vertex $j$ has $d_{ij}$ neighbors. Its $N-2-d_{ij}$ nonneighbors induce a graph with at most $k-2$ nonpositive eigenvalues, since including $j$ as an isolate adds one. Hence there are at most $b-1$ such nonneighbors.
* Let $U$ be the neighbors of $j$. For the switched matrix, $e_i+e_j$ has quadratic form value four and is orthogonal under that form to every coordinate indexed by $U$. Thus $T[U]$ has at most $k-1$ nonnegative eigenvalues. When $U$ is nonempty, using one of its indices as the first index yields a graph on $d_{ij}-1$ vertices with at most $k-2$ nonpositive eigenvalues. Therefore $d_{ij}\le b$.

Since $T_{ij}(T^2)_{ij}=N-2d_{ij}$, every off-diagonal entry of $T^2-T$ has magnitude at most $2b+1-N$. The diagonal entries equal $N-1$. Summing squares gives

$$
Q_1=\mathop{\mathrm{tr}}((T^2-T)^2)
\le N(N-1)\left(N-1+(2b+1-N)^2\right).
$$

### A lower bound from the spectrum

For $r>0$, the polynomial

$$
F_r(x)=x(x+r)^2(x-2r-2)
=x^2(x-1)^2-(r+1)(3r+1)x^2-2r^2(r+1)x
$$

is nonnegative for $x\le0$. For $x\ge0$, completing squares gives

$$
\begin{aligned}
F_2(x)&=-288-24(x-4)+(x-4)^2(x^2+6x+12)\ge-300,\\
F_4(x)&=-2541+22(x-7)+(x-7)^2(x^2+12x+55)>-2544.
\end{aligned}
$$

Summing over the spectrum uses $\mathop{\mathrm{tr}}T=N$, $\mathop{\mathrm{tr}}T^2=N^2$ and at most $k$ positive eigenvalues. The resulting lower bounds are $21N^2+24N-300k$ for $r=2$ and $65N^2+160N-2544k$ for $r=4$. Each row of the table excludes a counterexample at the given graph order, supplying the next value of $b$ once sharpness is checked.

| $k$ | Graph order $N-1$ | $b$ | $r$ | Lower bound on $Q_1$ | Upper bound on $Q_1$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 3 | 2 | $\ge 297$ | $\le 252$ |
| 4 | 10 | 6 | 2 | $\ge 1605$ | $\le 1540$ |
| 5 | 16 | 10 | 4 | $>8785$ | $\le 8704$ |

## Why 15 vertices suffice for the lower bound

The graph $W(5)$ of [Charles, Farber, Johnson and Kennedy-Shaffer, Theorem 5.1](https://arxiv.org/pdf/1108.4810v3#page=17) has a clique of five points and ten vertices representing pairs of points. Two pairs are adjacent when disjoint, and a point is adjacent to each pair containing it. With $U$ the point–pair incidence matrix, the adjacency matrix is

$$
\begin{pmatrix}J-I&U\\ U^{\mathsf T}&J+I-U^{\mathsf T}U\end{pmatrix}.
$$

The point block has inertia $(1,4,0)$ in the order (positive, negative, zero). Its inverse is $-I+J/4$. Each column of $U$ sums to two, so the Schur complement is $I_{10}$. Thus $W(5)$ has inertia $(11,4,0)$, proving sharpness.

The preceding lower bounds use $K_2$, $C_5$ and a triangle joined to a six-cycle by matching each triangle vertex to a different opposite pair on the cycle. Their inertias are $(1,1,0)$, $(3,2,0)$ and $(6,3,0)$, respectively. Section 3 of the note gives a direct spectral calculation for the nine-vertex witness.
