# How the threshold proofs fit together

Let $\nu(G)=n_-(G)+n_0(G)$ and $g_k=\mathop{\mathrm{NPO}}(k)$. In each case we need a graph on $g_k-1$ vertices with $\nu\le k-1$ and an exclusion at order $g_k$. Cauchy interlacing then covers every larger graph.

## The lower bounds

For $k\ge5$ take the $k$ points and their pairs as in [Charles, Farber, Johnson and Kennedy-Shaffer, Theorems 5.1–5.2](https://arxiv.org/pdf/1108.4810v3#page=17). The points form a clique, pairs are adjacent when disjoint and point–pair adjacency means incidence. The point block has $k-1$ negatives. If $R$ is the incidence matrix then

$$
A_{W(k)}=\begin{pmatrix}J-I&R\\R^\top&J+I-R^\top R\end{pmatrix},
\qquad
A_{W(k)}/(J-I)=I+\left(1-\frac{4}{k-1}\right)J.
$$

The second matrix is positive definite. This gives nonsingular witnesses of orders 15, 21 and 28, respectively, with four, five and six negative eigenvalues. It also explains why the triangular numbers are natural candidates for maximum rank.

## Three ways to use interlacing

**Nonneighbors.** In a graph with $\nu\le t$, a vertex is isolated on the subgraph consisting of itself and its nonneighbors. These nonneighbors therefore induce a graph with $\nu\le t-1$. For $t=5$ there are at most 15 of them.

**An intermediate bound.** The last observation gives maximum degree at most 15 in the complement. Partition that complement into eight parts minimizing the number of internal edges. A vertex with at least two neighbors in its own part would have at most one neighbor in some other part, contradicting minimality after moving it. Thus each part induces a matching and isolates. In the original graph each part is complete multipartite and has at most one positive eigenvalue, so has at most six vertices. This gives the preliminary estimate $f(5)\le48$, suggested by GPT-6.3 Astra during a review of the locally PSD manuscript. The [order-22 note](npo-6/proof.pdf) improves it to 31 by counting symmetric differences of neighborhoods, and the [quartic estimates](notes/nonpositive-thresholds.pdf) give $g_6\le25$ without enumeration.

**Pairs and signs.** Append an all-positive row and column to $J-2A_G$. The resulting sign matrix $T$ is congruent to $[1]\oplus(-2A_G)$. Switching corresponding rows and columns by signs lets any index serve as the all-positive row. This makes the neighbor and nonneighbor bounds available simultaneously at many choices of apex. For the [proof of $g_5=16$](npo-5/README.md), a bound on the entries of $T^2-T$ gives $\mathop{\mathrm{tr}}((T^2-T)^2)\le8704$ at the putative order 16. A spectral quartic gives a strict lower bound of 8785. No list of graphs is required.

## Order 22

The [standalone proof](npo-6/proof.pdf) uses two hereditary families and two extension tests. Let $\delta$ and $\Delta$ denote the minimum and maximum degrees in a putative counterexample.

| Case | Starting subgraph | Necessary condition for an extension |
| --- | --- | --- |
| $\delta\le10$ | Nonneighbors of a minimum-degree vertex, of order $21-\delta$ | A Schur complement must be positive definite on $\mathbf 1^\perp$. |
| $\delta\ge11$ | A maximum-degree vertex and all its neighbors, a cone of order $\Delta+1$ | The remaining Schur complement must be positive definite. Its minors of orders one and two restrict the possible binary columns and edge bits. |

Deleting a minimum-degree vertex gives the rule for generating every member of the two families from smaller ones. Isomorphic copies are removed only after verifying an isomorphism. The first branch adds the missing neighbors one at a time. The second builds a compatibility graph of columns and excludes cliques meeting all degree constraints. See the [case tables](npo-6/README.md) and [source](npo-6/verify.cpp).

## Order 29

The [combined manuscript](npo-7/verification/adjacency-rank.pdf) uses the order-22 exclusion, so the order-29 argument begins with an invertible adjacency matrix. Each pair in the sign matrix defines a graph on the third indices giving a positive triple product. These are the links. Switching permits many equivalent presentations of the same signed class, which reduces the enumeration.

1. Bound both signs of the pair counts by classifying and testing candidate links.
2. Use a fourth-moment argument to force two maximum links sharing a balanced triple.
3. Test extensions of single links with absolute determinant at least eight. An order-18 link here has even diagonal and signature eight. The integral-form analysis and determinant restrictions leave small cases that must be treated together.
4. Compare the two links on their common vertices. The surviving structure forces determinant four and restricts the extensions to two finite calculations. Both give zero surviving extensions.

The [order-29 guide](npo-7/README.md) connects these arguments to individual programs. The [stage guide](npo-7/verification/README.md) describes how to regenerate the graph lists. A hash check detects changed inputs. A replay additionally tests whether the generation and extension programs reproduce the claimed exclusions. Both rely on the correctness of the reductions.

## Order 37 and the restricted order-38 problem

The [eighth-threshold paper](npo-8/proof.pdf) modifies $W(k)$ by marking $r$ triples that share one point and have disjoint remaining points. Each triple receives a new vertex. Making the three pairs within each triple a clique replaces three squares in the adjacency form by one squared sum. Splitting the point clique into $2r+1$ cliques recovers the missing coordinates through their group sums.

In independent coordinates the form has a negative definite block of size $k-1$ and a positive diagonal-block matrix $D$ with a rank-one subtraction. Writing $d=\binom{k}{2}-2r$, the last block is positive definite when

$$
\ell^\top D^{-1}\ell=3r+5-\frac{4}{d+1}<k.
$$

At $k=8$ and $r=1$ this gives inertia $(30,7,0)$ and determinant $-4$. Changing the distinguished vertex preserves inertia. The [79 graphs](npo-8/graphs/witnesses.g6) have distinct multisets of degree and sum of neighbor degrees.

**Extensions of the five original graphs.** Write $A$ for an example. A binary neighborhood $a$ could preserve the nonpositive index on adding one vertex only if $a^\top A^{-1}a<0$. The [appendix](npo-8/proof.pdf#page=5) proves nonnegativity and describes the zeros. The [independent check](npo-8/check_extensions.py) selects a 12-vertex principal block whose Schur complement is $I_{25}$. Thus the other 25 bits can be minimized separately for each of $2^{12}$ assignments. The only zeros are the zero vector and the 37 columns of $A$.

**Extensions of Kneser subgraphs.** The [restricted search](npo-8/kneser/README.md) starts with $KG(8,2)$ and deletes up to four vertices. The 20 deletion orbits all retain seven negative eigenvalues. A completion to order 38 must have a positive definite Schur complement. The search tries admissible binary columns and incident edges, pruning by two-by-two minors and graph coloring. A hypothetical unrestricted example would have to avoid every such induced subgraph under every choice of distinguished vertex.

## Growth of the thresholds

The [bounds guide](bounds/README.md) derives the lower estimate $\Omega(k^{7/3})$ from a product of augmented Kneser graphs. For upper bounds, the fourth-moment argument uses the entries of the squared signed matrix. The [spherical cap arguments](bounds/finite-bounds.pdf) instead bound the projections of its rows, then exploit agreement on a homogeneous subset. These give $O((4/3)^k)$ with explicit constants. The guide also distinguishes these arguments from the stronger asymptotic rates obtained from the work of Eriksson and Ireland.
