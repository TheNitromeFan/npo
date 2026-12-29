# Sources and attribution

The [BibTeX file](references.bib) includes the works below. Section and theorem numbers follow the linked versions. The [equivalences note](equivalences/inertia-identities.pdf) gives the proof connecting the different graph conventions.

## Definitions and threshold results

| Source | Use here |
| --- | --- |
| A. Torgašev, [*On graphs with a fixed number of negative eigenvalues*](https://doi.org/10.1016/0012-365X(85)90184-0) (1985) and [*On the numbers of positive and negative eigenvalues of a graph*](https://emis.de/ft/23770) (1992) | Fixed negative index and the connected canonical formulation. The 1992 paper gives the twin reduction in Proposition 1, the definition of $A_t$ after Theorem A and the interval theorem on p. 27. |
| S. Akbari, P. J. Cameron and G. B. Khosrovshahi, [*Ranks and signatures of adjacency matrices*](https://webspace.maths.qmul.ac.uk/l.h.soicher/designtheory.org/library/preprints/ranks.pdf#page=15) (2004) | Theorem 12 gives boundedness and Remark 2 defines $f(t)$. See also [Cameron's problem BCC20.8](https://webspace.maths.qmul.ac.uk/p.j.cameron/pjcatbcc.html). |
| Z. B. Charles, M. Farber, C. R. Johnson and L. Kennedy-Shaffer, [*Nonpositive eigenvalues of the adjacency matrix and lower bounds for Laplacian eigenvalues*](https://doi.org/10.1016/j.disc.2013.03.010) (2013) | [Preprint v3](https://arxiv.org/abs/1108.4810v3) defines NPO in §3. Lemma 3.5 gives the Ramsey bound. Corollary 4.2 explains persistence. Section 4, especially Theorem 4.7, gives the first five values. Theorems 5.1–5.2 give $W(k)$ and the triangular lower bound. Section 5.1 suggests 22 for the sixth value. |
| S. Akbari, C. Elphick, H. Kumar, S. Pragada and Q. Tang, [*A new conjecture on the inertia of graphs*](https://arxiv.org/abs/2508.01163v3) (2026) | Section 2 distinguishes $n^+(t)$ from maximum reduced order. Lemma 3.2 treats reduction. For related counterexamples see H. Chen and J. Li, [*Counterexamples to a conjecture on graph inertia*](https://arxiv.org/abs/2605.07196). |
| C. Elphick, H. Kumar, S. Pragada and T. Jung Spier, [*Resolution of a problem of Mohar on non-positive inertia*](https://arxiv.org/abs/2609.06319v1) (2026) | Lemma 2.3 preserves the nonzero inertia indices. The end of §2 proves $M(t)=P(t)+t$. Theorem 1.5 gives superquadratic examples. The product in our finite bounds note draws on the Boolean construction of Theorem 3.2. |
| J. Acevedo, G. Blekherman, S. Debus, S. Lee and C. Riener, [*Eigenvalues of locally positive semidefinite matrices*](https://arxiv.org/pdf/2612.26932v1#page=36) (2026) | Proposition 5.3 proves the rank–threshold identity. Theorem 5.8 gives the locally singular matrix interpretation. The [closing remark](https://arxiv.org/pdf/2612.26932v1#page=38) records $21\le f(5)\le201$ using S. P. Radziszowski's 2026 survey *Small Ramsey Numbers*. |

## Auxiliary results and constructions

* F. Duan, Q. Huang and X. Huang, [*On graphs with exactly two positive eigenvalues*](https://doi.org/10.26493/1855-3974.1516.58f) (2019), Lemma 3.4 and Remark 3.5, and F. Duan, Q. Huang, X. Huang, Z. Stanić and J. Wang, [*A complete characterization of graphs with exactly two positive eigenvalues*](https://arxiv.org/abs/1805.09151v3) (2023), Lemma 2.5. The vertex addition used to join components preserves both nonzero indices.
* D. de Caen, [*An upper bound on the sum of squares of degrees in a graph*](https://doi.org/10.1016/S0012-365X(97)00213-6) (1998). The [structural note](notes/nonpositive-thresholds.pdf) uses this estimate in its small-index bounds.
* X.-J. Zhu, [*Finite quadratic modules and lattices*](https://arxiv.org/abs/2110.06783) (2021), Theorem 5.1. Section 7 of the [order-29 manuscript](npo-7/verification/adjacency-rank.pdf) supplies a proof of the needed form of Milgram's formula and discusses the sign convention.
* L. Eriksson, [*Surpassing the 7/3 Exponent in Mohar's Non-Positive Inertia Problem*](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/) (working paper, v1, 2026). The [separate checker](bounds/check_eriksson_neps.py) covers the explicit graph family of Theorem 1.1 and §3. It uses the author's mask and block parameters.

## Parallel work

Dylan Ireland's two preprints are cited here in their December 2026 versions. Their results are reported by the author. Our comparison covers the order-21 graph lists. We have not independently reproduced Ireland's full searches or verified every theorem in either paper.

1. [*Every graph on 22 vertices has at least six nonpositive eigenvalues*](https://hexagonmath.org/2612.07599v1), [source and programs](https://github.com/dylanireland/graphs-nonpositive-eigenvalues). Theorem 1.2 gives the sixth threshold and 28 extremal classes. Sections 3–4 and Table 2 cover 45,750 nonneighbor graphs of orders 7–15. Section 5 describes the extremal graphs. Theorem 1.3 gives the bounds at seven and addresses a conjecture of C. Elphick and P. Wocjan, [*An inertial lower bound for the chromatic number of a graph*](https://doi.org/10.37236/6404) (2017). Theorem 1.4 gives the sharp Laplacian inequality $\lambda_6\ge d_{22}$ with eigenvalues and degrees in decreasing order.
2. [*Graphs with few negative eigenvalues*](https://hexagonmath.org/2612.07602), [source and programs](https://github.com/dylanireland/positive-eigenvalues-inequality). Theorem 1.1 gives subexponential growth. For positive eigenvalues $\lambda_1\ge\cdots\ge\lambda_p$ in a graph with at least one edge and $q$ negative eigenvalues, Theorem 1.2 gives

$$
\left(\sum_{i=2}^p\lambda_i\right)^2
\le \binom{q+2}{2}\sum_{i=2}^p\lambda_i^2.
$$

Theorem 1.3(b) assumes $M(5)=21$ and gives $M(6)\le49$ and $M(7)\le98$, hence the thresholds 50 and 99 as upper bounds. Ireland's order maximum uses the letter $f$. Our $f$ follows Akbari, Cameron and Khosrovshahi. Their numerical equality is explained in the [source guide](equivalences/README.md).

Ireland's [§1.3](https://hexagonmath.org/pdf/2612.07599v1#page=3) also points to H. Yorke's [manuscript on reduced graphs with four negative eigenvalues](https://github.com/valyuAI/research) and R. Kapoor's [computation for four negative eigenvalues](https://github.com/RajveerKapoor/math/issues/7) as checks of $A_4=11$. The [fourth-moment proof here](npo-5/README.md) is self-contained.

## Related problems

The bibliography also records structural work by [Ma, Yang, Meng and Li](https://combinatorialpress.com/ars-articles/volume-133-ars-articles/the-characterization-of-graphs-by-positive-inertia-index/) and [Ma, Xie and Li](https://sxzz.whu.edu.cn/html/2019/3/20190306.htm), and related work by [Basso](https://doi.org/10.1016/j.laa.2021.02.004) and [Mohammadian](https://doi.org/10.1016/j.laa.2022.01.011). [Charles, Farber, Johnson and Kennedy-Shaffer](https://doi.org/10.1137/130904624) and [Farber and Johnson](https://doi.org/10.1080/03081087.2013.872242) study hollow nonnegative symmetric matrices. These references give context for other extrema and matrix classes. The threshold proofs here concern adjacency matrices of simple graphs.

## Earlier conjecture and subsequent results

Our [original structural note, revision 41755a2](https://github.com/TheNitromeFan/npo/blob/41755a27dd3f1eab4d19bfe4088f1a0afcb2c3ac/notes/nonpositive-thresholds.pdf) proposed the eighth threshold 37. The [counterexample and general construction](npo-8/proof.pdf) disprove that prediction. The earlier sharp result assuming an induced $KG(8,2)$ is unaffected. See [the updated structural note](notes/nonpositive-thresholds.pdf) for this result and the fourth-moment recurrence.

The [bounds guide](bounds/README.md) separates our product and spherical cap estimates from the lower bound obtained using Eriksson’s construction and the subexponential upper bound reported by Ireland. The optimized limiting constant for our symmetric product appears in [§3.1 of the finite bounds paper](bounds/finite-bounds.pdf#page=4).
