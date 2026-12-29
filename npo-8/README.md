# A counterexample at the eighth nonpositive inertia threshold

**The conjecture that $\mathop{\mathrm{NPO}}(8)=37$ is false.** The [37-vertex graph](graphs/422.txt) on page 1 of the [research note](proof.pdf) has 290 edges, adjacency inertia $(30,7,0)$ and determinant $-4$. In particular $\mathop{\mathrm{NPO}}(8)\ge38$ and $f(7)\ge37$.

## Results and scope

* **Theorem 1** gives a construction and a proof by congruence for every $k\ge5$. The proof is independent of all computations in this directory.

$$
\mathop{\mathrm{NPO}}(k)\ge\binom{k+1}{2}+1+\left\lfloor\frac{k-5}{3}\right\rfloor.
$$

* **Section 2** gives five graphs and a change of distinguished vertex that yields at least 79 pairwise nonisomorphic graphs with the stated inertia. The [graph6 file](graphs/witnesses.g6) contains representatives distinguished by an invariant. It is not an exhaustive list.
* **Proposition 2** rules out order 38 with at most seven nonpositive eigenvalues for graphs containing an induced copy of any 24-vertex induced subgraph of the Kneser graph $KG(8,2)$. This is a [computer-assisted proof](kneser/README.md).
* **Proposition 3 and its switching argument** give a hand-checkable extension restriction for all 79 graphs. With at most seven **negative** eigenvalues, every extension adds only isolated vertices or duplicates of vertices with identical open neighborhoods. Every proper extension therefore has at least eight **nonpositive** eigenvalues.

The unrestricted order-38 problem remains open here. Our revised conjecture is **$\mathop{\mathrm{NPO}}(8)=38$**, or equivalently $f(7)=37$. The [original prediction](https://github.com/TheNitromeFan/npo/blob/41755a27dd3f1eab4d19bfe4088f1a0afcb2c3ac/notes/nonpositive-thresholds.pdf) was 37. The [fourth-moment argument, §5](../notes/nonpositive-thresholds.pdf) gives the upper bound 46 using the [order-29 exclusion](../npo-7/README.md). Without that input it gives 63.

## Why the three added edges matter

Start with the eight points and 28 pairs of $W(8)$. Replace the point clique by three disjoint cliques, each containing one of the marks $0,1,2$. Make the three pairs on the marks a triangle. The new vertex sees precisely the three marks and the ten pairs avoiding them. For example, the groups $\{0,3,4,5\}$, $\{1,6\}$ and $\{2,7\}$ give [the 290-edge graph](graphs/422.txt).

If the 28 pairs still induced $KG(8,2)$, the [sharp bound in §4](../notes/nonpositive-thresholds.pdf) would limit the order to 36. Adding the three edges leaves an induced Kneser subgraph on the 25 ordinary pairs. The new bound for any 24 retained pairs is therefore sharp. A hypothetical order-38 counterexample must avoid all these subgraphs, even after changing the distinguished vertex.

For $k$ points, repeat the triangle modification on $r$ triples sharing one point and otherwise disjoint. Use $2r+1$ point cliques, each with exactly one marked point. Theorem 1 applies for $k\ge3r+5$. At $k=8$ a second triple produces inertia $(30,8,0)$, so this particular construction stops at 37 vertices.

## Reproduce the calculations

From this directory run the following with Python 3.9 or later. The scripts use only the standard library.

~~~sh
python -B verify.py
~~~

The [checker](verify.py) compares generated data with the included files, tests each representative by its integer characteristic polynomial, checks additional parameters of Theorem 1 and runs the independent [extension test](check_extensions.py). Compare with [verification.txt](verification.txt). To regenerate the files in the graphs directory, run the checker with the optional flag `--write`. The LaTeX source is [proof.tex](proof.tex).

The separate [Kneser calculation](kneser/README.md) requires a C++17 compiler. Its input is generated internally. Instructions, the coverage argument and the expected output are in that directory. This search is unnecessary for the counterexample or the general construction.

## Reading the data

In each of the five original adjacency matrices the points come first in order 0 through 7. Then come the 28 pairs in lexicographic order, followed by the extra vertex. The marked points are 0, 1 and 2. The remaining points fill the groups in increasing order, starting with the group containing 0. A matrix row is a 37-character string of bits. Polynomial coefficients for $\det(xI-A)$ appear in descending powers of $x$.

| Group sizes | Edges | Matrix | Characteristic polynomial |
|---|---:|---|---|
| 6, 1, 1 | 297 | [611.txt](graphs/611.txt) | [611.poly](graphs/611.poly) |
| 5, 2, 1 | 293 | [521.txt](graphs/521.txt) | [521.poly](graphs/521.poly) |
| 4, 3, 1 | 291 | [431.txt](graphs/431.txt) | [431.poly](graphs/431.poly) |
| 4, 2, 2 | 290 | [422.txt](graphs/422.txt) | [422.poly](graphs/422.poly) |
| 3, 3, 2 | 289 | [332.txt](graphs/332.txt) | [332.poly](graphs/332.poly) |

Each line of [witnesses.g6](graphs/witnesses.g6) is one graph. The [index](graphs/index.csv) records the 1-based line number, group sizes, distinguished index and edge count. In the signed matrix the original distinguished index is 0 and the graph vertices are indexed from 1 through 37. After the specified index is removed, the remaining indices retain their relative order.

## Background

[Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=17) gave the graph $W(k)$ and the triangular lower bound in Theorems 5.1–5.2. The construction here recovers $W(k)$ for $r=0$ and improves that bound for every $k\ge8$. [Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/abs/2609.06319v1) proved a superquadratic lower bound along an unbounded sequence. [Akbari, Cameron and Khosrovshahi](https://webspace.maths.qmul.ac.uk/l.h.soicher/designtheory.org/library/preprints/ranks.pdf#page=15) defined the rank extremum in Remark 2 after Theorem 12. [Acevedo, Blekherman, Debus, Lee and Riener](https://arxiv.org/pdf/2612.26932v1#page=36) proved the rank–threshold identity in Proposition 5.3.

See the [bounds guide](../bounds/README.md) for the general estimates and the [methods guide](../METHODS.md) for how these calculations relate to the earlier thresholds.
