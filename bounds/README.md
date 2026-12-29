# Finite and asymptotic bounds for the NPO function

Write $g_k=\mathop{\mathrm{NPO}}(k)$ and $T_k=\binom{k+1}{2}$. Interlacing gives a convenient interpretation of the threshold. The largest order of a graph with at most $k-1$ nonpositive eigenvalues is $g_k-1$.

| Our estimates | Range | Proof |
| --- | --- | --- |
| $g_k\ge T_k+1+\lfloor(k-5)/3\rfloor$ | $k\ge5$ | [Marked triples, Theorem 1](../npo-8/proof.pdf) |
| $g_k\ge2+\lfloor 2k^{7/3}/53\rfloor$ | $k\ge2$ | [Graph product, §§2–3](finite-bounds.pdf) |
| $g_k+4<128(3/2)^k$ | $k\ge1$ | [Integrated spherical cap bound, §5](finite-bounds.pdf) |
| $g_k+40<10^{522}(4/3)^k$ | $k\ge1$ | [Agreement on cliques, §6](finite-bounds.pdf) |

These estimates are independent of the order-22 and order-29 searches. Take the largest applicable lower bound and the smallest applicable upper bound. The smaller exponential base eventually wins, but the prefactor matters for individual indices.

## The eighth threshold and the triangular formula

[Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=17) proved $g_k\ge T_k+1$ for $k\ge5$. The values $g_5=16$, $g_6=22$ and $g_7=29$ attain this bound. The [37-vertex graph](../npo-8/README.md) disproves our former conjecture $g_8=37$. The [structural note, §5](../notes/nonpositive-thresholds.pdf) ([source](../notes/nonpositive-thresholds.tex)) gives the upper estimates

$$
38\le g_8\le63,\qquad
g_7\le29\ \Longrightarrow\ 38\le g_8\le46.
$$

The interval on the right uses the [computer-assisted order-29 result](../npo-7/README.md). The conjecture $g_8=38$ is unresolved. For graphs with at most seven nonpositive eigenvalues, §4 of the structural note gives a sharp order bound of 36 in the presence of an induced $KG(8,2)$ and classifies its 15 equality cases. The [restricted order-38 search](../npo-8/kneser/README.md) gives the sharp bound 37 when 24 vertices from that Kneser graph remain as an induced subgraph.

## Asymptotic lower bound from graph products

[Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/abs/2609.06319v1) obtained order $\Omega(t^{7/3})$ along an unbounded sequence of negative indices $t$ using nonsingular graphs. Our [finite bounds paper](finite-bounds.pdf) ([LaTeX](finite-bounds.tex)) uses products of augmented Kneser graphs. The argument gives the explicit power bound above **at every index** $k\ge2$.

The symmetric choice in §3.1 uses two Kneser graphs on the pairs of $m$ points and two coordinates of size $z$. For $z\ge m\ge8$ it gives order $V_m(z)$ with at most $L_m(z)$ nonpositive eigenvalues, where

$$
V_m(z)=\binom{m}{2}^{2}z^2,\qquad
L_m(z)=(z-1)^2+2(m-1)(z-1)+(m-3)m^2.
$$

Set $m=\lfloor(4k/7)^{1/3}\rfloor$ and $z=\lfloor\sqrt{k-m^3+4m^2-2m}\rfloor-m+2$. Eventually $z\ge m\ge8$. Completing the square gives $L_m(z)\le k-1$, and $z/\sqrt{k}\to\sqrt{3/7}$. Consequently

$$
\liminf_{k\to\infty}\frac{g_k}{k^{7/3}}
\ge\frac{3}{28}\left(\frac47\right)^{4/3}.
$$

This constant comes from maximizing $x^{4/3}(1-x)/4$ for the limiting ratio $x=m^3/k$. It concerns this choice of product parameters.

Two finite results illustrate the role of unequal factors. At $k=2138$ a product of order 2,287,500 gives $g_{2138}\ge2{,}287{,}501$, exceeding the marked-triple bound of 2,287,303. For $k\ge2201$ the products beat the original triangular bound. The [682-row certificate](finite-bounds.csv) covers 2,201 through 159,482 and the proof covers the tail analytically. The marked triples already beat the triangular bound for every $k\ge8$.

## Asymptotic upper bounds from signed matrices

Our [fourth-moment proof, §6](../notes/nonpositive-thresholds.pdf) represents a graph with adjacency matrix $A$ by adjoining an all-positive row and column to $J-2A$. The signed matrix has at most $k$ positive eigenvalues at order $g_k$. Bounds on its fourth moment give a recurrence for successive thresholds. With $\gamma=2\sqrt{3}-3$ and $\alpha=\gamma((2/3)^{3/2}-1/2)$, this yields

$$
g_k=O\left(2^k k^{-\alpha}\exp(-2\sqrt{\gamma k})\right).
$$

The [finite bounds paper, §§5–6](finite-bounds.pdf) improves the exponential base. Section 5 integrates a bound on the projections of signed rows onto a common direction. Section 6 uses agreement of several rows on a set with constant off-diagonal sign. This gives, for every $k\ge1$,

$$
g_k+40<\min\left\{10^{10}(1.45)^k,\ 10^{20}(1.4)^k,\ 10^{105}(1.35)^k,\ 10^{522}(4/3)^k\right\}.
$$

In particular, our estimate is $g_k=O((4/3)^k)$. The fourth-moment recurrence remains useful for small indices.

## Comparison with other constructions and bounds

[Lluís Eriksson’s working paper](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/) gives nonsingular graphs of order $m^{10}$. For $m\ge4$ the [independent calculation](check_eriksson_neps.py) gives exactly $q(m)=31m^4-93m^3+107m^2-49m+4$ negatives. Since $q(m)\le31m^4$, taking $m=\lfloor((k-1)/31)^{1/4}\rfloor$ for $k\ge7937$ gives $g_k\ge m^{10}+1$ and hence

$$
\liminf_{k\to\infty}\frac{g_k}{k^{5/2}}\ge31^{-5/2}.
$$

[Dylan Ireland](https://hexagonmath.org/2612.07602) reports the subexponential upper bound $g_k\le2^{O(\sqrt{k}\log k)}$. His order maximum at $q=k-1$ equals $g_k-1$. Both asymptotic rates improve on the corresponding rates in our product and spherical cap estimates. See the [literature guide](../REFERENCES.md) for the sources and scope of the independent checks.

## Reproduce the numbers

Run with Python 3.10 or later, assertions enabled, from the repository root.

~~~sh
python -B bounds/verify_finite.py
python -B bounds/npo.py 8 12 2138 2201
python -B bounds/npo.py --use-g7 8 12
python -B bounds/check_eriksson_neps.py
~~~

* [verify_finite.py](verify_finite.py) reads the CSV and the LaTeX source. It checks the arithmetic of the constructions, interval coverage, polynomial signs, small values and eleven sets of upper-bound parameters using integers and rational numbers.
* [npo.py](npo.py) evaluates our certified finite estimates, including marked triples and the symmetric product above. The separate comparisons with Eriksson and Ireland are excluded from its output. By default it omits the graph enumerations, so even at six and seven it gives the analytic intervals. The option `--use-g7` assumes the order-29 exclusion for the corresponding estimates. The search for product parameters is finite and may miss better constructions.
* [check_eriksson_neps.py](check_eriksson_neps.py) is a separate check of the explicit construction in [Lluís Eriksson's working paper, Theorem 1.1 and §3](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/). It checks all 512 tensor eigenspaces and nonsingularity for integers $m\ge2$. At order $m^{10}$ the negative index is 70 for $m=2$, 800 for $m=3$, and $31m^4-93m^3+107m^2-49m+4$ for $m\ge4$. Hence $g_{q+1}\ge m^{10}+1$ at each indicated index $q$. The other claims of the working paper are outside this check.
