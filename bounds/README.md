# Finite bounds and the eighth threshold

Write $g_k=\mathop{\mathrm{NPO}}(k)$ and $T_k=\binom{k+1}{2}$. The [finite bounds paper](finite-bounds.pdf) ([source](finite-bounds.tex)) gives explicit inequalities for every index. The [structural note](../notes/nonpositive-thresholds.pdf) ([source](../notes/nonpositive-thresholds.tex)) treats the small thresholds and the induced Kneser graph condition.

## The eighth threshold

The conjecture is **$g_8=37$**. The graph $W(8)$ of [Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=17) gives the lower bound. The quartic and logarithmic inequalities in §5 of the structural note give

$$
37\le g_8\le63,\qquad
g_7\le29\ \Longrightarrow\ 37\le g_8\le46.
$$

Section 4 proves a sharper statement for graphs containing an induced $KG(8,2)$. Such a graph with at most seven nonpositive eigenvalues has at most 36 vertices. Equality gives 15 isomorphism classes, indexed by partitions of eight into at most four positive parts. Thus a counterexample on 37 vertices must avoid this induced subgraph.

## How long can the triangular pattern last?

For $k\ge5$ we have $g_k\ge T_k+1$ by Charles, Farber, Johnson and Kennedy-Shaffer. [Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/abs/2609.06319v1) gave a superquadratic construction along an infinite sequence. Sections 2–3 of the finite bounds paper use products with augmented Kneser graphs to give the following finite estimates.

* For every $k\ge2$, $g_k\ge2+\lfloor 2k^{7/3}/53\rfloor$.
* A specific graph of order 2,287,500 with at most 2,137 nonpositive eigenvalues gives $g_{2138}\ge2{,}287{,}501$. Here $T_{2138}+1=2{,}286{,}592$.
* For every $k\ge2201$, $g_k\ge T_k+2$. The [682-row table](finite-bounds.csv) covers 2,201 through 159,482. The proof includes an analytic bound for the remaining indices.

The last two claims use more specific constructions than the uniform power bound. The first failure of the triangular formula for $k\ge5$ is undetermined here.

Sections 4–6 give explicit upper bounds, including $g_k+4<128(3/2)^k$ and $g_k+40<10^{522}(4/3)^k$ for all $k\ge1$. [Dylan Ireland's companion preprint](https://hexagonmath.org/2612.07602) reports a stronger asymptotic upper bound $2^{O(\sqrt{k}\log k)}$. The estimates in this folder retain explicit constants.

## Reproduce the numbers

Run with Python 3.10 or later, assertions enabled, from the repository root.

~~~sh
python -B bounds/verify_finite.py
python -B bounds/npo.py 8 12 2138 2201
python -B bounds/npo.py --use-g7 8 12
python -B bounds/check_eriksson_neps.py
~~~

* [verify_finite.py](verify_finite.py) reads the CSV and the LaTeX source. It checks the arithmetic of the constructions, interval coverage, polynomial signs, small values and eleven sets of upper-bound parameters using integers and rational numbers.
* [npo.py](npo.py) evaluates the bounds in the paper. By default it omits the graph enumerations, so even at six and seven it gives the analytic intervals. The option `--use-g7` assumes the order-29 exclusion for the corresponding estimates. The search for product parameters is finite and may miss better constructions.
* [check_eriksson_neps.py](check_eriksson_neps.py) is a separate check of the explicit construction in [Lluís Eriksson's working paper, Theorem 1.1 and §3](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/). It checks all 512 tensor eigenspaces and nonsingularity for integers $m\ge2$. At order $m^{10}$ the negative index is 70 for $m=2$, 800 for $m=3$, and $31m^4-93m^3+107m^2-49m+4$ for $m\ge4$. Hence $g_{q+1}\ge m^{10}+1$ at each indicated index $q$. The other claims of the working paper are outside this check.
