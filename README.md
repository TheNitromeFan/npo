# Nonpositive eigenvalues of graphs

For a finite simple graph $G$, let $p(G),q(G),z(G)$ count the positive, negative and zero eigenvalues of its adjacency matrix, with multiplicity. The **nonpositive inertia threshold** $\mathop{\mathrm{NPO}}(k)$ is the least order at which every graph has $q+z\ge k$. Interlacing extends this property to all larger orders.

We give computer-assisted proofs of **$\mathop{\mathrm{NPO}}(6)=22$** and **$\mathop{\mathrm{NPO}}(7)=29$**. At eight, a graph with 37 vertices and only seven nonpositive eigenvalues disproves our earlier conjecture. **The eighth threshold is at least 38.** Its exact value remains open here.

| Threshold | Maximum rank | Example and inertia $(p,q,z)$ | Proof and computation |
| --- | --- | --- | --- |
| $\mathop{\mathrm{NPO}}(6)=22$ | $f(5)=21$ | $W(6)$ on 21 vertices, $(16,5,0)$ | [Proof](npo-6/proof.pdf) · [LaTeX](npo-6/proof.tex) · [Verification](npo-6/README.md) · [Transcript](npo-6/verification.txt) |
| $\mathop{\mathrm{NPO}}(7)=29$ | $f(6)=28$ | $W(7)$ on 28 vertices, $(22,6,0)$ | [Proof](npo-7/verification/adjacency-rank.pdf) · [LaTeX](npo-7/verification/adjacency-rank.tex) · [Verification](npo-7/README.md) · [Stage guide](npo-7/verification/README.md) |
| $38\le\mathop{\mathrm{NPO}}(8)\le46$ | $37\le f(7)\le45$ | [37 vertices](npo-8/graphs/422.txt), $(30,7,0)$ | [Proof](npo-8/proof.pdf) · [LaTeX](npo-8/proof.tex) · [Verification](npo-8/README.md) · [79 graphs](npo-8/graphs/witnesses.g6) |

The lower bound 38 has a direct proof. The upper bound 46 uses the order-29 exclusion. Without that computation, the [fourth-moment argument, §5](notes/nonpositive-thresholds.pdf) gives 63. The manuscripts and programs are research drafts open to independent verification.

[Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=17) constructed $W(k)$ and proved $\mathop{\mathrm{NPO}}(k)\ge\binom{k+1}{2}+1$ for $k\ge5$ in Theorems 5.1–5.2. They suggested 22 as the sixth threshold in §5.1. [Dylan Ireland](https://hexagonmath.org/2612.07599v1) also reports the order-22 result. A [comparison of the searches](#comparison-with-dylan-irelands-work) appears below.

## The eighth threshold

Start with the eight points and 28 pairs of $W(8)$. Mark three points and split the point clique into three cliques, one mark in each. Add a triangle on the three pairs contained in the marked set. A new vertex sees precisely the marks and the pairs disjoint from them. For group sizes $4,2,2$, the graph has 290 edges and determinant $-4$.

* **Examples.** The five possible partitions into group sizes and a change of distinguished vertex yield [at least 79 nonisomorphic graphs](npo-8/graphs/index.csv). All have the same inertia and determinant. The [checker](npo-8/verify.py) uses integer characteristic polynomials.
* **Rigidity.** By the [appendix](npo-8/proof.pdf#page=5), any extension of one of these graphs with at most seven negative eigenvalues adds only isolated vertices or false twins. Every proper extension has at least eight nonpositive eigenvalues.
* **What remains.** With at most seven nonpositive eigenvalues, an induced $KG(8,2)$ forces order at most 36, with [15 equality cases](notes/nonpositive-thresholds.pdf#page=3). Retaining any 24 of its 28 vertices instead gives a [sharp bound of 37](npo-8/kneser/README.md). A general exclusion at order 38 is still needed to prove the revised conjecture $\mathop{\mathrm{NPO}}(8)=38$.

## Finite and asymptotic bounds

Write $g_k=\mathop{\mathrm{NPO}}(k)$ and $T_k=\binom{k+1}{2}$. Repeating the [marked-triple construction](npo-8/proof.pdf#page=2) gives

$$
g_k\ge T_k+1+\left\lfloor\frac{k-5}{3}\right\rfloor\qquad(k\ge5).
$$

Together with the first seven values, this puts the first failure of $g_k=T_k+1$ for $k\ge5$ at **eight**. The inequality is strict at every later index too.

Our [product and spherical cap arguments](bounds/finite-bounds.pdf) give the following estimates without graph enumeration.

$$
2+\left\lfloor\frac{2k^{7/3}}{53}\right\rfloor\le g_k,\qquad
g_k+40<10^{522}\left(\frac43\right)^k
\qquad(k\ge2).
$$

Thus our constructions and upper bounds give $g_k=\Omega(k^{7/3})$ and $g_k=O((4/3)^k)$. The [bounds guide](bounds/README.md) derives the asymptotic constant for the product, describes the fourth-moment recurrence and compares the finite estimates.

**Comparison with other work.** [Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/abs/2609.06319v1) obtained the exponent $7/3$ along an unbounded sequence. [Eriksson’s graph family](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/) implies $g_k=\Omega(k^{5/2})$, and [Ireland](https://hexagonmath.org/2612.07602) reports $g_k\le2^{O(\sqrt{k}\log k)}$. These give stronger asymptotic rates. A polynomial upper bound remains open in these works.

## Equivalent functions

For every integer $t\ge1$,

$$
A_t=n^+(t)=P(t)=f(t)-t=M(t)-t=\mathop{\mathrm{NPO}}(t+1)-t-1.
$$

The first three quantities maximize the positive index under different graph conventions. The function $f(t)$ maximizes adjacency rank with exactly $t$ negatives, and $M(t)$ maximizes order with at most $t$ nonpositive eigenvalues. For example, at $t=6$ the three maxima are 22 positive eigenvalues, rank 28 and order 28. The threshold is one greater than that order.

* [Torgašev](https://emis.de/ft/23770) introduced $A_t$ for connected canonical graphs. [Akbari, Elphick, Kumar, Pragada and Tang](https://arxiv.org/pdf/2508.01163v3#page=3) use $n^+(t)$ for reduced graphs. [Akbari, Cameron and Khosrovshahi](https://webspace.maths.qmul.ac.uk/l.h.soicher/designtheory.org/library/preprints/ranks.pdf#page=15) introduced $f(t)$ in Remark 2 after Theorem 12.
* [Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/pdf/2609.06319v1#page=4) prove $M(t)=P(t)+t$ at the end of §2, using Lemma 2.3. [Acevedo, Blekherman, Debus, Lee and Riener](https://arxiv.org/pdf/2612.26932v1#page=36) prove $f(t)=\mathop{\mathrm{NPO}}(t+1)-1$ in Proposition 5.3. Their Theorem 5.8 gives a further interpretation using locally positive semidefinite matrices.

The [two-page proof](equivalences/inertia-identities.pdf) and [source guide](equivalences/README.md) explain how to pass between connected, reduced and unrestricted graphs, and between exactly and at most $t$ negative eigenvalues.

## How the two exclusions work

**Order 22.** If the minimum degree is at most ten, start with the nonneighbors of a minimum-degree vertex and add its neighbors. If the minimum degree is at least eleven, start with a maximum-degree vertex and its neighbors. In this second case a Schur complement restricts the possible adjacency columns of the remaining vertices. The [verifier](npo-6/verify.cpp) generates both families from the empty graph and excludes every completion.

**Order 29.** The order-22 result reduces the problem to nonsingular graphs. An extra row and column turn the adjacency matrix into a sign matrix. Switching signs lets us study many choices of a distinguished vertex at once. A fourth-moment bound forces two overlapping subgraphs of order 18. The [order-29 calculation](npo-7/README.md) first tests individual subgraphs with large absolute determinant, then handles the small determinants by testing the two subgraphs together. The latter step uses a form of Milgram’s formula discussed by [Zhu](https://arxiv.org/abs/2110.06783).

The [methods guide](METHODS.md) explains the reductions, the intermediate bounds and the role of each computation.

## Comparison with Dylan Ireland's work

Dylan Ireland's two HexagonMath preprints address different parts of the problem.

* [*Every graph on 22 vertices has at least six nonpositive eigenvalues*](https://hexagonmath.org/2612.07599v1), Theorems 1.2–1.4, reports $\mathop{\mathrm{NPO}}(6)=22$, exactly 28 extremal graphs of order 21 up to isomorphism, and $29\le\mathop{\mathrm{NPO}}(7)\le63$. It also gives consequences for a conjecture of [Elphick and Wocjan](https://doi.org/10.37236/6404) and for Laplacian eigenvalues. See the [order-22 programs and graph lists](https://github.com/dylanireland/graphs-nonpositive-eigenvalues).
* [*Graphs with few negative eigenvalues*](https://hexagonmath.org/2612.07602), Theorems 1.1–1.3, reports the bound $\mathop{\mathrm{NPO}}(k)=2^{O(\sqrt{k}\log k)}$ and an inequality for the positive eigenvalues after omitting the largest. Using the order-22 result, Ireland obtains $\mathop{\mathrm{NPO}}(7)\le50$ and $\mathop{\mathrm{NPO}}(8)\le99$. His $f(q)$ is the order maximum $M(q)$ above. See the [paper source and programs](https://github.com/dylanireland/positive-eigenvalues-inequality).

**Comparison of the two proofs.** The order-22 program here runs independently of Ireland's code and data. Both approaches use nonneighbors of a minimum-degree vertex, inertia and Schur complements. [Sections 3–4 and Table 2 of Ireland’s paper](https://hexagonmath.org/pdf/2612.07599v1#page=5) use nonneighbor graphs of orders 7 through 15. Our search uses orders 11 through 15 in that branch and a separate maximum-degree cone search for the remaining cases. The implementations and case splits are distinct. These observations do not establish historical priority or independence of discovery.

**A comparison of all 28 graphs.** The order-29 calculation generates its own list of extremal graphs on 21 vertices. We found an adjacency-preserving bijection for each of the 28 matches with [Ireland's list](https://github.com/dylanireland/graphs-nonpositive-eigenvalues/blob/main/results/order21.g6). A further [check and proof](npo-6/extremal/README.md) show how the census classifies graphs of arbitrary order with rank 21 and five negative eigenvalues. Each comes from one of the 28 graphs by duplicating vertices as false twins and adding isolates.

## Other results

* **The first five thresholds.** In [Section 4 of their paper](https://arxiv.org/pdf/1108.4810v3#page=7), Charles, Farber, Johnson and Kennedy-Shaffer proved the values $1,3,6,10,16$. Our [fourth-moment proof](notes/nonpositive-thresholds.pdf) ([LaTeX](notes/nonpositive-thresholds.tex), [arithmetic check](npo-5/README.md)) recovers these without enumerating graphs.

## Running the verifiers

Run from the repository root with Python 3.10 or later and assertions enabled. The core checks use the standard library and local files. The exclusion searches also require a 64-bit GNU C++17 compiler with signed 128-bit integers. The default compiler is `g++`.

~~~sh
python -B verify.py quick
python -B verify.py six
python -B verify.py eight
python -B verify.py all
~~~

| Command | What it checks |
| --- | --- |
| `quick` | The 79 order-37 examples, binary extensions, arithmetic, the archived file hashes, the stored graph inputs and all 19,014 rows of the six recorded large batches. It skips the exclusion searches. |
| `six` | Rebuilds and runs the order-22 program and compares its output with the complete transcript. Allow several minutes. |
| `eight` | Rechecks the order-37 examples, rebuilds the restricted order-38 search and compares both outputs with their transcripts. |
| `all` | Runs the arithmetic checks, the restricted order-38 calculation and the order-29 supplement including its order-22 search. Allow many hours. |

The [28-graph comparison](npo-6/extremal/README.md) is optional. Only the comparison to Ireland's list requires external data. The order-29 supplement preserves the original [manifest](npo-7/verification/SHA256SUMS) and [selected replay records](npo-7/README.md#reproduction). Its stored records are evidence of the reported searches. Checking them alone cannot establish exhaustiveness.

## Credits and sources

Seokbin Lee posed the questions and supplied the rank–threshold relation from joint work with Jose Acevedo, Grigoriy Blekherman, Sebastian Debus and Cordian Riener. Lee used ChatGPT and Codex to develop the arguments, write and run the verification programs, prepare the research notes and organize this repository. The order-22 and restricted order-38 calculations have been rerun against the saved transcripts. The order-29 proof is presented with its original computations and selected replays for further scrutiny.

The [annotated references](REFERENCES.md) and [BibTeX file](references.bib) give sources for the definitions, constructions, auxiliary results and parallel work. The organization follows the [locally PSD and GTZ repository](https://github.com/TheNitromeFan/locally-psd-gtz).
