# Nonpositive eigenvalues of graphs

For a finite simple graph $G$, let $p(G),q(G),z(G)$ count the positive, negative and zero eigenvalues of its adjacency matrix, with multiplicity. The **nonpositive inertia threshold** $\mathop{\mathrm{NPO}}(k)$ is the least order at which every graph has $q+z\ge k$. Interlacing extends this property to all larger orders.

This repository gives computer-assisted proofs of **$\mathop{\mathrm{NPO}}(6)=22$** and **$\mathop{\mathrm{NPO}}(7)=29$**. Each proof gives a graph just below the threshold and rules out every counterexample at the threshold. The manuscripts and programs are research drafts open to independent verification.

| Threshold | Maximum rank | Sharp example and inertia $(p,q,z)$ | Proof and computation |
| --- | --- | --- | --- |
| $\mathop{\mathrm{NPO}}(6)=22$ | $f(5)=21$ | $W(6)$ on 21 vertices, $(16,5,0)$ | [Proof](npo-6/proof.pdf) · [LaTeX](npo-6/proof.tex) · [Verification](npo-6/README.md) · [Transcript](npo-6/verification.txt) |
| $\mathop{\mathrm{NPO}}(7)=29$ | $f(6)=28$ | $W(7)$ on 28 vertices, $(22,6,0)$ | [Proof](npo-7/verification/adjacency-rank.pdf) · [LaTeX](npo-7/verification/adjacency-rank.tex) · [Verification](npo-7/README.md) · [Stage guide](npo-7/verification/README.md) |

[Charles, Farber, Johnson and Kennedy-Shaffer](https://arxiv.org/pdf/1108.4810v3#page=17) constructed $W(k)$ and proved $\mathop{\mathrm{NPO}}(k)\ge\binom{k+1}{2}+1$ for $k\ge5$ in Theorems 5.1–5.2. They suggested 22 as the sixth threshold in §5.1. [Dylan Ireland](https://hexagonmath.org/2612.07599v1) also reports the order-22 result. A [comparison of the searches](#comparison-with-dylan-irelands-work) appears below.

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
* **The eighth threshold.** We conjecture $\mathop{\mathrm{NPO}}(8)=37$. The [bounds](bounds/README.md), which use [de Caen’s degree inequality](https://doi.org/10.1016/S0012-365X(97)00213-6), give an upper bound of 63 without graph enumeration and 46 using the order-29 result. If an induced $KG(8,2)$ is present, the largest possible order with at most seven nonpositive eigenvalues is 36. There are 15 equality cases up to isomorphism under that hypothesis.
* **Finite bounds.** The [finite bounds paper](bounds/finite-bounds.pdf) ([LaTeX](bounds/finite-bounds.tex), [tables and checker](bounds/README.md)) gives $\mathop{\mathrm{NPO}}(k)\ge2+\lfloor 2k^{7/3}/53\rfloor$ for $k\ge2$. Explicit examples beat the triangular construction at $k=2138$ and every $k\ge2201$. The [literature guide](REFERENCES.md) compares these bounds with the construction of [Elphick, Kumar, Pragada and Jung Spier](https://arxiv.org/abs/2609.06319v1), the graph family of [Eriksson](https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/), and the upper bounds of [Ireland](https://hexagonmath.org/2612.07602).

## Running the verifiers

Run from the repository root with Python 3.10 or later and assertions enabled. The core checks use the standard library and local files. The two searches also require a 64-bit GNU C++17 compiler with signed 128-bit integers. The default compiler is `g++`.

~~~sh
python -B verify.py quick
python -B verify.py six
python -B verify.py all
~~~

| Command | What it checks |
| --- | --- |
| `quick` | Witnesses, arithmetic, the archived file hashes, the stored graph inputs and all 19,014 rows of the six recorded large batches. It skips the exclusion searches. |
| `six` | Rebuilds and runs the order-22 program and compares its output with the complete transcript. Allow several minutes. |
| `all` | Runs the arithmetic checks and regenerates the core searches for both orders, including the order-22 calculation inside the order-29 supplement. Allow many hours. |

The [28-graph comparison](npo-6/extremal/README.md) is optional. Only the comparison to Ireland's list requires external data. The order-29 supplement preserves the original [manifest](npo-7/verification/SHA256SUMS) and [selected replay records](npo-7/README.md#reproduction). Its stored records are evidence of the reported searches. Checking them alone cannot establish exhaustiveness.

## Credits and sources

Seokbin Lee posed the questions and supplied the rank–threshold relation from joint work with Jose Acevedo, Grigoriy Blekherman, Sebastian Debus and Cordian Riener. Lee used ChatGPT and Codex to develop the arguments, write and run the verification programs, prepare the research notes and organize this repository. The order-22 calculation has been rerun against the saved transcript. The order-29 proof is presented with its original computations and selected replays for further scrutiny.

The [annotated references](REFERENCES.md) and [BibTeX file](references.bib) give sources for the definitions, constructions, auxiliary results and parallel work. The organization follows the [locally PSD and GTZ repository](https://github.com/TheNitromeFan/locally-psd-gtz).
