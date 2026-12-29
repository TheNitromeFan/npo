# Six formulations of the same extremum

The [two-page note](inertia-identities.pdf) ([source](inertia-identities.tex), [BibTeX](inertia-identities.bib)) gives page and theorem references on page 1 and a joint proof on page 2.

Write $p,q,z$ for positive, negative and zero adjacency eigenvalue counts. Let $t\ge1$. The identity is

$$
A_t=n^+(t)=P(t)=f(t)-t=M(t)-t=\mathop{\mathrm{NPO}}(t+1)-t-1.
$$

| Symbol | Extremum in the cited source | Source |
| --- | --- | --- |
| $A_t$ | Supremum of $p$ over connected canonical graphs with $q=t$ | [Torgašev, pp. 25–27](https://emis.de/ft/23770) |
| $n^+(t)$ | Maximum $p$ over reduced graphs with $q=t$, allowing disconnected graphs | [Akbari, Elphick, Kumar, Pragada and Tang, §2](https://arxiv.org/pdf/2508.01163v3#page=3) |
| $P(t)$ | Maximum $p$ with $q\le t$ | [Elphick, Kumar, Pragada and Jung Spier, §2](https://arxiv.org/pdf/2609.06319v1#page=4) |
| $f(t)$ | Maximum adjacency rank with $q=t$ | [Akbari, Cameron and Khosrovshahi, Remark 2 after Theorem 12](https://webspace.maths.qmul.ac.uk/l.h.soicher/designtheory.org/library/preprints/ranks.pdf#page=15) |
| $M(t)$ | Maximum order with $q+z\le t$ | [Elphick, Kumar, Pragada and Jung Spier, §2](https://arxiv.org/pdf/2609.06319v1#page=4) |
| $\mathop{\mathrm{NPO}}(k)$ | Least order forcing $q+z\ge k$ in every graph | [Charles, Farber, Johnson and Kennedy-Shaffer, §3 and Corollary 4.2](https://arxiv.org/pdf/1108.4810v3#page=4) |

## Which equalities are explicit?

[Elphick, Kumar, Pragada and Jung Spier, Lemma 2.3](https://arxiv.org/pdf/2609.06319v1#page=3) yields a nonsingular induced subgraph preserving both nonzero indices. Their unnumbered argument just before §3 proves $M(t)=P(t)+t$. [Acevedo, Blekherman, Debus, Lee and Riener, Proposition 5.3](https://arxiv.org/pdf/2612.26932v1#page=36) explicitly proves $f(t)=\mathop{\mathrm{NPO}}(t+1)-1$. The threshold definition and interlacing give $M(t)=\mathop{\mathrm{NPO}}(t+1)-1$.

The remaining identifications use the following reductions.

1. If $q<t$, add $t-q$ disjoint edges. Each adds one eigenvalue of each sign. Thus maximizing $p$ under $q\le t$ gives the same answer as fixing $q=t$. At equality the rank is $p+t$.
2. Discard isolates. Join two nontrivial components by choosing one vertex in each and adding a vertex adjacent to the union of their open neighborhoods. Its row is the sum of the two chosen rows. Subtracting those rows and the corresponding columns splits off one zero. Iterate to obtain a connected graph. See [Duan, Q. Huang and X. Huang, Lemma 3.4 and Remark 3.5](https://doi.org/10.26493/1855-3974.1516.58f) and [Duan, Q. Huang, X. Huang, Stanić and Wang, Lemma 2.5](https://arxiv.org/abs/1805.09151v3).
3. Collapse equal open neighborhoods. Each deletion removes one zero and preserves the other indices. This gives the connected canonical representative needed for $A_t$. The reduced-graph maximum lies between the connected and unrestricted maxima.

In particular $n^+(5)=16$ and $n^+(6)=22$ follow from the two computer-assisted thresholds. The maximum **order** of a reduced graph with $q=t$, often denoted $n(t)$, is a different problem.

## Locally positive semidefinite matrices

[Theorem 5.8 of Acevedo, Blekherman, Debus, Lee and Riener](https://arxiv.org/pdf/2612.26932v1#page=37) together with their Proposition 5.3 gives one further interpretation. The maximum rank of a locally singular, 2-locally positive semidefinite matrix of arbitrary order with at most $t+1$ positive eigenvalues is $\mathop{\mathrm{NPO}}(t+1)$.
