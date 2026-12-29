# A conditional upper bound for graphs containing a large Kneser subgraph

**Proposition.** Let $G$ contain an induced subgraph isomorphic to some 24-vertex induced subgraph of $KG(8,2)$. If the adjacency matrix of $G$ has at most seven nonpositive eigenvalues, then $|V(G)|\le 37$.

By interlacing it suffices to exclude order 38, retaining the given 24 vertices. The hypothesis on the induced subgraph is essential to the scope of this calculation. A general upper bound of 37 would require an additional argument.

## Reproduction

Compile [check38.cpp](check38.cpp) with GCC or Clang and run it without arguments. No input files or external libraries are required.

~~~sh
g++ -std=c++17 -O3 -march=native check38.cpp -o check38
./check38
~~~

The reference output is [verification.txt](verification.txt). Each data row gives the number of deleted vertices, their decimal bitmask, the absolute determinant of the remaining adjacency matrix, the count of columns passing the diagonal test, the number of possible first columns up to symmetry after removing restorations, and the numbers of search calls at successive depths starting at zero. A surviving complete selection or a failed check stops execution with nonzero status.

## Coverage of the Kneser subgraphs

The vertices of $KG(8,2)$ are the 28 pairs of points from $\{0,\ldots,7\}$, adjacent exactly when disjoint. The pair $\{i,j\}$ with $i>j$ has bit index $i(i-1)/2+j$. For $k=0,\ldots,4$ in order, the verifier considers each deletion set $D$ of $k$ pairs up to permutations of the eight points. It visits all $k$-subsets, skipping a set only when it has already been marked by applying all $8!$ permutations to an earlier representative. The numbers of sets are $1,28,378,3276,20475$, respectively, in $1,1,2,5,11$ orbits. Any additional isomorphisms between subgraphs can only duplicate work.

Write $A$ for the adjacency matrix after the deletions and $T=dA^{-1}$ with $d=|\det A|$. Initially, for the unsigned point-pair incidence matrix $U$,

$$
A=I+J-U^\top U,\qquad UU^\top=6I+J,\qquad
A^{-1}=I-\tfrac15 U^\top U+\tfrac1{15}J.
$$

The all-ones line, the remaining seven dimensions of the row space of $U$, and the kernel of $U$ give eigenvalues $15,-5,1$ with multiplicities $1,7,20$. Thus $d=15\cdot 5^7$. To delete index $h$, the verifier checks $p=T_{hh}>0$. By the Schur complement of this entry in $A^{-1}$, the new adjacency matrix is nonsingular with the same seven negative eigenvalues. Its absolute determinant is $p$ by the cofactor formula. On the retained indices the scaled inverse becomes

$$
T'_{ij}=\frac{pT_{ij}-T_{ih}T_{hj}}{d}.
$$

The verifier also checks $AT=dI$ after all deletions.

## Exhaustive extension test

There are $10+k$ exterior vertices. Let $X$ record their binary adjacency columns to the retained subgraph and $F$ their own adjacency matrix. Since $A$ already has seven negative eigenvalues, the Schur complement

$$
H=F-X^\top A^{-1}X
$$

must be positive definite. Equal columns $i,j$ are impossible because $e_i-e_j$ would give quadratic value $-2F_{ij}\le0$. The verifier enumerates all binary columns $x$ and retains those with $-x^\top T x>0$. A column that restores the neighborhood of a deleted pair would give an induced Kneser subgraph with $k-1$ deletions, already excluded. These columns are removed.

Sort candidates by scaled diagonal and then by bitmask. The first selected column may be taken to have the smallest bitmask in its orbit under the stabilizer of $D$ in the point permutation group. Indeed, choose the lexicographically least sorted solution among all these relabelings. The diagonal is invariant under relabeling, so decreasing the first mask would decrease that solution.

Initially work with $dH$. The two possible entries between columns $x,y$ are $-x^\top T y$ and $d-x^\top T y$. At every stage, for scaled diagonals $a,b$, retain only entries $g$ with $g^2<ab$, as required by positive definiteness. Options with the same column are incompatible. In the graph joining options when any entry survives, a completion must be a clique. The verifier greedily colors suffixes of the option list by independent sets. A suffix colored with fewer colors than the number of vertices still needed can be skipped.

For each possible first option of a completion, pivot on its scaled diagonal $p>0$. Each later option is split according to every surviving entry against the pivot. For pivot entries $u,v$ of two such options the new diagonal and mutual entry are

$$
a'=\frac{pa-u^2}{d},\qquad g'=\frac{pg-uv}{d}.
$$

These are precisely the entries after taking the Schur complement and changing the scale to $p$, the absolute determinant of the enlarged adjacency matrix. The same tests now apply recursively. Each valid completion follows a branch by selecting its earliest remaining option and its actual incident edges. The search exhausts all branches without a full selection.

## Integer checks

The verifier reserves $2^{30}$ for an unavailable entry. It checks $28^2\max_{i,j}|T_{ij}|+d<2^{30}$ before enumerating columns. This bounds all initial forms, their partial sums and the possible added edge contribution. Every pivot update checks exact divisibility and that the result has absolute value below $2^{30}$. Products and differences of products therefore have absolute value below $2^{61}$ and are evaluated in signed 64-bit arithmetic. The sentinel is skipped before any pivot calculation. Each indexed option list is checked to have fewer than 30,000 elements, so triangular array indices and their intermediate products fit signed 32-bit integers. The checks remain active in optimized builds.
