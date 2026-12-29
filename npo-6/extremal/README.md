# Graphs of rank 21 with five negative eigenvalues

Two enumerations give 28 isomorphism classes of graphs on 21 vertices with five nonpositive adjacency eigenvalues. The [local census](../../npo-7/verification/six/verify_links.cpp) generates these graphs as part of the order-29 calculation. Dylan Ireland reports the same count in [Theorem 1.2 and Section 5 of *Every graph on 22 vertices has at least six nonpositive eigenvalues*](https://hexagonmath.org/pdf/2612.07599v1#page=2). We checked the two lists against each other by finding an adjacency-preserving bijection for every pair of corresponding representatives.

**Classification given the census.** Every graph of rank 21 with exactly five negative eigenvalues is obtained from one of these representatives by replacing each vertex by a nonempty independent set and adding any number of isolated vertices. Between two sets put all possible edges if the original vertices were adjacent and no edges otherwise. Conversely, every graph obtained this way has the required rank and inertia.

The classification uses completeness of the 28-class census. The [checker](check.py) verifies the supplied graphs and the binary quadratic forms used below. It cannot rule out missing classes on its own. For coverage, see [Sections 2–3 of the combined manuscript](../../npo-7/verification/adjacency-rank.pdf) or [Sections 3–4 of Ireland's preprint](https://hexagonmath.org/pdf/2612.07599v1#page=5). The [proof of NPO(6) = 22](../) requires neither order-21 list.

## Reproduce from the local census

Start at the repository root with GNU C++17 and Python 3.8 or later. The Python checker uses only the standard library. All steps in this section work offline.

The [high stage](../../npo-7/verification/README.md) normally removes its temporary files. Run its census program directly in a fresh directory to keep the output. On Linux or macOS, use

~~~sh
mkdir census21
cd census21
g++ -std=c++17 -O3 -march=native ../npo-7/verification/six/verify_links.cpp -o verify_links
./verify_links
python ../npo-6/extremal/check.py --ordinary ordinary21.txt
~~~

On Windows with GNU C++ in PowerShell, use

~~~powershell
New-Item -ItemType Directory -Path census21
Set-Location census21
g++ -std=c++17 -O3 -march=native ../npo-7/verification/six/verify_links.cpp -o verify_links.exe
.\verify_links.exe
python ../npo-6/extremal/check.py --ordinary ordinary21.txt
~~~

The census chooses a pair with the largest number of balanced triples in each signed graph and enumerates possible extensions of its link. Reorienting at every possible apex recovers all ordinary graph classes. At order 21, the [reference log](../../npo-7/verification/six/links.log) records 28 reoriented classes. The file **ordinary21.txt** gives one graph per line as 21 decimal adjacency row masks with vertex zero in the least significant bit.

## Optional check with Ireland's list

Download Ireland's [order21.g6](https://raw.githubusercontent.com/dylanireland/graphs-nonpositive-eigenvalues/main/results/order21.g6) and save it outside this repository. The [source listing](https://github.com/dylanireland/graphs-nonpositive-eigenvalues/blob/main/results/order21.g6) identifies the data in the original project. From the repository root, run the checker on Ireland's data alone, or supply both lists to verify all 28 bijections.

~~~sh
python npo-6/extremal/check.py /path/to/order21.g6
python npo-6/extremal/check.py --ordinary census21/ordinary21.txt /path/to/order21.g6
~~~

The script checks the graph6 file's SHA-256 after placing one LF after each of the 28 records, including the last. It expects

~~~text
e74b5bcf39ec66e1ffb7a4786450a21182ca7738a512318494c835081063d498
~~~

## Expected results

For each supplied list the program reports

~~~text
28 distinct walk profiles. Each graph has 16 positive and 5 negative eigenvalues.
22 determinants equal -4 and 6 equal -20.
Checked 58,720,256 binary vectors. All values are nonnegative.
For each graph the zeros are 0 and its 21 adjacency columns.
Completeness of the input list is not tested.
~~~

With both lists, the last line reads

~~~text
Verified 28 adjacency-preserving bijections between the two lists.
~~~

## What is verified

For each adjacency matrix $A$, the multiset of vertex profiles $((A^k)_{ii})_{k=2}^8$ is invariant under relabeling. The 28 multisets are distinct, proving pairwise nonisomorphism. To compare the lists, the checker pairs graphs with matching multisets, then searches for bijections preserving both the profiles and every adjacency entry.

The script computes $\det(xI-A)$ by the Faddeev–LeVerrier recurrence. It checks that the determinant is nonzero and counts 16 sign changes in the sequence of nonzero coefficients. Descartes' rule of signs is exact here since all roots are real and nonzero. It also computes an integer matrix $M$ and checks $AM=|\det A|I$.

Writing $e_i$ for the coordinate vectors, the exhaustive calculation gives

$$
b^\top M b\ge 0\quad\text{for all } b\in\{0,1\}^{21},
\qquad
\{b\in\{0,1\}^{21}: b^\top M b=0\}
=\{0,Ae_1,\ldots,Ae_{21}\}.
$$

The program splits the coordinates into blocks of 10 and 11. For each of the $2^{10}$ choices on the first block, it evaluates the two diagonal terms and the cross term for all $2^{11}$ choices on the second. All arithmetic is integral.

## Proof of the classification

Let $G$ have rank 21 and five negative eigenvalues. A real symmetric matrix of rank 21 has a nonsingular principal submatrix of order 21. Indeed, the sum of the principal minors of that size equals the product of the nonzero eigenvalues. Reorder the adjacency matrix to put such a submatrix $A$ first.

$$
A_G=\begin{pmatrix}A&B\\ B^\top&C\end{pmatrix}.
$$

The Schur complement $C-B^\top A^{-1}B$ vanishes because the first block already has full rank 21. By congruence $A$ has 16 positive and five negative eigenvalues. By completeness of the census, $A$ is one of the 28 verified representatives up to permutation.

For each column $b$ of $B$, the corresponding diagonal entry of $C$ gives $b^\top A^{-1}b=0$. The verified zero set forces $b=0$ or $b=Ae_i$. In the first case the corresponding vertex is isolated since $C=B^\top A^{-1}B$. In the second case its row in $C$ equals $e_i^\top B$, so its entire adjacency row equals the row of vertex $i$. The two vertices have identical open neighborhoods and are called false twins.

Conversely, subtracting a vertex's row and column from those of a false twin splits off a zero by congruence. Isolates also contribute only zeros. Thus all the stated replacements preserve rank and the two nonzero inertia indices.
