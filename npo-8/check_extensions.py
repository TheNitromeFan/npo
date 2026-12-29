"""Verify the five 37-vertex witnesses, including all binary extensions.

Use Python 3 with the standard library. The first block of the adjacency
matrix has order 12. Its Schur complement is the 25 by 25 identity, so
each of the remaining 25 binary coordinates is minimized separately.
"""
from itertools import combinations


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def witness(sizes):
    """Points 0,...,7, then pairs in lexicographic order, then the extra vertex."""
    marks = {0, 1, 2}
    block = [0, 1, 2] + [k for k, s in enumerate(sizes) for _ in range(s - 1)]
    pairs = list(map(set, combinations(range(8), 2)))
    A = [[0] * 37 for _ in range(37)]

    def edge(i, j):
        A[i][j] = A[j][i] = 1

    for i, j in combinations(range(8), 2):
        if block[i] == block[j]:
            edge(i, j)
    for i in marks:
        edge(i, 36)
    for i, pair in enumerate(pairs, start=8):
        for x in pair:
            edge(i, x)
        if pair.isdisjoint(marks):
            edge(i, 36)
        for j, other in enumerate(pairs[:i - 8], start=8):
            if pair.isdisjoint(other) or pair | other <= marks:
                edge(i, j)
    return A


def exact(num, den):
    q, r = divmod(num, den)
    require(not r, "nonintegral quotient")
    return q


def scaled_inverse(A):
    """Faddeev-LeVerrier followed by the real-rooted sign-variation test."""
    n = len(A)
    rows = [[j for j, x in enumerate(row) if x] for row in A]
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff = [1]
    for k in range(1, n + 1):
        C = [[sum(B[h][j] for h in row) for j in range(n)] for row in rows]
        coeff.append(-exact(sum(C[i][i] for i in range(n)), k))
        for i in range(n):
            C[i][i] += coeff[-1]
        if k == n:
            require(not any(map(any, C)), "Cayley-Hamilton failure")
        else:
            B = C
    signs = [x > 0 for x in coeff if x]
    positive = sum(x != y for x, y in zip(signs, signs[1:]))
    det = (-1) ** n * coeff[-1]
    require((positive, n - positive, det) == (5, 7, -4), "unexpected inertia or determinant")
    # B = -coeff[-1] times the inverse of A.
    return abs(det), [[-x if coeff[-1] > 0 else x for x in row] for row in B]


def check(sizes):
    A = witness(sizes)
    # Place points, marked pairs {0,1}, {0,2}, {1,2}, and the extra vertex first.
    core = list(range(8)) + [8, 9, 15, 36]
    rest = [i for i in range(37) if i not in core]
    C = [[A[i][j] for j in core] for i in core]
    D, M = scaled_inverse(C)  # D = 4, M = D C^{-1}.
    X = [[A[i][j] for j in core] for i in rest]
    L = [[sum(a * b for a, b in zip(r, c)) for r in M] for c in X]
    # With the stated ordering, A = [C, X^T; X, B] and L = X M.
    for i, v in enumerate(rest):
        for j, w in enumerate(rest):
            value = sum(a * b for a, b in zip(L[i], X[j]))
            require(value == D * (A[v][w] - int(i == j)), "wrong Schur complement")

    zeros = 0
    for mask in range(1 << 12):
        support = [j for j in range(12) if mask & (1 << j)]
        z = [sum(row[j] for j in support) for row in L]
        # For fixed u on the core, minimize D^2 (u,v)^T A^{-1} (u,v)
        # over all binary v. Each tie doubles the number of minimizers.
        q = D * sum(M[i][j] for i in support for j in support)
        q += sum(min(t * t, (t - D) ** 2) for t in z)
        require(q >= 0, "negative binary value")
        if q == 0:
            zeros += 1 << sum(2 * t == D for t in z)
    # The 37 distinct nonzero columns of A and zero are known zeros.
    require(zeros == 38, "unexpected number of binary zeros")
    print(sizes, "inertia (30,7,0), determinant -4, 38 zeros, no negative values")


if __name__ == "__main__":
    for sizes in ((6, 1, 1), (5, 2, 1), (4, 3, 1), (4, 2, 2), (3, 3, 2)):
        check(sizes)
