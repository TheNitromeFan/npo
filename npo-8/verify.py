"""Build and check the graphs in the note. Only Python's standard library is used."""
import argparse
from itertools import combinations
from math import comb
from pathlib import Path
import check_extensions

DATA = Path(__file__).resolve().parent / "graphs"
SIZES = ((6, 1, 1), (5, 2, 1), (4, 3, 1), (4, 2, 2), (3, 3, 2))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def construct(k, r, sizes=None):
    """Points 0,...,k-1, lexicographic pairs, then r extra vertices."""
    if r < 0 or k < 3 * r + 5:
        raise ValueError("need r >= 0 and k >= 3r+5")
    g = 2 * r + 1
    if sizes is None:
        sizes = [k - g + 1] + [1] * (g - 1)
    if len(sizes) != g or min(sizes) < 1 or sum(sizes) != k:
        raise ValueError("invalid group sizes")
    groups = list(range(g)) + [i for i, t in enumerate(sizes) for _ in range(t - 1)]
    pairs = list(map(frozenset, combinations(range(k), 2)))
    triples = [frozenset([0, 2 * i + 1, 2 * i + 2]) for i in range(r)]
    z = k + len(pairs)
    A = [[0] * (z + r) for _ in range(z + r)]

    def edge(i, j):
        A[i][j] = A[j][i] = 1

    for i, j in combinations(range(k), 2):
        if groups[i] == groups[j]:
            edge(i, j)
    for i, e in enumerate(pairs, k):
        for point in e:
            edge(point, i)
        for j, f in enumerate(pairs[:i - k], k):
            if not (e & f):
                edge(i, j)
    for i, R in enumerate(triples, z):
        for a in R:
            edge(i, a)
        inside = []
        for j, e in enumerate(pairs, k):
            if e <= R:
                inside.append(j)
            if not (e & R):
                edge(i, j)
        for a, b in combinations(inside, 2):
            edge(a, b)
    return A


def characteristic(A):
    """Coefficients of det(xI-A) in descending order by Faddeev-LeVerrier."""
    n = len(A)
    rows = [[j for j, x in enumerate(row) if x] for row in A]
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff = [1]
    for k in range(1, n + 1):
        B = [[sum(B[h][j] for h in row) for j in range(n)] for row in rows]
        c, rem = divmod(-sum(B[i][i] for i in range(n)), k)
        require(rem == 0, "non-integral characteristic coefficient")
        coeff.append(c)
        for i in range(n):
            B[i][i] += c
    require(not any(map(any, B)), "Cayley-Hamilton failure")
    return coeff


def variations(seq):
    signs = [x > 0 for x in seq if x]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def verify_inertia(A, k, r):
    n = len(A)
    m = comb(k, 2)
    d = m - 2 * r
    require(n == k + m + r, "wrong order")
    require(all(len(row) == n for row in A), "not square")
    require(all(A[i][j] in (0, 1) and A[i][j] == A[j][i] and (i != j or A[i][j] == 0)
                for i in range(n) for j in range(n)), "not simple undirected")
    poly = characteristic(A)
    det = (-1)**n * poly[-1]
    pos = variations(poly)
    neg = variations(c * (-1)**i for i, c in enumerate(poly))
    # Descartes gives upper bounds. Their sum is n, and the matrix is
    # real symmetric and nonsingular, so these upper bounds are equalities.
    require(det and det == (-1)**(k-1) * ((d + 1) * (k-3*r-5) + 4), "wrong det")
    require((pos, neg) == (m + r + 1, k - 1), "wrong inertia")
    return poly


def change_apex(A, apex):
    T = [[1] * (len(A) + 1)] + [[1] + [1 - 2 * x for x in row] for row in A]
    keep = [j for j in range(len(T)) if j != apex]
    return [[(1 - T[apex][i] * T[i][j] * T[j][apex]) // 2 for j in keep]
            for i in keep]


def invariant(A):
    degrees = [sum(row) for row in A]
    return tuple(sorted((d, sum(a * t for a, t in zip(row, degrees)))
                        for d, row in zip(degrees, A)))


def graph6(A):
    n = len(A)
    require(n <= 62, "short graph6 records only")
    bits = "".join(str(A[i][j]) for j in range(n) for i in range(j))
    bits += "0" * (-len(bits) % 6)
    return chr(63 + n) + "".join(chr(63 + int(bits[i:i+6], 2))
                                 for i in range(0, len(bits), 6))


def read6(line):
    n = ord(line[0]) - 63
    bits = "".join(format(ord(c) - 63, "06b") for c in line[1:])
    A = [[0] * n for _ in range(n)]
    for j in range(n):
        for i in range(j):
            A[i][j] = A[j][i] = int(bits[j * (j-1) // 2 + i])
    return A


def main(write=False):
    files = {}
    records = []
    invariants = set()
    index = ["line,group_sizes,apex,edges"]
    for sizes, edges, count in zip(SIZES, (297, 293, 291, 290, 289), (10, 18, 19, 16, 16)):
        name = "".join(map(str, sizes))
        A = construct(8, 1, sizes)
        require(A == check_extensions.witness(sizes), "construction mismatch")
        require(sum(map(sum, A)) == 2 * edges, "edge count mismatch")
        files[name + ".txt"] = ["".join(map(str, row)) for row in A]
        before = len(records)
        for apex in range(38):
            B = change_apex(A, apex)
            key = invariant(B)
            if key in invariants:
                continue
            invariants.add(key)
            record = graph6(B)
            require(read6(record) == B, "graph6 conversion failure")
            records.append(record)
            index.append(f"{len(records)},{name},{apex},{sum(map(sum, B)) // 2}")
            poly = verify_inertia(B, 8, 1)
            if apex == 0:
                require(B == A, "wrong base case")
                files[name + ".poly"] = [" ".join(map(str, poly))]
        require(len(records) - before == count, "invariant count mismatch")
        print(name, edges, "edges,", count, "distinct representatives")
    require(len(records) == 79, "wrong number of representatives")
    files["witnesses.g6"] = records
    files["index.csv"] = index
    if write:
        DATA.mkdir(exist_ok=True)
    for name, rows in files.items():
        path = DATA / name
        if write:
            path.write_bytes(("\n".join(rows) + "\n").encode("ascii"))
        require(path.read_text(encoding="ascii").splitlines() == rows, "bad file " + name)
    print("79 pairwise nonisomorphic graphs of order 37, inertia (30,7,0), determinant -4.")
    for k, r in ((5, 0), (6, 0), (7, 0), (8, 0), (9, 1), (10, 1), (11, 2), (12, 2)):
        verify_inertia(construct(k, r), k, r)
        print(f"Checked k={k}, r={r}, order={comb(k+1, 2) + r}.")
    for sizes in SIZES:
        check_extensions.check(sizes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate graph files before checking")
    main(parser.parse_args().write)
