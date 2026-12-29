"""Check the order-21 extremal graphs from the local census or Ireland's graph6 list."""

import argparse
import hashlib
from collections import Counter
from pathlib import Path

N = 21
SHA256 = "e74b5bcf39ec66e1ffb7a4786450a21182ca7738a512318494c835081063d498"


def read_graph6(path):
    lines = path.read_bytes().splitlines()
    digest = hashlib.sha256(b"\n".join(lines) + b"\n").hexdigest()
    if digest != SHA256 or len(lines) != 28:
        raise ValueError(f"expected Ireland's 28 records, got {len(lines)} (SHA-256 {digest})")
    return [adjacency(line) for line in lines]


def read_ordinary(path):
    lines = path.read_bytes().splitlines()
    if len(lines) != 28:
        raise ValueError(f"expected 28 ordinary graphs, got {len(lines)}")
    result = []
    for index, line in enumerate(lines, start=1):
        rows = [int(s) for s in line.split()]
        if len(rows) != N or any(not 0 <= mask < 1 << N for mask in rows):
            raise ValueError(f"invalid row masks at line {index}")
        a = [[mask >> j & 1 for j in range(N)] for mask in rows]
        if any(a[i][i] or a[i] != list(column) for i, column in enumerate(zip(*a))):
            raise ValueError(f"expected a simple graph at line {index}")
        result.append(a)
    return result


def adjacency(record):
    # A 21-vertex graph has exactly 35 six-bit groups, with no padding.
    if len(record) != 36 or record[0] != 63 + N or any(not 63 <= c <= 126 for c in record):
        raise ValueError("expected a headerless order-21 graph6 record")
    bits = ((c - 63) >> k & 1 for c in record[1:] for k in range(5, -1, -1))
    a = [[0] * N for _ in range(N)]
    for j in range(N):
        for i in range(j):
            a[i][j] = a[j][i] = next(bits)
    return a


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def identity(scale):
    return [[scale if i == j else 0 for j in range(N)] for i in range(N)]


def vertex_profiles(a):
    # Relabelling can only permute this multiset of vertex invariants.
    power = a
    diagonals = []
    for _ in range(2, 9):
        power = multiply(a, power)
        diagonals.append([power[i][i] for i in range(N)])
    return list(zip(*diagonals))


def isomorphic(a, b):
    """Find a bijection preserving adjacency, restricted by vertex profiles."""
    first, second = vertex_profiles(a), vertex_profiles(b)
    options = [[j for j in range(N) if second[j] == x] for x in first]
    order = sorted(range(N), key=lambda i: len(options[i]))
    mapping = {}
    used = set()

    def extend(k):
        if k == N:
            return True
        i = order[k]
        for j in options[i]:
            if j in used or any(a[i][u] != b[j][v] for u, v in mapping.items()):
                continue
            mapping[i] = j
            used.add(j)
            if extend(k + 1):
                return True
            used.remove(j)
            del mapping[i]
        return False

    return extend(0)


def scaled_inverse(a):
    # Faddeev-LeVerrier for det(xI-A) = x^N + c_1 x^(N-1) + ... + c_N.
    b = identity(1)
    coeffs = [1]
    for k in range(1, N + 1):
        product = multiply(a, b)
        c, remainder = divmod(-sum(product[i][i] for i in range(N)), k)
        if remainder:
            raise ArithmeticError("nonintegral characteristic coefficient")
        coeffs.append(c)
        if k < N:
            b = product
            for i in range(N):
                b[i][i] += c

    det = (-1) ** N * coeffs[-1]
    if not det:
        raise ValueError("singular graph")
    # Descartes' rule is exact here since all roots are real and nonzero.
    signs = [x > 0 for x in coeffs if x]
    if sum(x != y for x, y in zip(signs, signs[1:])) != 16:
        raise ValueError("expected 16 positive and five negative eigenvalues")
    # A B_(N-1) = -c_N I. Check the inverse independently by multiplication.
    sign = -1 if coeffs[-1] > 0 else 1
    m = [[sign * x for x in row] for row in b]
    if multiply(a, m) != identity(abs(det)):
        raise ArithmeticError("incorrect scaled inverse")
    return det, m


def subset_sums(weights):
    """Return dot products with all binary vectors in mask order."""
    values = [0]
    for w in weights:
        values += [x + w for x in values]
    return values


def quadratic_values(matrix):
    """Return x^T matrix x for all binary x in mask order."""
    values = [0]
    for i, row in enumerate(matrix):
        cross = subset_sums(2 * x for x in row[:i])
        values += [v + row[i] + w for v, w in zip(values, cross)]
    return values


def check_vectors(a, m):
    # Splitting the mask avoids storing all 2^21 values at once.
    cut = N // 2
    left = quadratic_values([row[:cut] for row in m[:cut]])
    right = quadratic_values([row[cut:] for row in m[cut:]])
    cross = [subset_sums(2 * x for x in row[:cut]) for row in m[cut:]]
    zeros = set()
    for u, left_value in enumerate(left):
        products = subset_sums(row[u] for row in cross)
        for v, right_value in enumerate(right):
            value = left_value + products[v] + right_value
            if value < 0:
                raise ValueError(f"negative value for mask {u | (v << cut)}")
            if value == 0:
                zeros.add(u | (v << cut))

    expected = {0}
    for column in zip(*a):
        expected.add(sum(x << i for i, x in enumerate(column)))
    if len(expected) != N + 1 or zeros != expected:
        raise ValueError("unexpected zero set of the binary quadratic form")


def check(records):
    profiles = {}
    determinants = Counter()
    for index, a in enumerate(records, start=1):
        profile = tuple(sorted(vertex_profiles(a)))
        if profile in profiles:
            raise ValueError(f"record {index} repeats a walk profile")
        profiles[profile] = a
        det, m = scaled_inverse(a)
        determinants[det] += 1
        check_vectors(a, m)
    if determinants != {-4: 22, -20: 6}:
        raise ValueError(f"unexpected determinants: {determinants}")
    print("28 distinct walk profiles. Each graph has 16 positive and 5 negative eigenvalues.")
    print("22 determinants equal -4 and 6 equal -20.")
    print(f"Checked {len(records) * 2**N:,} binary vectors. All values are nonnegative.")
    print("For each graph the zeros are 0 and its 21 adjacency columns.")
    print("Completeness of the input list is not tested.")
    return profiles


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?", help="path to Ireland's results/order21.g6")
    parser.add_argument("--ordinary", type=Path, help="path to ordinary21.txt from verify_links")
    args = parser.parse_args()
    if not (args.file or args.ordinary):
        parser.error("provide --ordinary ordinary21.txt or a graph6 file or both")
    try:
        if args.ordinary:
            print("Checking ordinary adjacency masks")
            local = check(read_ordinary(args.ordinary))
        if args.file:
            print("Checking Ireland's graph6 data")
            external = check(read_graph6(args.file))
        if args.ordinary and args.file:
            if local.keys() != external.keys() or any(
                not isomorphic(local[key], external[key]) for key in local
            ):
                raise ValueError("could not match the two lists up to isomorphism")
            print("Verified 28 adjacency-preserving bijections between the two lists.")
    except (ArithmeticError, OSError, ValueError) as error:
        parser.error(str(error))
