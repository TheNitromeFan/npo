"""Check the arithmetic in the fourth-moment proof of NPO(5) = 16.

Run with Python 3.8 or later. All computations use integers or fractions.
The graph-theoretic argument is in README.md and Sections 2–3 of the note.
"""

from fractions import Fraction
from itertools import combinations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inertia(matrix):
    """Return (positive, negative, zero) by exact symmetric elimination."""
    a = [[Fraction(x) for x in row] for row in matrix]
    positive = negative = 0
    while a:
        indices = range(len(a))
        i = next((i for i in indices if a[i][i]), None)
        if i is not None:
            pivot = a[i][i]
            positive += pivot > 0
            negative += pivot < 0
            rest = [j for j in indices if j != i]
            a = [[a[u][v] - a[u][i] * a[i][v] / pivot for v in rest]
                 for u in rest]
            continue

        # With a zero diagonal, any nonzero off-diagonal entry gives
        # a nonsingular pivot [[0, t], [t, 0]] of inertia (1, 1, 0).
        pair = next(((i, j) for i, j in combinations(indices, 2) if a[i][j]), None)
        if pair is None:
            break
        i, j = pair
        t = a[i][j]
        positive += 1
        negative += 1
        rest = [v for v in indices if v not in pair]
        a = [[a[u][v] - (a[u][i]*a[j][v] + a[u][j]*a[i][v]) / t for v in rest]
             for u in rest]
    return positive, negative, len(a)


def witnesses():
    """Yield a name, order, and edge list for the four lower bounds."""
    yield "K2", 2, [(0, 1)]
    yield "C5", 5, [(i, (i + 1) % 5) for i in range(5)]

    # Triangle 0,1,2 and six-cycle 3,...,8. Join each triangle vertex
    # to the corresponding opposite pair of the cycle.
    edges = list(combinations(range(3), 2))
    edges += [(3 + i, 3 + (i + 1) % 6) for i in range(6)]
    edges += [(i % 3, i + 3) for i in range(6)]
    yield "triangle and six-cycle", 9, edges

    # W(5). Points have labels 0,...,4 and pairs have labels 5,...,14.
    pairs = dict(enumerate(combinations(range(5), 2), start=5))
    edges = list(combinations(range(5), 2))
    edges += [(u, i) for i, pair in pairs.items() for u in pair]
    edges += [(i, j) for i, j in combinations(pairs, 2)
              if set(pairs[i]).isdisjoint(pairs[j])]
    yield "W(5)", 15, edges


def check_witnesses():
    bounds = {}
    for k, (name, n, edges) in enumerate(witnesses(), start=2):
        a = [[0]*n for _ in range(n)]
        for i, j in edges:
            require(0 <= i < n and 0 <= j < n and i != j and not a[i][j],
                    f"{name}: invalid or duplicate edge {(i, j)}")
            a[i][j] = a[j][i] = 1
        signature = inertia(a)
        require(signature == (n - k + 1, k - 1, 0), f"{name}: inertia {signature}")
        bounds[k] = n + 1
        print(f"{name}: order {n}, inertia (+, -, 0) = {signature}, NPO({k}) >= {n+1}")
    return bounds


def quartic(r, p, constant, slope, linear, quadratic, penalty):
    """Certify F_r(x) >= -penalty on x >= 0, and return its trace coefficients."""
    a = (r + 1)*(3*r + 1)
    b = 2*r*r*(r + 1)
    # All expressions have degree at most four. Agreement at five distinct
    # integers proves both polynomial identities over the reals.
    for x in range(5):
        f = x*(x + r)**2*(x - 2*r - 2)
        shifted = constant + slope*(x - p) + (x - p)**2*(x*x + linear*x + quadratic)
        require(f == x*x*(x - 1)**2 - a*x*x - b*x == shifted,
                f"F_{r}: polynomial identity failed at {x}")
    require(r > 0 and linear >= 0 and quadratic > 0, f"F_{r}: sign conditions")
    minimum = constant - Fraction(slope*slope, 4*quadratic)
    require(-penalty <= minimum < 0, f"F_{r}: insufficient penalty")
    return a, b, penalty, minimum > -penalty


def main():
    lower = check_witnesses()
    require(lower[2] == 3, "K2 must be the order-two witness")
    # The proof for k=2 is the independent-pair/triangle argument in README.md.
    previous = 3
    certificates = {
        2: quartic(2, 4, -288, -24, 6, 12, 300),
        4: quartic(4, 7, -2541, 22, 12, 55, 2544),
    }
    for k, r, expected in [(3, 2, (297, 252)), (4, 2, (1605, 1540)),
                           (5, 4, (8785, 8704))]:
        # Try a counterexample with exactly lower[k] vertices.
        n = lower[k] + 1  # Order of the sign matrix, including the apex
        lo, hi = n - 1 - previous, previous
        squared = max((n - 2*d - 1)**2 for d in range(lo, hi + 1))
        require(squared == (2*previous + 1 - n)**2, f"k={k}: pair bound")
        upper_q = n*(n - 1)**2 + n*(n - 1)*squared
        a, b, penalty, strict = certificates[r]
        lower_q = a*n*n + b*n - k*penalty
        require((lower_q, upper_q) == expected and lower_q > upper_q,
                f"k={k}: incorrect or inconclusive trace bounds")
        relation = ">" if strict else ">="
        print(f"k={k}: Q1 {relation} {lower_q} and Q1 <= {upper_q}")
        previous = n - 1
    require(previous == 16, "wrong final order")
    print("All checks passed for NPO(5) = 16.")


if __name__ == "__main__":
    main()
