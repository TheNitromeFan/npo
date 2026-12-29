"""Check the graph family in Theorem 1.1 of L. Eriksson (9 Dec 2026).
Source of the mask, the block order, and the exponents: section 3 of
https://airr.science/papers/ARR-2026-28S3JEY7CG9T0TQX/ (working paper, v1).

Run with Python 3.10 or later. Only integer arithmetic is used.
This independent calculation verifies the inertia of this particular
construction, not all results of the paper or optimality of the exponent.
"""
from math import comb

MASK = 3638023658398347034516935035794701886932179909888
BLOCKS = (1, 6, 24, 96, 384)  # {0}, {1,2}, {3,4}, {5,6}, {7,8}
ALL = (1 << 9) - 1


def require(condition):
    if not condition:
        raise ArithmeticError("Check failed")


def basis_index(s):
    index = 0
    for block in BLOCKS:
        index = 3 * index + (s & block).bit_count()
    return index


# Represent each polynomial in m by its coefficients of m^0,...,m^10.
def product(s):
    """Product over i in s of (m^a_i - 1), where a_8=2 and all other a_i=1."""
    p = [1] + [0] * 10
    for i in range(9):
        if (s >> i) & 1:
            a = 2 if i == 8 else 1
            p = [(p[j-a] if j >= a else 0) - p[j] for j in range(11)]
    return p


def value(p, m):
    return sum(c * m**j for j, c in enumerate(p))


def translated(p):
    """Coefficients of p(4+x) in increasing powers of x."""
    return [sum(p[i] * comb(i, j) * 4**(i-j) for i in range(j, 11))
            for j in range(11)]


def main():
    basis = [s for s in range(512) if (MASK >> basis_index(s)) & 1]
    require(len(basis) == 289 and 0 not in basis)
    products = [product(s) for s in range(512)]
    neg = [0] * 11
    total = [0] * 11
    small = {2: 0, 3: 0}
    classes = 0
    # In the tensor eigenspace indexed by T, the i-th complete-graph
    # factor uses its -1 eigenspace for i in T and its constant line
    # otherwise. Its dimension is product(T). The adjacency matrix sums
    # tensor products using the clique adjacency in S, identity elsewhere.
    for t, multiplicity in enumerate(products):
        lam = [0] * 11
        for s in basis:
            sign = (-1)**((s & t).bit_count())
            for j, c in enumerate(products[s & (ALL ^ t)]):
                lam[j] += sign * c
        for m in small:
            eig = value(lam, m)
            require(eig != 0)
            if eig < 0:
                small[m] += value(multiplicity, m)
        # A nonzero constant, with all other coefficients of the same
        # weak sign, certifies the strict sign for every real x >= 0.
        coeff = translated(lam)
        require(coeff[0] != 0 and all(c * coeff[0] >= 0 for c in coeff))
        for j, c in enumerate(multiplicity):
            total[j] += c
            if coeff[0] < 0:
                neg[j] += c
        classes += int(coeff[0] < 0)
    require(small == {2: 70, 3: 800})
    require(total == [0]*10 + [1])
    require(neg == [4, -49, 107, -93, 31] + [0]*6)
    require(classes == 66)
    print("Verified all 512 tensor eigenspaces. Order m^10, no zeros for m >= 2.")
    print("Negative inertia: 70 at m=2, 800 at m=3.")
    print("For m >= 4, 66 negative classes have total dimension")
    print("31*m^4 - 93*m^3 + 107*m^2 - 49*m + 4.")


if __name__ == "__main__":
    main()
