"""Evaluate certified NPO bounds, using Python 3.9+ and no third-party packages.

Example: python npo.py 8 12 2138 10000
Pass --use-g7 to assume the external computer-assisted result NPO(7) = 29.
The product search is local. Its output is always a bound, with no optimality claim.
"""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path


def icbrt(n):
    lo, hi = 0, 1 << ((n.bit_length()+2)//3)
    while lo < hi:
        m = (lo+hi+1)//2
        if m**3 <= n:
            lo = m
        else:
            hi = m-1
    return lo


def admissible(m, a, c):
    h, d = comb(m,2), comb(m-2,2)
    if not (m >= 8 and 0 <= a <= m and c >= 2 and (m-4)*c > h):
        return False
    u, x = Fraction(m-2, m-3), Fraction(h,c)
    return a*(u/m+Fraction(1,c)+(m-1-x)**2/(h*(d-x))) < u


def size_and_cost(m, a, n, ap, b, c):
    M, N = comb(m,2)+a, comb(n,2)+ap
    q = (b-1)*(c-1)+(m-1)*(b-1)+(n-1)*(c-1)+m*(N-n)+n*(M-m)
    return M*N*b*c, q


def baseline(k):
    if k <= 4:
        return (0,1,3,6,10)[k]
    # The marked-triple construction of npo-8/proof.tex, Theorem 1.
    return comb(k+1,2)+1+(k-5)//3


@lru_cache(maxsize=1)
def certificate():
    path = Path(__file__).with_name('finite-bounds.csv')
    with path.open(encoding='utf-8-sig', newline='') as f:
        data = csv.reader(f)
        next(data)
        return [tuple(map(int,r)) for r in data]


def lower_bound(k):
    if k <= 4:
        return baseline(k), 'small value'
    construction = 'triangular construction' if k < 8 else 'marked triples'
    best = max((baseline(k),construction),
               (icbrt((8*k**7)//53**3)+2,'power bound'))
    def update(par):
        nonlocal best
        m,a,n,ap,b,c = par
        V,q = size_and_cost(*par)
        if q>=k or V+baseline(k-q) <= best[0]:
            return
        if admissible(m,a,c) and admissible(n,ap,b):
            best = (V+baseline(k-q),
                    f'product (m,a,n,a_prime,b,c) = {par}, V = {V}, q = {q}')
    if k >= 2138:
        update((10,5,11,6,30,25))
    if 2201 <= k <= 159482:
        for m,a,n,ap,b,c,first,last in certificate():
            if first <= k <= last:
                update((m,a,n,ap,b,c))
    # The symmetric choice in Section 3 attains the asymptotic constant.
    m = icbrt(4*k//7)
    if m >= 8:
        z = isqrt(k - m**3 + 4*m*m - 2*m) - m + 2
        if z >= m:
            update((m,0,m,0,z,z))
    # For large k, use a small number of deterministic candidates per core.
    center = icbrt(125*k//216)
    def stars(m):
        if m<=60:
            return range(max(0,m//2-2),m+1)
        return sorted({0,m//2,2*m//3,3*m//4,4*m//5,9*m//10,m-1})
    for m in range(max(8,center-2),center+2):
        for n in range(m,min(m+3,center+3)):
            for a in stars(m):
                M = comb(m,2)+a
                for ap in stars(n):
                    N = comb(n,2)+ap
                    D = k-1-m*(N-n)-n*(M-m)+(m-1)*(n-1)
                    if D <= 0:
                        continue
                    b0 = isqrt(D)-n+2
                    for b in range(max(2,b0-12),b0+13):
                        c = D//(b+n-2)-m+2
                        if c >= 2:
                            update((m,a,n,ap,b,c))
    return best


def quartic_excludes(k,b,N):
    # Only the exact test (6) is used to exclude an order. The two
    # approximate starting parameters below simply guide the search.
    scale = 10**20
    r0 = N*(4641*scale+isqrt((4641**2+6*k*4641*10000)*scale**2))//(30000*k*scale)
    for r in range(max(1,r0-3),r0+3):
        p0 = (2*r+3+isqrt((2*r+3)**2+8*r*(r+1)))//4
        for p in (p0,p0+1):
            C = 3*p*p-4*p-3*r*r-4*r
            if C<=0:
                continue
            deriv = (p+r)*(4*p*p-(4*r+6)*p-2*r*(r+1))
            B4C = deriv**2 - 4*C*p*(p+r)**2*(p-2*r-2)
            lhs = (r+1)*(3*r+1)*N*N+2*r*r*(r+1)*N
            rhs = N*(N-1)*(N-1+(2*b+1-N)**2)
            if B4C>=0 and 4*C*(lhs-rhs)>k*B4C:
                return True
    return False


@lru_cache(maxsize=None)
def small_upper(k,use_g7):
    starts = ((0,1,3,6,10,16,25,29,46,75,123,202,334) if use_g7 else
              (0,1,3,6,10,16,25,40,63,102,166,272,449))
    if k<=12:
        return starts[k]
    b = small_upper(k-1,use_g7)
    lo, hi = b+1, 2*b+1
    # Each decrease in hi has its own certificate. No monotonicity
    # assumption about the choice of r or p is required.
    while lo<hi:
        t = (lo+hi)//2
        if quartic_excludes(k,b,t+1):
            hi = t
        else:
            lo = t+1
    return hi


def upper_bound(k,use_g7=False):
    if k<=12:
        return small_upper(k,use_g7), 'small-index estimates'
    if k>20000:
        return None, f'min(ceil(10^105*(27/20)^{k}), ceil(10^522*(4/3)^{k})) - 41'
    j = min(k,48)
    best = ((small_upper(j,use_g7)+1)*2**(k-j)-1, 'quartic test and pair bound')
    for M,p,q,s in [(128,3,2,4),(1500,149,100,4),(9000,37,25,4),
                    (150000,59,40,4),(10**6,737,500,4),(10**8,7367,5000,4),
                    (10**10,29,20,40),(10**20,7,5,40),(10**105,27,20,40),
                    (10**522,4,3,40)]:
        # g_k + s < M*(p/q)^k
        u = (M*p**k-1)//q**k - s
        if u < best[0]:
            factor = str(M) if M < 10**8 else f'10^{len(str(M))-1}'
            best = u,f'ceil({factor}*({p}/{q})^{k}) - {s+1}'
    return best


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('k',nargs='+',type=int)
    cli.add_argument('--use-g7',action='store_true',help='assume the external result NPO(7)=29')
    args=cli.parse_args()
    if args.use_g7:
        print('CONDITIONAL on the external order-29 computation.')
    for k in args.k:
        if k<1:
            cli.error('the index k must be positive')
        lower,how = lower_bound(k)
        upper,why = upper_bound(k,args.use_g7)
        assert upper is None or lower<=upper
        exact = str(upper) if upper is not None and upper.bit_length() < 300 else why
        print(f'{lower} <= NPO({k}) <= {exact}')
        print(f'  Lower by {how}')
        if exact!=why:
            print(f'  Upper by {why}')
