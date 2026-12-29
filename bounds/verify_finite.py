"""Check the integer and rational certificates in Finite bounds for nonpositive adjacency inertia.

Run python verify_finite.py in any directory. Keep the CSV and TeX next to this file.
Only the Python standard library is needed. This checks the arithmetic, not the
general arguments in the paper. All fractions are exact.
"""
from csv import reader
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re
from npo import baseline, lower_bound, upper_bound

if not __debug__:
    raise RuntimeError('Please run without -O so that every check is active.')

here = Path(__file__).resolve().parent
paper = (here / 'finite-bounds.tex').read_text(encoding='utf-8')

# The order-37 witness has a direct proof. Only the improved upper bound
# uses the order-29 exclusion. Check the CLI functions in both modes.
assert [baseline(k) for k in range(1, 13)] == [1,3,6,10,16,22,29,38,47,57,69,81]
assert lower_bound(8)[0] == 38
assert upper_bound(8, False)[0] == 63 and upper_bound(8, True)[0] == 46
assert lower_bound(2138)[0] >= 2287501
print("Marked triples, product and eighth-threshold calculator checks passed.")


def capacity(m, r):
    h, d, u = comb(m, 2), comb(m-2, 2), F(m-2, m-3)
    assert r >= 2 and m >= 8 and r*(m-4) > h and d*r > h
    v = u/m + F(1,r) + (m-1-F(h,r))**2 / (h*(d-F(h,r)))
    return u/v


def product(m, a, n, ap, b, c):
    assert 0 <= a <= m and 0 <= ap <= n
    assert a < capacity(m,c) and ap < capacity(n,b)
    M, N = comb(m,2) + a, comb(n,2) + ap
    q = (b-1)*(c-1) + (m-1)*(b-1) + (n-1)*(c-1) + m*(N-n) + n*(M-m)
    assert q == (b+n-2)*(c+m-2) - (m-1)*(n-1) + m*(N-n) + n*(M-m)
    return M*N*b*c, q


assert capacity(10,25) == F(5240,909) and capacity(11,30) == F(9225,1403)
assert product(10,5,11,6,30,25) == (2287500,2137)
assert 2287500 - comb(2139,2) == 909
examples = [
    (2201, 10,5,12,7,29,23, 2201,2434551),
    (2614, 11,6,12,7,34,24, 2614,3633649),
    (4000, 13,7,13,8,36,37, 3998,9736926),
    (10000, 17,11,18,12,65,52, 9995,81981922),
    (100000, 37,28,38,28,201,179, 99994,18252650435),
    (1000000, 81,64,81,64,605,629, 999999,4154187526723)]
for k,m,a,n,ap,b,c,l,lower in examples:
    V,q = product(m,a,n,ap,b,c)
    r = k-q
    add = comb(r+1,2)+1 if r>=5 else (0,1,3,6,10)[r]
    assert l == q+1 <= k and lower == V + add
    assert q+b+n-2 >= k
print('Witness at k=2138 and all six examples passed.')

with (here / 'finite-bounds.csv').open(newline='', encoding='utf-8-sig') as stream:
    it = reader(stream)
    assert next(it) == 'm a n a_prime b c lower upper'.split()
    t = 2200
    for j,row in enumerate(it,1):
        m,a,n,ap,b,c,l,u = map(int,row)
        V,q = product(m,a,n,ap,b,c)
        assert l == q+1 <= t+1 <= u
        assert 2*V > u*(u+1) and (53*V)**3 > 8*u**7
        t = u
    assert j == 682 and t == 159482 and t >= 54**3
assert 4**3*2200 < 53**3 and 4*54*54**3 > 53*(54**3+1)
print(f'{j} intervals cover every integer from 2201 to {t}.')


def check_differences(m0, h, A, B, bounds):
    def polys(m):
        w = F(12*m+h,10)
        R = w**3 - m**3 + 4*m*m - 2*m
        D = R - (2*m-1)**2
        P = A*m*m*(m-1)**2*(R - (m-1)**2) - B*w**7
        Q = P*P - 4*A*B*m*m*(m-1)**4*w**7
        return D, P, Q
    for i,degree in enumerate((3,7,14)):
        values = [polys(m0+t)[i] for t in range(degree+2)]
        for j in range(degree+1):
            assert values[0] > bounds[i]
            values = [b-a for a,b in zip(values,values[1:])]
        assert values == [0]


for h in (-7,5):
    check_differences(13,h,30,4,(4,37836,4913299181090))
for h in (-2,10):
    check_differences(45,h,53,8,(4,49989,8576400259068))
print('Both power bounds passed the polynomial sign tests.')


def check_log_moment(k, N, b, param, bounds):
    c,A,B,L,p,a,e,u = param
    def P(x):
        return x*x*(x-c)**2 - A*x*x - B*x
    for x in range(5):
        assert 4*x**4-6*c*x**3+2*(c*c-A)*x**2-B*x-L == 4*(x-p)*(x+1)*(x+a)*(x+e)
    h = N-1+int(N%2==0)
    assert h>k*u and p<2**u
    if a!=e:
        assert P(-e) - L*{8:F(9,4),11:F(3)}[e] > P(-1)
    lower = A*N*N + B*N + k*P(p) + (N-k)*P(-1) + F(2,3)*L*(h-k*u)
    upper = N*(N-1)*(N-1+(2*b+1-N)**2)
    if N == 26:
        upper = 26**3+338*64+312*36
    if N == 47:
        assert (45*47-920)**2 > 645*47**2 and 45*47 > 920
        upper -= 460*(144-100)
    assert (lower,upper) == bounds and lower>upper


I = 0,114,800,576,9,4,4,4
II = 1,309,2766,2160,15,F(9,2),8,4
III = 1,563,6834,5720,20,F(13,2),11,5
check_log_moment(6,26,16,I,(53134,50440))
check_log_moment(7,41,25,II,(265384,229600))
check_log_moment(8,64,40,III,(1446504,1419264))
check_log_moment(8,47,29,II,(393402,390540))
for start, rows in [
        (63,[(102,20,28),(166,31,44),(272,47,65),(449,72,99)]),
        (46,[(75,14,21),(123,21,30),(202,36,50),(334,54,75)])]:
    b=start
    for k,(out,r,p) in enumerate(rows,9):
        N=out+1
        C=3*p*p-4*p-3*r*r-4*r
        f=p*(p+r)**2*(p-2*r-2)
        deriv=(p+r)*(4*p*p-(4*r+6)*p-2*r*(r+1))
        assert C>0
        B=-f+F(deriv**2,4*C)
        assert B>=0 and (r+1)*(3*r+1)*N*N+2*r*r*(r+1)*N-k*B > N*(N-1)*(N-1+(2*b+1-N)**2)
        b=out
print('Small-index tests passed. The input g_7 <= 29 for the conditional columns is external.')

def log_lo(x, n):
    z=(x-1)/(x+1)
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))

def log_hi(x):
    z=(x-1)/(x+1)
    return log_lo(x,6)+2*z**13/(13*(1-z*z))

tex=paper.split(r'\label{sec:integrated}')[1].split(r'\label{sec:capramsey}')[0]
rows=re.findall(r"^ (1\.[0-9.]+&\.[\d.&-]+)",tex,re.MULTILINE)
assert len(rows)==7
for i,row in enumerate(rows):
    b,s,C,A,eta,beta,xminus,xplus=map(F,row.split('&'))
    rho=2/b-1
    assert (A>rho and C<2*log_lo(b,5) and beta<=F(1,3)
            and 2*(1-eta-A)>1)
    assert F('.8')*(F('.8')+s)>1 and F('1.28')*(F('1.28')-s)>1
    assert A*F('.8')**2+s*F('.8')<C and A*F('1.28')<s
    for x in [xminus,xplus]:
        h=x*(x+s)
        assert h>1
        diff=(1-eta)*(h-1)-log_hi(h)+beta*(1-1/h)-A*x*x-s*x+C*(x>0)
        deriv=(1-eta-1/h+beta/h**2)*(2*x+s)-2*A*x-s
        assert diff>F('.000005') and abs(deriv)<F('.002')
    p=2*(1-rho)/(F('2.718')*(A-rho)*eta)
    if i<=5:
        assert p<[86000000,860000,142000,8830,1476,124][i]
    else:
        assert p*p*17<(126*8*F('2.718'))**2
    print('Row',i+1,'OK')
assert log_hi(F(5,3))<F(8,15)
assert log_lo(F('1.83'),5)>F(3,5) and F('1.83')**2*17<64
assert log_hi(F('2.718'))<1

tex=paper.split(r'\label{sec:capramsey}')[1]
left=re.findall(r"^ ([\d./]+&[\d.&]+)",tex,re.MULTILINE)
right=re.findall(r"^ (\.[\d.]+&-[\d.&]+)",tex,re.MULTILINE)
assert len(left)==len(right)==4
for row,extra in zip(left,right):
    b,E,m,l,rho,s,C,A,eta,xminus,xplus=map(F,(row+'&'+extra).split('&'))
    E,m,l=map(int,(E,m,l))
    assert A>rho and C<2*log_lo(b,5) and 2*(1-eta-A)>1
    assert F('.85')*(F('.85')+s)>1
    assert A*F('.85')**2+s*F('.85')<C and s*s*(1-A)>A*A
    assert 40*(1-b**(1-l))>=l and m>=2*(l-1) and l>=3
    assert all(3*2**(k-1)+38<10**E*b**k for k in range(1,l))
    for x in [xminus,xplus]:
        h=x*(x+s)
        assert h>1
        diff=(1-eta)*(h-1)-log_hi(h)-A*x*x-s*x+C*(x>0)
        deriv=(1-eta-1/h)*(2*x+s)-2*A*x-s
        assert diff>F('.0000005') and abs(deriv)<F('.0005')
    p,q=F(1),F(0)
    for j in range(l):
        p,q=((m-2*j)*p+m*rho*q)/(2*(m-j)),(m*p+(m-2*j)*q)/(2*(m-j))
    assert 2*p*b**(l-1)>F('1.00001')
    assert comb(2*m-2,m-1)*2*(1-rho)/(F('2.718')*(A-rho)*eta)<F('.95')*10**E
    print('Ramsey row',b,'OK')

print("All arithmetic checks passed.")
