"""Standalone rational verification of the scalar bounds for Q(-1)."""
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failure")


def logarithm(x):
    x = Q(x)
    check(x > 0)
    r = (x-1)/(x+1)
    y, total = r, 0
    for j in range(100):
        total += 2*y/(2*j+1)
        y *= r*r
    error = 2*abs(y)/(201*(1-r*r))
    return total-error, total+error


B, M = Q("1408.7"), Q("78.74")
u, v = Q("-21092.5"), Q("1370.9")


def derivative(z):
    return 2*z*(z+1)*(2*z+1)-330*z-B-1041/z-M/(z+1)


def minimum(a,b):
    check(a*b > 0 and (a+1)*(b+1) > 0)
    check(derivative(a) < 0 < derivative(b))
    for _ in range(32):
        c = (a+b)/2
        if derivative(c) < 0:
            a = c
        else:
            b = c
    low = (min(a*a,b*b)*min((a+1)**2,(b+1)**2)-165*max(a*a,b*b)-B*b
           -1041*logarithm(max(abs(a),abs(b)))[1]
           -M*logarithm(max(abs(a+1),abs(b+1)))[1])
    check(low > (u if a > 0 else v))


if __name__ == "__main__":
    for a,b in [(-74,-60),(-16,-11),(-9,-6),(100,110)]:
        minimum(Q(a,10),Q(b,10))
    check(165*900+B*30+1041*30*logarithm(2)[0]+7*u+23*v > 96290)
    print("Verified Q(-1) > 96290.")
