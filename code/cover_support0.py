# The cover behind the computer-assisted lemma of Section A.3 (the exclusion of the support {0}).
# Written from the rules as they are stated in the text (definition of a chain, steps (a), (b1)-(b3), (c)).
# Interval arithmetic on integers: a number x is enclosed
# by [lo, hi] meaning lo/2^P <= x <= hi/2^P; every operation rounds outward.  Python integers are exact.
# Usage:  python3 cover_support0.py [P]      (default P = 64; the text uses P = 40)
import sys
from math import isqrt

P = int(sys.argv[1]) if len(sys.argv) > 1 else 64
ONE = 1 << P

def cst(n, d=1):
    """enclosure of the rational n/d (d > 0)"""
    return ((n * ONE) // d, -((-n * ONE) // d))

def add(x, y): return (x[0] + y[0], x[1] + y[1])
def neg(x): return (-x[1], -x[0])
def sub(x, y): return (x[0] - y[1], x[1] - y[0])
def mul(x, y):
    pr = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return (min(pr) // ONE, -((-max(pr)) // ONE))
def inv(y):
    assert y[0] > 0
    return ((ONE * ONE) // y[1], -((-ONE * ONE) // y[0]))
def div(x, y): return mul(x, inv(y))
def k(n, x):
    """integer multiple, exact"""
    return (n * x[0], n * x[1]) if n >= 0 else (n * x[1], n * x[0])
def cut(x, lo, hi):
    """intersection with [lo, hi] (scaled integers); None if empty"""
    l = max(x[0], lo); h = min(x[1], hi)
    return (l, h) if l <= h else None
def sqrt_up(x):
    """enclosure of the square roots of the nonnegative part of x"""
    l = isqrt(max(0, x[0]) * ONE)
    hh = max(0, x[1]) * ONE
    h = isqrt(hh)
    if h * h != hh:
        h += 1
    return (l, h)

I1 = cst(1)
C7_3 = cst(7, 3); C6_5 = cst(6, 5); C8_7 = cst(8, 7); C4 = cst(4)
C19_14 = cst(19, 14); C4_7 = cst(4, 7); C1_2 = cst(1, 2); C7_6 = cst(7, 6)

def next_values(rho, al, be, ga):
    """normalized next values (v, u, w) = (X_0, -X_2, X_3)/rho of a date with odds rho*(al, be, ga)"""
    v = sub(k(3, be), k(7, ga))
    u = sub(mul(add(cst(7), k(2, mul(rho, ga))), al), k(3, ga))
    w = sub(k(5, al), mul(sub(cst(4), k(2, mul(rho, al))), be))
    return v, u, w

def step(rho, u, v, w, qh):
    """all admissible steps of (K3); returns None if there is none, else the enclosure of the next quadruple"""
    U = cut(mul(rho, u), 0, C19_14[1])
    V = cut(mul(rho, v), 0, C4_7[1])
    W = cut(mul(rho, w), -C8_7[1], C4[1])
    if U is None or V is None or W is None:
        return None
    rbar = mul(sub(mul(C7_6, u), w), C1_2)[1]            # r <= (7u/6 - w)/2
    if rho[0] > 0:
        rbar = min(rbar, div(C4_7, (rho[0], rho[0]))[1])  # t = rho r <= 4/7
    if rbar < 0:
        return None
    RB = (rbar, rbar)
    Cn = sub(sub(k(4, u), mul(sub(cst(12), U), v)), k(4, w))
    G = sub(sub(add(k(32, U), k(3, V)), cst(48)), k(27, W))
    Kr = mul(add(cst(12), k(7, W)), rho)                  # rho * K, nonnegative
    disc = sub(mul(G, G), k(4, mul(Kr, Cn)))
    if disc[1] < 0:
        return None
    end0 = Cn
    end1 = add(Cn, mul(RB, add(G, mul(Kr, RB))))
    if end0[1] < 0 and end1[1] < 0:                       # convex and negative at both ends
        return None
    sq = sqrt_up(disc)
    num = add(neg(G), sq)                                 # -G + sqrt(disc)
    den = k(2, Kr)
    roots = []
    # the larger root num/den
    if num[0] > mul(den, RB)[1]:
        pass                                              # larger than rbar
    elif den[0] > 0:
        roots.append(div(num, den))
    else:
        roots.append((0, rbar))
    # the smaller root 2 Cn / num  =  (-G - sqrt(disc))/den
    if num[0] > 0:
        roots.append(div(k(2, Cn), num))
    elif den[0] > 0:
        roots.append(div(sub(neg(G), sq), den))
    else:
        roots.append((0, rbar))
    roots = [x for x in (cut(y, 0, rbar) for y in roots) if x is not None]
    if not roots:
        return None
    r = (min(x[0] for x in roots), max(x[1] for x in roots))
    t = cut(mul(rho, r), 0, C4_7[1])
    if t is None:
        return None
    Ah = div(u, sub(C4, t))                               # p_0 / rho
    Bh = div(add(v, k(4, r)), add(I1, k(7, t)))           # p_2 / rho
    pp0 = cut(mul(rho, Ah), 0, C1_2[1])
    pp2 = cut(mul(rho, Bh), 0, C4_7[1])
    if pp0 is None or pp2 is None:
        return None
    Nh = sub(add(sub(sub(k(3, r), k(2, Ah)), Bh), add(k(4, mul(Ah, pp2)), k(3, mul(Ah, t)))), k(3, mul(mul(Ah, pp2), t)))
    s0 = sub(I1, pp0); s2 = sub(I1, pp2); s3 = sub(I1, t)
    qn = div(sub(qh, Nh), mul(mul(s0, s2), s3))
    return div(Ah, s0), div(Bh, s2), div(r, s3), qn

def examine(rho, g):
    """returns ('gate',0) / ('bounds',j) / ('step',j) for a rejected box, ('sign',j) / ('long',6) for a box to split"""
    c = mul(rho, g)
    gate = sub(add(add(cst(8), k(21, c)), k(48, mul(c, c))), mul(k(84, g), add(I1, c)))
    if gate[1] < 0:
        return ('gate', 0)
    den = add(I1, k(4, c))
    al = I1; be = div(k(4, g), den); ga = g
    qh = div(add(mul(g, sub(cst(29), k(76, c))), sub(sub(cst(2), k(56, c)), k(208, mul(c, c)))), k(5, den))
    v1 = div(mul(g, sub(cst(5), k(28, c))), den)          # V_1/rho = g(5-28c)/(1+4c)
    for j in range(1, 7):
        v, u, w = next_values(rho, al, be, ga)
        if j == 1:
            v = v1
        if mul(rho, u)[0] > C7_3[1] or mul(rho, v)[1] < -C6_5[1] or mul(rho, w)[1] < -C8_7[1] or mul(rho, qh)[0] > C4[1]:
            return ('bounds', j)
        if j >= 3 and (u[0] <= 0 or v[0] <= 0 or qh[0] <= 0):
            return ('sign', j)
        nx = step(rho, u, v, w, qh)
        if nx is None:
            return ('step', j)
        al, be, ga, qh = nx
    return ('long', 6)

def run():
    top = ((0, cst(57, 280)[1]), (0, cst(1, 9)[1]), 0)
    stack = [top]
    n = 0
    stats = {}
    maxdepth = 0
    while stack:
        rho, g, d = stack.pop()
        res = examine(rho, g)
        n += 1
        key = res[0] + str(res[1])
        stats[key] = stats.get(key, 0) + 1
        maxdepth = max(maxdepth, d)
        if res[0] in ('sign', 'long'):
            if d >= 60:
                raise SystemExit("depth limit reached: the cover is NOT complete")
            if d % 2 == 0:
                m = (rho[0] + rho[1]) // 2
                stack.append(((rho[0], m), g, d + 1)); stack.append(((m, rho[1]), g, d + 1))
            else:
                m = (g[0] + g[1]) // 2
                stack.append((rho, (g[0], m), d + 1)); stack.append((rho, (m, g[1]), d + 1))
    rej = {x: sum(v for kk, v in stats.items() if kk.startswith(x)) for x in ('gate', 'bounds', 'step')}
    split = sum(v for kk, v in stats.items() if kk.startswith(('sign', 'long')))
    print("precision 2^-%d" % P)
    print("boxes examined:", n, "; split:", split, "; rejected:", sum(rej.values()), rej, "; open: 0 ; largest depth:", maxdepth)
    print("by rule and index:", dict(sorted(stats.items())))
    print("2*rejected == boxes+1:", 2 * sum(rej.values()) == n + 1)

if __name__ == '__main__':
    run()
