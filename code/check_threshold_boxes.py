# Section 5 (the threshold): the two polynomial inequalities at a date with support {0,1,2,3}, at kappa = 9,
# on the box 0 <= a, s <= 1, 0 <= b <= 4/3, 0 <= c <= 2/5 of odds:
#   (I)  Phi(X) - Phi(Y) >= p_1 + p_1 p_2                       (no further hypothesis)
#   (II) Phi(Y) >= 0 and Phi(Y) >= (9/10) u(Y_0, Y_2, Y_3)      (at points with H_2 >= -7/3 and
#        Y_0 (28 + 2 Y_2) <= -3 (5 Y_2 + 7 Y_3); a box is discarded only if one of these two fails on all of it)
# Method: four charts (the odds, divided by their caps, are r times numbers in [0,1], one of them equal to r),
# division by the power of r that the polynomial contains, Bernstein coefficients in rational arithmetic
# (fractions.Fraction), bisection.  No floating point.
# usage: python3 check_threshold_boxes.py payoffs_201_2.json [kappa]
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
import sympy as sp
import game_kappa as kg
from game_kappa import a, s, b, c, k

kg.setup(sys.argv[1])
KV = sp.Rational(sys.argv[2]) if len(sys.argv) > 2 else sp.Integer(9)
R = sp.Rational
CAPS = [R(1), R(1), R(4, 3), R(2, 5)]
r, u1, u2, u3 = sp.symbols("r u1 u2 u3")
CH = [r, u1, u2, u3]


def chart(expr, j):
    """substitute x_j = cap_j r, x_i = cap_i r u_i"""
    us = [u1, u2, u3]
    sub = {}
    it = iter(us)
    for i, x in enumerate(kg.OM):
        sub[x] = CAPS[i]*r if i == j else CAPS[i]*r*next(it)
    return sp.Poly(sp.expand(expr.subs(k, KV).subs(sub, simultaneous=True)), *CH)


def to_dict(poly, m):
    """coefficients as Fractions after division by r^m"""
    d = {}
    for mon, co in poly.terms():
        assert mon[0] >= m, "not divisible by r^%d" % m
        co = sp.Rational(co)
        d[(mon[0] - m,) + mon[1:]] = Fr(int(co.p), int(co.q))
    degs = [max(mon[i] for mon in d) for i in range(4)]
    return d, degs


def restrict(coefs, box):
    """power-basis coefficients of the polynomial in t in [0,1]^4, x_i = lo_i + (hi_i - lo_i) t_i"""
    cur = coefs
    for i in range(4):
        lo, hi = box[i]
        w = hi - lo
        new = {}
        for mon, co in cur.items():
            e = mon[i]
            for q in range(e + 1):
                if lo == 0 and q != e:
                    continue
                c2 = co*comb(e, q)*(lo**(e - q))*(w**q)
                if c2:
                    m2 = mon[:i] + (q,) + mon[i + 1:]
                    new[m2] = new.get(m2, 0) + c2
        cur = new
    return cur


def bernstein(coefs, degs):
    grid = list(itertools.product(*[range(d + 1) for d in degs]))
    cur = {gp: coefs.get(gp, Fr(0)) for gp in grid}
    for i in range(4):
        d = degs[i]
        new = {}
        for gp in grid:
            q = gp[i]
            tot = Fr(0)
            for j in range(q + 1):
                v = cur[gp[:i] + (j,) + gp[i + 1:]]
                if v:
                    tot += v*Fr(comb(q, j), comb(d, j))
            new[gp] = tot
        cur = new
    return cur


def cover(main, guards, name, maxdepth=30):
    """prove main >= 0 on [0,1]^4 outside the sets where some guard is > 0 on a whole box.
    main, guards: (dict, degs).  Returns (ok, boxes visited, leaves by main, leaves by guard, max depth, min coefficient)."""
    full = [(Fr(0), Fr(1))]*4
    stack = [(full, 0)]
    visited = lm = lg = md = 0
    mn_root = None
    while stack:
        bx, depth = stack.pop()
        visited += 1
        md = max(md, depth)
        bc = bernstein(restrict(main[0], bx), main[1])
        mn = min(bc.values())
        if depth == 0:
            mn_root = mn
        if mn >= 0:
            lm += 1
            continue
        done = False
        for gd in guards:
            bg = bernstein(restrict(gd[0], bx), gd[1])
            if min(bg.values()) > 0:
                lg += 1
                done = True
                break
        if done:
            continue
        if depth >= maxdepth:
            print("FAIL " + name + ": depth limit at box", [(str(l), str(h)) for l, h in bx])
            return False, visited, lm, lg, md, mn_root
        i = depth % 4
        lo, hi = bx[i]
        mid = (lo + hi)/2
        b1 = list(bx); b1[i] = (lo, mid)
        b2 = list(bx); b2[i] = (mid, hi)
        stack.append((b1, depth + 1))
        stack.append((b2, depth + 1))
    return True, visited, lm, lg, md, mn_root


A = [kg.A(i) for i in range(4)]
H = [kg.H(i) for i in range(4)]
D = sp.expand(kg.Dall())
N = [sp.expand((1 + kg.OM[i])*A[i]) for i in range(4)]        # D Y_i = N_i when all four are active
allok = True
print("kappa =", KV, "; box: a <= 1, s <= 1, b <= 4/3, c <= 2/5")

print("== (I) D [Phi(X) - Phi(Y)] - D (p_1 + p_1 p_2) >= 0")
P1 = sp.expand(sum(N[i] - D*H[i] for i in (1, 2, 3)) - s*(1 + a)*(1 + b)*(1 + c) - s*b*(1 + a)*(1 + c))
for j in range(4):
    main = to_dict(chart(P1, j), 2)
    ok, vis, lm, lg, md, mn = cover(main, [], "drift chart %d" % j)
    ncoef = 1
    for dgr in main[1]:
        ncoef *= dgr + 1
    allok = allok and ok
    print(("OK   " if ok else "FAIL ") + "chart %d (largest scaled odds: player %d): boxes %d, depth %d, Bernstein coefficients %d, smallest %s"
          % (j, j, vis, md, ncoef, mn))

print("== (II) the exit comparison")
F = sp.expand(-(N[1] + N[2] + N[3]))                               # D Phi(Y)
S = [[6873, 6222, 12365], [6222, 6817, 11990], [12365, 11990, 27507]]
nv = [N[0], N[2], N[3]]
quad = sp.expand(sum(S[i][j]*nv[i]*nv[j] for i in range(3) for j in range(3)))
G = sp.expand(151**2*F**2 - R(81, 100)*quad)
g1 = sp.expand(-R(7, 3) - H[2])                                    # > 0: next value of player 2 below -7/3
g2 = sp.expand(N[0]*(28*D + 2*N[2]) + 3*(5*N[2] + 7*N[3])*D)       # > 0: Y_0 above its upper bound
Sm = sp.Matrix(S)
Jm = sp.Matrix([[0, 3, -7], [-7, 0, 3], [5, -4, 0]])
Wm = sp.Matrix([[8, -7, -4], [-7, 9, 5], [-4, 5, 6]])
okS = (Jm.T*Sm*Jm - 151**2*Wm == sp.zeros(3, 3)) and Jm.det() != 0 and Wm[:1, :1].det() == 8 and Wm[:2, :2].det() == 23 and Wm.det() == 74
print(("OK   " if okS else "FAIL ") + "the matrix of u is positive definite (J^T S J = 151^2 W, minors 8, 23, 74)")
allok = allok and okS
okg = (not sp.expand(quad).has(k)) and (not g1.has(k)) and (not g2.has(k)) and sp.expand(sp.diff(F, k) + (1 + s)*a*b*c) == 0
print(("OK   " if okg else "FAIL ") + "u, both guards do not contain kappa; dF/dkappa = -(1+s)abc")
allok = allok and okg
for j in range(4):
    mainF = to_dict(chart(F, j), 1)
    ok1, vis1, lm1, lg1, md1, mn1 = cover(mainF, [], "F chart %d" % j)
    mainG = to_dict(chart(G, j), 2)
    gds = [to_dict(chart(g1, j), 0), to_dict(chart(g2, j), 0)]
    if len(sys.argv) > 3 and sys.argv[3] == 'g1':
        gds = gds[:1]
    ok2, vis2, lm2, lg2, md2, mn2 = cover(mainG, gds, "exit chart %d" % j)
    allok = allok and ok1 and ok2
    print(("OK   " if ok1 and ok2 else "FAIL ") + "chart %d: Phi(Y) >= 0: boxes %d; squared comparison: boxes %d (closed by the inequality %d, by a guard %d), depth %d"
          % (j, vis1, vis2, lm2, lg2, md2))
print("ALL OK" if allok else "FAILURES")
