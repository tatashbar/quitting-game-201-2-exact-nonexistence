# check_appendixA_A2_caps.py -- checks of Section A.2. Exact arithmetic only (fractions, sympy, z3 nlsat).
# Lemma lem:caps (bounds on the odds at a stage whose next value X lies in the box), and the two corner
# lemmas f2:b:lem:cur1 and f2:b:lem:q0.
#
# Part 1: every identity and every numerical inequality printed in the proof of lem:caps.
# Part 2: for each of the 15 nonempty supports, z3 decides that the conditions of a stage with
#         L <= X and X_0, X_2, X_3 <= 4 imply a <= 1, s <= 1, b <= 4/3, c <= 4/3 (second exact check of (i),
#         by a decision procedure for polynomial inequalities, not by sampling); the same for (ii), (iii).
# Part 3: corner values of Q_1 and Q_0.
import itertools, sys, os
from fractions import Fraction as Fr
import sympy as sp
import z3
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_polys

a, s, b, c = appendix_polys.Z
H = [appendix_polys.H_odds(i) for i in range(4)]
Rat = sp.Rational
ok = []

def same(x, y, name):
    assert sp.expand(x - y) == 0, name
    ok.append(name)

# ---- Part 1 ------------------------------------------------------------------------------------------
# the four H_i as printed in eq. f2:eq:H
same(H[0], 5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c, "H_0")
same(H[1], 2*a*(b - 1) - c*(5 + a + 6*b + 8*a*b), "H_1")
same(H[2], -7*a - 6*s + a*s + c*(3 - 2*a + 2*s - a*s), "H_2")
same(H[3], (5 - 4*s)*a + 3*s - b*(4 - 2*a + 3*s - 4*a*s), "H_3")

# (iii): identity
same(Rat(2, 5)*(5 + a + 6*b + 8*a*b) - (2 + 2*a*(b - 1)), Rat(12, 5)*a + Rat(12, 5)*b + Rat(6, 5)*a*b, "id (iii)")
# s < 1: H_0 = s(5+4b+6c+3bc) + 3b - 7c, value at s = 1
same(H[0], s*(5 + 4*b + 6*c + 3*b*c) + 3*b - 7*c, "H_0 affine in s")
same(H[0].subs(s, 1), 5 + 7*b - c + 3*b*c, "H_0 at s=1")
assert 5 - Rat(2, 5) == Rat(23, 5) > 4
# c: a = s = 0
same(H[2].subs({a: 0, s: 0}), 3*c, "H_2 at a=s=0")
# c: s = 0
same(H[0].subs(s, 0), 3*b - 7*c, "H_0 at s=0")
same(H[3].subs(s, 0), 5*a - b*(4 - 2*a), "H_3 at s=0")
same(H[2].subs(s, 0), -7*a + c*(3 - 2*a), "H_2 at s=0")
# 3b - 7c >= -6/5  <=>  c <= (15b+6)/35
same(3*b - 7*(15*b + 6)/35, -Rat(6, 5), "c bound from H_0")
# 5a - b(4-2a) >= -8/7  <=>  a(35+14b) >= 28b - 8
same(7*(5*a - b*(4 - 2*a) + Rat(8, 7)), a*(35 + 14*b) - (28*b - 8), "a lower bound from H_3")
# -7a + c(3-2a) >= -7/3  <=>  a(21+6c) <= 7 + 9c
same(3*(-7*a + c*(3 - 2*a) + Rat(7, 3)), (7 + 9*c) - a*(21 + 6*c), "a upper bound from H_2")
# (7+9c)/(21+6c) increasing in c: derivative numerator
same(sp.cancel(sp.diff((7 + 9*c)/(21 + 6*c), c) * (21 + 6*c)**2), 9*(21 + 6*c) - 6*(7 + 9*c), "derivative")
assert sp.expand(9*(21 + 6*c) - 6*(7 + 9*c)) == 147
# its value at c = (15b+6)/35
same(sp.cancel(((7 + 9*c)/(21 + 6*c)).subs(c, (15*b + 6)/sp.Integer(35)) - (299 + 135*b)/(771 + 90*b)), 0, "a upper bound in b")
# cross multiplication
same((28*b - 8)*(771 + 90*b) - (299 + 135*b)*(35 + 14*b), 630*b**2 + 11957*b - 16633, "quadratic")
assert (630*b**2 + 11957*b - 16633).subs(b, Rat(4, 3)) == Rat(1289, 3)
assert (15*Rat(4, 3) + 6)/35 == Rat(26, 35) and (299 + 135*Rat(4, 3))/(771 + 90*Rat(4, 3)) == Rat(479, 891)
assert 135*771 - 90*299 > 0          # (299+135b)/(771+90b) increasing
# b: c = 0
same(H[0].subs(c, 0), 5*s + 3*b + 4*s*b, "H_0 at c=0")
# b: a = 0
same(H[3].subs(a, 0), 3*s - b*(4 + 3*s), "H_3 at a=0")
same(7*(3*s - b*(4 + 3*s) + Rat(8, 7)), (21*s + 8) - 7*b*(4 + 3*s), "b bound at a=0")
same(7*(4 + 3*s) - (21*s + 8), 20, "b<1 at a=0")
# b: all four active
same(H[0] - (3*b - 7*c), s*(5 + 4*b + 6*c + 3*b*c), "H_0 >= 3b-7c")
assert (4 + 7*Rat(2, 5))/3 == Rat(34, 15) < Rat(14, 5)
same(Rat(2, 13)*(5 + a + 6*b + 8*a*b) - (2 + 2*a*(b - 1)), (12*b - 16 + a*(28 - 10*b))/13, "id 2/13")
same(H[2] - (-6*a + 3*c), -a*(1 - s) - 2*s*(3 - c) - a*c*(2 + s), "H_2 <= -6a+3c")
assert Rat(7, 18) + Rat(1, 2)*Rat(2, 13) == Rat(109, 234)
assert Rat(7, 18) + Rat(1, 2)*Rat(2, 5) == Rat(53, 90)
same(H[3], 5*a - (4 - 2*a)*b + s*(3 - 4*a)*(1 - b), "H_3 regrouped")
assert Rat(109, 234) < Rat(3, 4)
assert ((28*b - 8)/(35 + 14*b)).subs(b, Rat(4, 3)) == Rat(88, 161) and Rat(88, 161) > Rat(109, 234)
assert 28*35 + 8*14 > 0              # (28b-8)/(35+14b) increasing
# a: b = 0
same(H[1].subs(b, 0), -2*a - c*(5 + a), "H_1 at b=0")
same(H[3].subs({b: 0, s: 0}), 5*a, "H_3 at b=s=0")
same((21 + 6*c) - (7 + 9*c), 14 - 3*c, "a<=1 at s=0")
# (ii)
same(H[3].subs(b, 0), a*(5 - 4*s) + 3*s, "H_3 at b=0")
same(5*(1 - 3*s) - (5 - 4*s), -11*s, "(ii) a<=1/5")
# varrho
assert Fr(1, 2)**2 * Fr(3, 7)**2 == Fr(9, 196)
print("Part 1: %d identities and all numerical comparisons of the proof hold" % len(ok))

# ---- Part 2: z3 ------------------------------------------------------------------------------------------
zv = [z3.Real(n) for n in ("a", "s", "b", "c")]
def to_z3(e, zero=()):
    p = sp.Poly(sp.expand(e), a, s, b, c)
    tot = z3.RealVal(0)
    for mon, coeff in p.terms():
        if any(mon[j] > 0 for j in zero):
            continue
        term = z3.RealVal(str(sp.Rational(coeff)))
        for j in range(4):
            for _ in range(mon[j]):
                term = term * zv[j]
        tot = tot + term
    return tot

L = [Fr(-6, 5), Fr(-2), Fr(-7, 3), Fr(-8, 7)]
def q(x):
    return z3.RealVal(str(x))

def stage_constraints(support, U):
    """a stage with this support exists for some X in [L,U] iff  H_i <= U_i for all i, H_i >= L_i for active i."""
    zero = [j for j in range(4) if j not in support]
    cons = []
    for j in range(4):
        cons.append(zv[j] > 0 if j in support else zv[j] == 0)
    for i in range(4):
        h = to_z3(H[i], zero)
        if U[i] is not None:
            cons.append(h <= q(U[i]))
        if i in support:
            cons.append(h >= q(L[i]))
    return cons

caps = [Fr(1), Fr(1), Fr(4, 3), Fr(4, 3)]
U4 = [Fr(4), None, Fr(4), Fr(4)]          # X_1 <= 4 is not used
n = 0
feasible = 0
for k in range(1, 5):
    for support in itertools.combinations(range(4), k):
        base = stage_constraints(support, U4)
        sol = z3.Solver(); sol.add(*base)
        if sol.check() == z3.sat:
            feasible += 1
        for j in support:
            sol = z3.Solver(); sol.add(*base); sol.add(zv[j] > q(caps[j]))
            r = sol.check()
            assert r == z3.unsat, (support, j, r)
            n += 1
print("Part 2 (i): 15 supports, %d (support, active player) pairs: the cap follows in every case (z3 unsat);"
      " supports with a stage in the box X <= 4: %d" % (n, feasible))

# (ii): b = 0, X_3 <= 1, plus the conditions used for (i)
U1 = [Fr(4), None, Fr(4), Fr(1)]
m = 0
for k in range(1, 4):
    for support in itertools.combinations([0, 1, 3], k):
        base = stage_constraints(support, U1)
        for (j, bound) in ((0, Fr(1, 5)), (1, Fr(1, 3))):
            sol = z3.Solver(); sol.add(*base); sol.add(zv[j] > q(bound))
            assert sol.check() == z3.unsat, (support, j)
            m += 1
print("Part 2 (ii): supports inside {0,1,3}: a <= 1/5 and s <= 1/3 follow (%d z3 checks)" % m)

# (iii): X_1 = H_1 >= -2 alone, all odds >= 0
sol = z3.Solver()
sol.add(*[zv[j] >= 0 for j in range(4)])
sol.add(to_z3(H[1]) >= -2, zv[3] > q(Fr(2, 5)))
assert sol.check() == z3.unsat
print("Part 2 (iii): H_1 >= -2 and odds >= 0 imply c <= 2/5 (z3 unsat)")

# sharpness of b <= 4/3: support {2}, b = 4/3, X = (4,0,0,0), a stage with X in the box of f2:lem:box
vals = {a: 0, s: 0, b: Rat(4, 3), c: 0}
Hv = [h.subs(vals) for h in H]
Xv = [4, 0, 0, 0]
assert all(Xv[i] >= Hv[i] for i in range(4)) and Xv[2] == Hv[2]
print("        b = 4/3 occurs at a stage with support {2} and X = (4,0,0,0): H =", Hv)
# the same example in probabilities (Remark f2:b:rem:used): p = (0,0,4/7,0), X = (4,0,0,0), Y = (4/7,-4/7,0,4/7)
pv = [Fr(0), Fr(0), Fr(4, 7), Fr(0)]
Yv = appendix_polys.step(pv, [Fr(4), Fr(0), Fr(0), Fr(0)])
assert Yv == [Fr(4, 7), Fr(-4, 7), Fr(0), Fr(4, 7)]
Qv = [appendix_polys.Qnum(i, pv) for i in range(4)]
assert all(Yv[i] >= Qv[i] for i in range(4)) and Yv[2] == Qv[2]
boxL = [Fr(-6, 5), Fr(-2), Fr(-7, 3), Fr(-8, 7)]; boxU = [Fr(4), Fr(4), Fr(3), Fr(1)]
assert all(boxL[i] <= x <= boxU[i] for i, x in enumerate([Fr(4), Fr(0), Fr(0), Fr(0)]))
print("        in probabilities: Y =", [str(y) for y in Yv], " Q =", [str(x) for x in Qv])

# ---- Part 3: corners -----------------------------------------------------------------------------------
p0, p1, p2, p3 = appendix_polys.P
Q1 = appendix_polys.Q_prob(1)
Q0 = appendix_polys.Q_prob(0)
same(Q1, -4*p0 - p2 - 2*p3 + 8*p0*p2 + 9*p0*p3 - p2*p3 - 13*p0*p2*p3, "Q_1")
same(Q0, 4*p1 + p2 - 4*p3 - 3*p1*p2 + 4*p1*p3 + 7*p2*p3 - 9*p1*p2*p3, "Q_0")
for cap3 in (Rat(2, 7), Rat(4, 7)):
    vals = []
    for x0 in (0, Rat(1, 2)):
        for x2 in (0, Rat(4, 7)):
            for x3 in (0, cap3):
                v = Q1.subs({p0: x0, p2: x2, p3: x3})
                vals.append(((x0, x2, x3), v))
                if (x0, x2, x3) == (0, 0, 0):
                    assert v == 0
                else:
                    assert v < 0
    print("Part 3: Q_1 at the corners of [0,1/2]x[0,4/7]x[0,%s] (p0,p2,p3):" % cap3)
    print("        ", ", ".join("%s" % v for (_, v) in vals))
vals = []
for x1 in (0, Rat(1, 2)):
    for x2 in (0, Rat(4, 7)):
        for x3 in (0, Rat(4, 7)):
            v = Q0.subs({p1: x1, p2: x2, p3: x3})
            vals.append(v)
            assert v <= 2
print("Part 3: Q_0 at the corners of [0,1/2]x[0,4/7]x[0,4/7] (p1,p2,p3):", ", ".join(str(v) for v in vals),
      " max =", max(vals))
print("ALL CHECKS PASSED")
