# Section 5 (the threshold): every identity and every elementary inequality of the text, derived from the payoff
# table with kappa as a symbol.  Exact arithmetic (sympy rationals).
# usage: python3 check_threshold_identities.py payoffs_201_2.json
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import game201 as g, game_kappa as kg
from game_kappa import a, s, b, c, k, p0, p1, p2, p3

kg.setup(sys.argv[1])
R = sp.Rational
ck = kg.Checker()
A = [kg.A(i) for i in range(4)]
B = [kg.B(i) for i in range(4)]
H = [kg.H(i) for i in range(4)]
D = kg.Dall()
half = R(1, 2)


def coeffs_nonneg(e, vars_):
    return all(co >= 0 for co in sp.Poly(sp.expand(e), *vars_).coeffs())


def corner_max(e, box):
    """maximum of a multiaffine polynomial over the corners of a box {var: (lo, hi)}"""
    vs = list(box)
    best = None
    for corner in itertools.product(*[box[v] for v in vs]):
        val = e.subs(dict(zip(vs, corner)))
        best = val if best is None or val > best else best
    return best


def corner_min(e, box):
    return -corner_max(-e, box)


print("== 1. The profile (1, 1, 1/2, 1/2)")
prof = {p0: 1, p1: 1, p2: half, p3: half}
diffs = []
for i in range(4):
    q = kg.Qp(i).subs(prof)
    n = kg.Cp(i).subs(prof)        # some opponent quits for certain: no continuation term
    diffs.append(sp.simplify(q - n))
    print("  player %d: quit %s, continue %s, difference %s" % (i, q, n, sp.simplify(q - n)))
ck.ok("differences are (9/2, (kappa-9)/4, 0, 0)", [sp.simplify(x - y) for x, y in zip(diffs, [R(9, 2), (k - 9)/4, 0, 0])] == [0, 0, 0, 0])
for i in range(4):
    oth = [j for j in range(4) if j != i]
    ck.ok("  player %d faces an opponent who quits with probability one" % i, any(prof[kg.PP[j]] == 1 for j in oth))

print("== 2. How kappa enters")
ck.zero("A_1^kappa - A_1 = kappa a b c", A[1] - A[1].subs(k, 0) - k*a*b*c)
ck.ok("A_0, A_2, A_3 and all B_i do not contain kappa", all(not e.has(k) for e in [A[0], A[2], A[3]] + B))
ck.zero("H_1^kappa = 2a(b-1) - c(5 + a + 6b + (8-kappa)ab)", H[1] - (2*a*(b - 1) - c*(5 + a + 6*b + (8 - k)*a*b)))
ck.zero("Q_1^kappa - Q_1 = kappa p0 p2 p3", kg.Qp(1) - kg.Qp(1).subs(k, 0) - k*p0*p2*p3)
ck.ok("Q_0, Q_2, Q_3 and the continue rewards do not contain kappa",
      all(not kg.Qp(i).has(k) for i in (0, 2, 3)) and all(not kg.Cp(i).has(k) for i in range(4)))
ck.zero("H_0", H[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c))
ck.zero("H_2", H[2] - (-7*a - 6*s + a*s + c*(3 - 2*a + 2*s - a*s)))
ck.zero("H_3", H[3] - ((5 - 4*s)*a + 3*s - b*(4 - 2*a + 3*s - 4*a*s)))
ck.zero("A_1^kappa", A[1] - (-4*a - b - 2*c + 3*a*b + 3*a*c - 4*b*c + (k - 4)*a*b*c))
ck.ok("largest reward of player 1 outside the changed entry is 4; rewards of player 1 without own quit <= 4",
      max(v[1].subs(k, 0) for S, v in kg.RK.items()) == 4 and max(v[1].subs(k, 0) for S, v in kg.RK.items() if 1 not in S) == 4
      and min(v[1].subs(k, 0) for S, v in kg.RK.items() if 1 not in S) == -2)

print("== 3. Patterns with a player who quits with probability one (0 never, 1 mixes, 2 probability one)")
zsym = [a, s, b, c]


def E_poly(i, digits):
    Sc = frozenset(j for j in range(4) if digits[j] == 2 and j != i)
    U = [j for j in range(4) if digits[j] == 1 and j != i]
    e = 0
    for T in g.subsets(U):
        e += (kg.RK[Sc | T | {i}][i] - kg.RK[Sc | T][i]) * kg.prod(zsym[j] for j in T)
    return sp.expand(e)


def sign_on(co, lo, hi):
    """weak sign of an affine function of kappa on [lo, hi]: +1, -1, 0 (identically zero) or None (changes sign)"""
    v1, v2 = co.subs(k, lo), co.subs(k, hi)
    if v1 == 0 and v2 == 0:
        return 0
    if v1 >= 0 and v2 >= 0:
        return 1
    if v1 <= 0 and v2 <= 0:
        return -1
    return None


def strict_somewhere(co, lo, hi, open_hi):
    """the affine function is nonzero at every point of the interval (given a weak sign)"""
    v1, v2 = co.subs(k, lo), co.subs(k, hi)
    return v1 != 0 and (v2 != 0 or open_hi)


def killed(digits, lo, hi, open_hi=False):
    """True if some row (player facing another player of status 2) has a strict sign that contradicts its status"""
    for i in range(4):
        if not any(digits[j] == 2 for j in range(4) if j != i):
            continue
        e = E_poly(i, digits)
        U = [zsym[j] for j in range(4) if digits[j] == 1 and j != i]
        cos = sp.Poly(e, *U).coeffs() if U else [e]
        sg = [sign_on(co, lo, hi) for co in cos]
        if None in sg:
            continue
        pos = all(x >= 0 for x in sg) and any(x > 0 and strict_somewhere(co, lo, hi, open_hi) for x, co in zip(sg, cos))
        neg = all(x <= 0 for x in sg) and any(x < 0 and strict_somewhere(co, lo, hi, open_hi) for x, co in zip(sg, cos))
        d = digits[i]
        if (d == 0 and pos) or (d == 1 and (pos or neg)) or (d == 2 and neg):
            return True
    return False


pats = [d for d in itertools.product((0, 1, 2), repeat=4) if 2 in d]
ck.ok("65 patterns", len(pats) == 65)
surv09 = [d for d in pats if not killed(d, 0, 9)]
surv08 = [d for d in pats if not killed(d, 0, 8, open_hi=True)]
surv0 = [d for d in pats if not killed(d, 0, 0)]
print("  survivors of the sign test for kappa = 0      :", ["".join(map(str, d)) for d in surv0])
print("  survivors of the sign test on 0 <= kappa < 8  :", ["".join(map(str, d)) for d in surv08])
print("  survivors of the sign test on 0 <= kappa <= 9 :", ["".join(map(str, d)) for d in surv09])
ck.ok("60 patterns are contradictory by the sign of one row on [0,9]; five remain",
      sorted(surv09) == sorted([(1, 0, 2, 2), (2, 1, 1, 0), (2, 1, 1, 1), (1, 1, 1, 2), (2, 2, 1, 1)]))
ck.ok("61 on [0,8); four remain", sorted(surv08) == sorted([(1, 0, 2, 2), (2, 1, 1, 0), (2, 1, 1, 1), (2, 2, 1, 1)]))
ck.ok("61 at kappa = 0", len(surv0) == 4)
for d in surv09:
    print("  pattern", "".join(map(str, d)))
    for i in range(4):
        if any(d[j] == 2 for j in range(4) if j != i):
            print("     E_%d =" % i, sp.factor(E_poly(i, d)) if False else E_poly(i, d), "  (status %d)" % d[i])
# the five hand cases
ck.zero("1022: E_2 = 3 - 2a", E_poly(2, (1, 0, 2, 2)) - (3 - 2*a))
ck.zero("1022: E_3 = -4 + 2a", E_poly(3, (1, 0, 2, 2)) - (-4 + 2*a))
ck.zero("2110: E_1 = -2 + 2b", E_poly(1, (2, 1, 1, 0)) - (-2 + 2*b))
ck.zero("2110: E_2 = -7 + s", E_poly(2, (2, 1, 1, 0)) - (-7 + s))
ck.zero("2110: E_3 = 5 - 4s + 2b + 4sb", E_poly(3, (2, 1, 1, 0)) - (5 - 4*s + 2*b + 4*s*b))
ck.ok("2110: E_3 = 7 at s = 7, b = 1", E_poly(3, (2, 1, 1, 0)).subs({s: 7, b: 1}) == 7)
ck.zero("2111: E_1 = 2(b-1) - c(1 + (8-kappa) b)", E_poly(1, (2, 1, 1, 1)) - (2*(b - 1) - c*(1 + (8 - k)*b)))
ck.zero("2111: E_3 = 5 + 2b + 4s(b-1)", E_poly(3, (2, 1, 1, 1)) - (5 + 2*b + 4*s*(b - 1)))
ck.zero("1112: E_2 = 3 + 2s - a(2 + s)", E_poly(2, (1, 1, 1, 2)) - (3 + 2*s - a*(2 + s)))
ck.zero("1112: E_1 = -5 - a - 6b + (kappa-8)ab", E_poly(1, (1, 1, 1, 2)) - (-5 - a - 6*b + (k - 8)*a*b))
ck.zero("2211: E_2 = 1 - c", E_poly(2, (2, 2, 1, 1)) - (1 - c))
ck.zero("2211: E_3 = -4 + 4b", E_poly(3, (2, 2, 1, 1)) - (-4 + 4*b))
ck.zero("2211: E_1 at b = c = 1 is kappa - 9", E_poly(1, (2, 2, 1, 1)).subs({b: 1, c: 1}) - (k - 9))
ck.ok("2211: E_0 at b = c = 1 is 18", E_poly(0, (2, 2, 1, 1)).subs({b: 1, c: 1}) == 18)

print("== 4. Caps at a stage with mark {0,1,2,3}")
ck.zero("H_0 - [s(5+6c) - 7c] = 3b + 4sb + 3sbc", H[0] - (s*(5 + 6*c) - 7*c) - (3*b + 4*s*b + 3*s*b*c))
ck.zero("H_2 = -a[7 - s + c(2+s)] - 6s + c(3+2s)", H[2] - (-a*(7 - s + c*(2 + s)) - 6*s + c*(3 + 2*s)))
ck.zero("(14+32c)(2+c) - 6c(35+12c) = 28 - 132c - 40c^2", (14 + 32*c)*(2 + c) - 6*c*(35 + 12*c) - (28 - 132*c - 40*c**2))
ck.ok("28 - 132c - 40c^2 < 0 at c = 2/5 and decreasing for c >= 0", (28 - 132*c - 40*c**2).subs(c, R(2, 5)) < 0)
ck.zero("H_1^kappa = -5c - a(2+c) + b[2a - 6c + (kappa-8)ac]", H[1] - (-5*c - a*(2 + c) + b*(2*a - 6*c + (k - 8)*a*c)))
ck.ok("(4+7c)/(5+6c) at c = 2/5 is 34/37; increasing", ((4 + 7*c)/(5 + 6*c)).subs(c, R(2, 5)) == R(34, 37) and 7*5 - 4*6 > 0)
ck.zero("H_2 = -a(7+2c) + 3c + s[a(1-c) - 6 + 2c]", H[2] - (-a*(7 + 2*c) + 3*c + s*(a*(1 - c) - 6 + 2*c)))
ck.ok("(7/3+3c)/(7+2c) at c = 2/5 is 53/117, at c = 1/4 is 37/90; increasing",
      ((R(7, 3) + 3*c)/(7 + 2*c)).subs(c, R(2, 5)) == R(53, 117) and ((R(7, 3) + 3*c)/(7 + 2*c)).subs(c, R(1, 4)) == R(37, 90) and 3*7 - R(7, 3)*2 > 0)
ck.zero("H_3 = 5a - b(4-2a) + s(3-4a)(1-b)", H[3] - (5*a - b*(4 - 2*a) + s*(3 - 4*a)*(1 - b)))
ck.ok("(5a + 8/7)/(4 - 2a) at a = 37/90 is 2015/2002 < 4/3", ((5*a + R(8, 7))/(4 - 2*a)).subs(a, R(37, 90)) == R(2015, 2002) and R(2015, 2002) < R(4, 3))
ck.zero("-H_1^kappa at c = 2/5 is 2 + (12/5)(a + b - ab) + ((9-kappa)/5)(2ab)... exact form",
        -H[1].subs(c, R(2, 5)) - (2 + R(12, 5)*a + R(12, 5)*b + (6 - 2*k)/5*a*b))
ck.zero("coefficient of c in -H_1^kappa", sp.diff(-H[1], c) - (5 + a + 6*b + (8 - k)*a*b))

print("== 5. Sign of the payoff from quitting of player 1")
ck.zero("A_1 at a = 0", A[1].subs(a, 0) - (-b - 2*c - 4*b*c))
ck.zero("A_1 at a = 1", A[1].subs(a, 1) - (-4 + 2*b + c + (k - 8)*b*c))
ck.ok("at a = 1, kappa = 9, b = 4/3, c = 2/5 the value is -2/5", A[1].subs({a: 1, k: 9, b: R(4, 3), c: R(2, 5)}) == R(-2, 5))
ck.ok("A_1 is affine in a", sp.degree(A[1], a) == 1)
print("== 6. Sign of the next value of player 1")
ck.zero("bracket - (6+5b) = (1-a)(b-1)", 5 + a + 6*b - a*b - (6 + 5*b) - (1 - a)*(b - 1))
q0 = kg.Qp(0)
ck.ok("Q_0 <= 2 for p1 <= 1/2, p2, p3 <= 4/7 (corners)", corner_max(q0, {p1: (0, half), p2: (0, R(4, 7)), p3: (0, R(4, 7))}) <= 2)
print("   max of Q_0 over the corners:", corner_max(q0, {p1: (0, half), p2: (0, R(4, 7)), p3: (0, R(4, 7))}))
ck.zero("H_0 - (3b - 7c) has nonnegative coefficients", H[0] - (3*b - 7*c) - (5*s + 4*s*b + 6*s*c + 3*s*b*c))
ck.ok("3 - 14/33 > 2", 3 - R(14, 33) > 2)
ck.zero("H_2 = -a(7 + 2c - s + cs) - s(6 - 2c) + 3c", H[2] - (-a*(7 + 2*c - s + c*s) - s*(6 - 2*c) + 3*c))
ck.zero("Q_2 = 0 when p0 = p1 = 0", kg.Qp(2).subs({p0: 0, p1: 0}))
ck.zero("H_1 at a = 0", H[1].subs(a, 0) + c*(5 + 6*b))

print("== 7. A {0}-date is not followed by a {0,1,2,3}-date; a {0,1,2,3}-date is not followed by a {0}-date")
ck.zero("support {0}: H_1 = -2a, H_3 = 5a, H_0 = 0", sp.Matrix([H[1].subs({b: 0, c: 0}) + 2*a, H[3].subs({s: 0, b: 0}) - 5*a, H[0].subs({s: 0, b: 0, c: 0})]))
ck.zero("support {0} in probabilities: Q = (0, -4p, -4p, 4p)",
        sp.Matrix([kg.Qp(i).subs({p1: 0, p2: 0, p3: 0}) - v for i, v in enumerate([0, -4*p0, -4*p0, 4*p0])]))
ck.zero("A_0 = 0 reads 4c = 4s(1+c) + b(1+4c) + 2sb", A[0] + 4*c - (4*s*(1 + c) + b*(1 + 4*c) + 2*s*b))
Gv = sp.expand(2*(1 + c)*A[3] + 5*(1 + s)*A[1])
C0 = Gv.subs(a, 0)
C1 = sp.expand(sp.diff(Gv, a))
ck.ok("G affine in a", sp.degree(Gv, a) == 1)
ck.zero("C_0", C0 - (-b*(1 + s)*(11 + 26*c) - c*(10 + 8*s) + 2*s))
ck.zero("C_1", C1 - (-12 + 19*b + 23*c + (5*k - 16)*b*c + s*(-28 + 19*b + 7*c + (5*k - 16)*b*c)))
ck.ok("s-bracket of C_1 < 0 for b <= 8/13, c <= 2/5, kappa <= 9", -28 + 19*R(8, 13) + 7*R(2, 5) + 29*R(8, 13)*R(2, 5) < 0)
ck.ok("-12 + 8b + 15c + 3bc < 0 at b = 8/13, c = 2/5", -12 + 8*R(8, 13) + 15*R(2, 5) + 3*R(8, 13)*R(2, 5) < 0)
print("   value:", -12 + 8*R(8, 13) + 15*R(2, 5) + 3*R(8, 13)*R(2, 5))
Sg = sp.expand(2*H[1] + 3*H[2] + 5*H[3])
ck.zero("2H_1 + 3H_2 + 5H_3", Sg - (a*((2*k - 16)*b*c + 20*b*s + 14*b - 3*c*s - 8*c - 17*s) - 12*b*c - 15*b*s - 20*b + 6*c*s - c - 3*s))
print("== 8. The set K*: the three places with all four players")
ck.zero("H_1 + H_2", H[1] + H[2] - (-9*a - 6*s + a*s + 2*a*b - 2*c - 3*a*c + 2*s*c - a*s*c - 6*b*c + (k - 8)*a*b*c))
ck.ok("2*37/27 < 9 and 74/27 < 5", 2*R(37, 27) < 9 and R(74, 27) < 5)
ck.zero("H_2 + (3/5)H_1", H[2] + R(3, 5)*H[1] - (-7*a - 6*s + a*s - R(6, 5)*a*(1 - b)
        + c*(-R(13, 5)*a + 2*s - a*s - R(18, 5)*b + (3*k - 24)/5*a*b)))
ck.ok("-7 + 1 - 6/5 + (6/5)(37/27) < 0 and -6 + 74/27 < 0", -7 + 1 - R(6, 5) + R(6, 5)*R(37, 27) < 0 and -6 + R(74, 27) < 0)
ck.ok("-(20/27) + 6 = 142/27 > 5", -R(20, 27) + 6 == R(142, 27) and R(142, 27) > 5)
ck.ok("coefficient of b in H_3 is negative at the corners of [0,1]^2",
      all((-4 + 2*x - 3*y + 4*x*y) < 0 for x in (0, 1) for y in (0, 1)))
print("== 9. The date with all four players active as a receiver")
PhiX = sp.expand(-(H[1] + H[2] + H[3]))
ck.zero("Phi(X)", PhiX - (4*a + 3*s + 3*a*s + b*(4 - 4*a + s*(3 - 4*a) + c*(6 + (8 - k)*a)) + c*(2 + 3*a - s*(2 - a))))
ck.ok("(4a+3s) D_2 + A_2 has nonnegative coefficients", coeffs_nonneg((4*a + 3*s)*kg.Dm(2) + A[2], [a, s, b, c]))
num = sp.expand(sum((1 + kg.OM[i])*A[i] - D*H[i] for i in (1, 2, 3)))
ck.zero("d/dkappa [D (Phi(X) - Phi(Y))] = -abc(1+s)(D_1 - 1)", sp.diff(num, k) + a*b*c*(1 + s)*(kg.Dm(1) - 1))
eps = sp.expand(-A[2]*(1 + b) - R(6, 7)*A[3]*(1 + c))
ck.ok("the cone quantity at a date of R does not contain kappa", not eps.has(k))
ck.zero("D Phi(Y) = -(1+s)A_1 - (1+b)A_2 - (1+c)A_3; derivative in kappa = -(1+s)abc",
        sp.diff(-(1 + s)*A[1] - (1 + b)*A[2] - (1 + c)*A[3], k) + (1 + s)*a*b*c)
print("== 10. Appendix A: limit stages with mark {0,1,2,3} and a ghost player 1 (s = 0)")
ck.zero("s = 0: H_0 = 3b - 7c", H[0].subs(s, 0) - (3*b - 7*c))
ck.zero("s = 0: H_2 = -7a + c(3 - 2a)", H[2].subs(s, 0) - (-7*a + c*(3 - 2*a)))
ck.zero("c = 0: H_0 = 5s + 3b + 4sb, H_1 = 2a(b-1), H_2 = -7a - 6s + as", sp.Matrix([
    H[0].subs(c, 0) - (5*s + 3*b + 4*s*b), H[1].subs(c, 0) - 2*a*(b - 1), H[2].subs(c, 0) - (-7*a - 6*s + a*s)]))
ck.zero("b = 0: H_1 does not contain kappa", sp.diff(H[1].subs(b, 0), k))
ck.zero("a = s = 0: H_3 = -4b", H[3].subs({a: 0, s: 0}) + 4*b)
ck.ok("3/7 > 2/5 and 7/3 > 2/15", R(3, 7) > R(2, 5) and R(7, 3) > R(2, 15))
ck.done()
