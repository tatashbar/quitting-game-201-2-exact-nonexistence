# Checks of Section A.12 (runs of dates with support {0,2}): every identity and every numerical inequality of the text,
# in exact arithmetic (sympy rationals).  The payoff table comes from appendix_polys.py (typed from Table 1).
# Run:  python3 -I check_appendixA_A12_runs.py
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import sympy as sp
from sympy import Rational as Q
import appendix_polys
from appendix_polys import a, s, b, c, p0, p1, p2, p3, A_odds, B_odds, H_odds, D_odds, Q_prob, R

n_ok = 0
def ok(name, cond):
    global n_ok
    if cond is not True and cond is not sp.true:
        print("FAIL  " + name)
        raise SystemExit(1)
    n_ok += 1
    print("ok    " + name)

def zero(e):
    return sp.expand(e) == 0

def corners(expr, boxes):
    """values of expr at the corners of a box {var: (lo, hi)}"""
    vs = list(boxes)
    out = []
    for combo in itertools.product(*[boxes[v] for v in vs]):
        out.append(sp.nsimplify(expr.subs(dict(zip(vs, combo)))))
    return out

def multiaffine(expr, vs):
    e = sp.expand(expr)
    return all(sp.degree(e, v) <= 1 for v in vs)

print("table of appendix_polys agrees with the JSON table of the package:", appendix_polys.check_json())

# ------------------------------------------------------------------ 1. one date with support {0,2}
z02 = {s: 0, c: 0}
ok("{0,2}: Q_0 = p_2", zero(Q_prob(0).subs({p1: 0, p3: 0}) - p2))
ok("{0,2}: Q_2 = -4 p_0", zero(Q_prob(2).subs({p1: 0, p3: 0}) + 4*p0))
ok("{0,2}: Q_3 = 4p_0 - (3-p_0)p_2", zero(Q_prob(3).subs({p1: 0, p3: 0}) - (4*p0 - (3 - p0)*p2)))
ok("{0,2}: H_0 = 3b", zero(H_odds(0).subs(z02) - 3*b))
ok("{0,2}: H_2 = -7a", zero(H_odds(2).subs(z02) + 7*a))
ok("{0,2}: H_1 = -2a(1-b)", zero(H_odds(1).subs(z02) + 2*a*(1 - b)))
ok("{0,2}: H_3 = 5a-4b+2ab", zero(H_odds(3).subs(z02) - (5*a - 4*b + 2*a*b)))
ok("{0,2}: B_3 = -a+b, D_3 = (1+a)(1+b)", zero(B_odds(3).subs(z02) - (-a + b)) and zero(D_odds(3).subs(z02) - (1 + a)*(1 + b)))
ok("{0,2}: B_1 = -2a-b+ab, D_1 = (1+a)(1+b)", zero(B_odds(1).subs(z02) - (-2*a - b + a*b)) and zero(D_odds(1).subs(z02) - (1 + a)*(1 + b)))
# consecutive dates with support {0,2}:  p_2' = 3b, 4 p_0' = 7a
a1 = sp.together((7*a/4) / (1 - 7*a/4)); b1 = sp.together(3*b / (1 - 3*b))
ok("{0,2}->{0,2}: a' = 7a/(4-7a), b' = 3b/(1-3b)", sp.simplify(a1 - 7*a/(4 - 7*a)) == 0 and sp.simplify(b1 - 3*b/(1 - 3*b)) == 0)
ok("{0,2}->{0,2}: b'/a' = (b/a)(12-21a)/(7-21b)", sp.simplify(b1/a1 - (b/a)*(12 - 21*a)/(7 - 21*b)) == 0)
ok("ratio grows: (23/47)(1/3) < 5/21", Q(23, 47)*Q(1, 3) < Q(5, 21))
ok("24/47 < 18/31 and 24/47 < 30/47", Q(24, 47) < Q(18, 31) and Q(24, 47) < Q(30, 47))
ok("b <= 4/21 from 3b <= 4/7", Q(4, 7)/3 == Q(4, 21))

# ------------------------------------------------------------------ 2. {0,2,3}: formulas used
z023 = {s: 0}
ok("{0,2,3}: H_0 = 3b-7c", zero(H_odds(0).subs(z023) - (3*b - 7*c)))
ok("{0,2,3}: H_2 = -(7+2c)a+3c", zero(H_odds(2).subs(z023) - (-(7 + 2*c)*a + 3*c)))
ok("{0,2,3}: H_3 = 5a-(4-2a)b", zero(H_odds(3).subs(z023) - (5*a - (4 - 2*a)*b)))
ok("{0,2,3}: Q_0 = p_2-(4-7p_2)p_3", zero(Q_prob(0).subs({p1: 0}) - (p2 - (4 - 7*p2)*p3)))
ok("{0,2,3}: Q_2 = -p_0(4-p_3)", zero(Q_prob(2).subs({p1: 0}) + p0*(4 - p3)))
ok("{0,2,3}: Q_3 = 4p_0-(3-p_0)p_2", zero(Q_prob(3).subs({p1: 0}) - (4*p0 - (3 - p0)*p2)))

# ------------------------------------------------------------------ 3. local {0,2} -> {0,2,3}
U, V, W, x = sp.symbols('U V W x', real=True)
Phi = 4*U/(4 - x) - (3 - U/(4 - x))*(V + 4*x)/(1 + 7*x)
P = (4*U - (12 - U)*V - 4*W) + (32*U + 3*V - 48 - 27*W)*x + (12 + 7*W)*x**2
ok("P(x) = (4-x)(1+7x)(Phi(x)-W)", sp.simplify((4 - x)*(1 + 7*x)*(Phi - W) - P) == 0)
# p_0 = U/(4-x), p_2 = (V+4x)/(1+7x) solve Y_2 = -U, Y_0 = V
ok("p_0, p_2 from U, V", sp.simplify((-(U/(4 - x))*(4 - x)) + U) == 0 and
   sp.simplify(((V + 4*x)/(1 + 7*x)) - (4 - 7*(V + 4*x)/(1 + 7*x))*x - V) == 0)
sub = {U: 7*a, V: 3*b}
Wlow = 5*a - 4*b + 2*a*b
ok("W_low - Phi(0) = b(5-13a/4) - 2a", sp.simplify(Wlow - Phi.subs(x, 0).subs(sub) - (b*(5 - Q(13, 4)*a) - 2*a)) == 0)
e47 = Q(48, 35) - Q(41, 10)*a - Q(11, 5)*b + Q(31, 40)*a*b
ok("W_low - Phi(4/7) = 48/35-(41/10)a-(11/5)b+(31/40)ab", sp.simplify(Wlow - Phi.subs(x, Q(4, 7)).subs(sub) - e47) == 0)
ok("lower bound 463/2940 at a = 19/98, b = 4/21 (dropping the ab term)", Q(48, 35) - Q(41, 10)*Q(19, 98) - Q(11, 5)*Q(4, 21) == Q(463, 2940))
ok("P(0) = 4(Phi(0)-W), P(4/7) = (120/7)(Phi(4/7)-W)", ((4 - 0)*(1 + 0) == 4) and ((4 - Q(4, 7))*(1 + 7*Q(4, 7)) == Q(120, 7)))
ok("a <= 19/98 from 7a <= 19/14", Q(19, 14)/7 == Q(19, 98))
ok("2/(5-13a/4) <= 24/47 at a = 1/3", 2/(5 - Q(13, 4)*Q(1, 3)) == Q(24, 47))
# the bound -Y_2 <= 19/14 at {0,2,3} from X_2 >= -7/3 (statement of f2:al:lem:formulas (ii), rechecked)
ok("19(28+15c)(1+c) - 14(7+9c)(4+3c) = (4-3c)(35+31c)", zero(19*(28 + 15*c)*(1 + c) - 14*(7 + 9*c)*(4 + 3*c) - (4 - 3*c)*(35 + 31*c)))

# ------------------------------------------------------------------ 4. receiving date {0,1,3}: (A,S,C) = (p_0,p_1,p_3)
A, S, C, be = sp.symbols('A S C beta', real=True)
toASC = {p0: A, p1: S, p3: C, p2: 0}
Q0r = Q_prob(0).subs(toASC); Q1r = Q_prob(1).subs(toASC); Q2r = Q_prob(2).subs(toASC); Q3r = Q_prob(3).subs(toASC)
ok("{0,1,3}: Q_0 = 4(S-C+SC)", zero(Q0r - 4*(S - C + S*C)))
ok("{0,1,3}: Q_1 = -(4A+2C-9AC)", zero(Q1r + (4*A + 2*C - 9*A*C)))
ok("{0,1,3}: Q_2 = -4A-3S+5AS+C(A+7S-8AS)", zero(Q2r - (-4*A - 3*S + 5*A*S + C*(A + 7*S - 8*A*S))))
ok("{0,1,3}: Q_3 = 4A+S-9AS", zero(Q3r - (4*A + S - 9*A*S)))
m = 4*A + 2*C - 9*A*C
ok("-Q_2 = 4A - AC + S(3-5A-7C+8AC)", zero(-Q2r - (4*A - A*C + S*(3 - 5*A - 7*C + 8*A*C))))
ok("3(1+C) - (3-5A-7C+8AC) = 5A+10C-8AC", zero(3*(1 + C) - (3 - 5*A - 7*C + 8*A*C) - (5*A + 10*C - 8*A*C)))
ok("5A+10C-8AC >= 0 on the box (corners)", multiaffine(5*A + 10*C - 8*A*C, [A, C]) and
   min(corners(5*A + 10*C - 8*A*C, {A: (0, Q(1, 2)), C: (0, Q(2, 7))})) >= 0)
resid = sp.expand((1 + C)*(-Q2r - Q(3, 2)*m).subs(S, C/(1 + C)))
resid = sp.simplify(resid)
ok("(1+C)(-Q_2 - 3m/2) at S = C/(1+C) equals A(-2+11C/2+41C^2/2) - 10C^2",
   sp.simplify(resid - (A*(-2 + Q(11, 2)*C + Q(41, 2)*C**2) - 10*C**2)) == 0)
half = sp.expand((A*(-2 + Q(11, 2)*C + Q(41, 2)*C**2) - 10*C**2).subs(A, Q(1, 2)))
ok("at A = 1/2 the residual is -1+11C/4+C^2/4", zero(half - (-1 + Q(11, 4)*C + C**2/4)))
ok("-1+11C/4+C^2/4 at C = 2/7 is -19/98", (-1 + Q(11, 4)*Q(2, 7) + Q(2, 7)**2/4) == Q(-19, 98))
# full statement: -Q_2 <= 3m/2 + 3 beta, where S = (beta + C)/(1+C)
full = sp.simplify((1 + C)*(Q(3, 2)*m + 3*be + Q2r.subs(S, (be + C)/(1 + C))))
target = -(A*(-2 + Q(11, 2)*C + Q(41, 2)*C**2) - 10*C**2) + be*(5*A + 10*C - 8*A*C)
ok("(1+C)(3m/2 + 3beta + Q_2) = -[residual] + beta(5A+10C-8AC)", sp.simplify(full - target) == 0)
ok("7a <= 3a(1-b)+(9/4)b  <=>  b(9-12a) >= 16a", zero(4*(3*a*(1 - b) + Q(9, 4)*b - 7*a) - (b*(9 - 12*a) - 16*a)))
ok("16/(9-12a) >= 16/9 and 9-12a >= 5 for a <= 1/3", 9 - 12*Q(1, 3) == 5)
# end of a run at {0,1,3}
L = 4*A + 3*S - 5*A*S
ok("L + Q_2 = C(A+7S-8AS), and A+7S-8AS = A(1-S)+7S(1-A)", zero(L + Q2r - C*(A + 7*S - 8*A*S)) and zero(A + 7*S - 8*A*S - (A*(1 - S) + 7*S*(1 - A))))
ok("Q_3 - (2/7)L = (S + A(20-53S))/7", zero(Q3r - Q(2, 7)*L - (S + A*(20 - 53*S))/7))
ok("20 - 53/4 > 0", 20 - Q(53, 4) > 0)
ok("27/7 - (3/2)(16/9) + (33/14)(1/3) = 83/42 < 2", Q(27, 7) - Q(3, 2)*Q(16, 9) + Q(33, 14)*Q(1, 3) == Q(83, 42) and Q(83, 42) < 2)

# ------------------------------------------------------------------ 5. the inequality kept along a run
gate = (1 + a)*(1 + b)*(Q(5, 7)*4*a/(1 + a) - Q(1, 2)*b/(1 + b)) + a - b
ok("(1+a)(1+b)[(5/7)4p_0 - p_2/2] + a - b = (27/7)a-(3/2)b+(33/14)ab", sp.simplify(gate - (Q(27, 7)*a - Q(3, 2)*b + Q(33, 14)*a*b)) == 0)
ok("bound - [(5/7)7a - (1/2)3b] = a(-8/7+(33/14)b)", zero(Q(27, 7)*a - Q(3, 2)*b + Q(33, 14)*a*b - (5*a - Q(3, 2)*b) - a*(Q(-8, 7) + Q(33, 14)*b)))
ok("-8/7 + (33/14)(4/21) = -34/49", Q(-8, 7) + Q(33, 14)*Q(4, 21) == Q(-34, 49))
Ve = 3*b - 7*c; Ue = (7 + 2*c)*a - 3*c; We = 5*a - (4 - 2*a)*b
ok("entry: W - (5/7)U + (6/5)V = (2a-2/5)b - c((10/7)a + 219/35)", zero(We - Q(5, 7)*Ue + Q(6, 5)*Ve - ((2*a - Q(2, 5))*b - c*(Q(10, 7)*a + Q(219, 35)))))
ok("entry: 2(1+3c)/7 - 2/5 = -4/35 + (6/7)c", zero(2*(1 + 3*c)/7 - Q(2, 5) - (Q(-4, 35) + Q(6, 7)*c)))
ok("entry: (6/7)(4/3) - 219/35 = -179/35", Q(6, 7)*Q(4, 3) - Q(219, 35) == Q(-179, 35))

# ------------------------------------------------------------------ 6. receiving date {1,3}: (S,C) = (p_1,p_3)
to13 = {p0: 0, p2: 0, p1: S, p3: C}
ok("{1,3}: Q_1 = -2C, Q_3 = S", zero(Q_prob(1).subs(to13) + 2*C) and zero(Q_prob(3).subs(to13) - S))
ok("{1,3}: Q_2 = -(3-7C)S", zero(Q_prob(2).subs(to13) + (3 - 7*C)*S))
ok("{1,3}: Q_0 = 4(1+C)S - 4C", zero(Q_prob(0).subs(to13) - (4*(1 + C)*S - 4*C)))
ok("(28/3)a(1+C) - 4C = (28/3)a - C(4 - (28/3)a)", zero(Q(28, 3)*a*(1 + C) - 4*C - (Q(28, 3)*a - C*(4 - Q(28, 3)*a))))
ok("(28/3)a - a(4-(28/3)a) = (16/3)a + (28/3)a^2", zero(Q(28, 3)*a - a*(4 - Q(28, 3)*a) - (Q(16, 3)*a + Q(28, 3)*a**2)))
ok("4 - (28/3)(1/3) > 0", 4 - Q(28, 3)*Q(1, 3) > 0)
ok("a <= 3/14 from 7a/3 <= 1/2", Q(1, 2)*3/7 == Q(3, 14))
ok("3/2 - (33/14)(3/14) = 195/196", Q(3, 2) - Q(33, 14)*Q(3, 14) == Q(195, 196))
ok("27/7 - (195/196)(16/9) = 307/147 < 7/3", Q(27, 7) - Q(195, 196)*Q(16, 9) == Q(307, 147) and Q(307, 147) < Q(7, 3))

# ------------------------------------------------------------------ 7. receiving date {0,1}: (A,S) = (p_0,p_1)
to01 = {p2: 0, p3: 0, p0: A, p1: S}
ok("{0,1}: Q_0 = 4S, Q_1 = -4A", zero(Q_prob(0).subs(to01) - 4*S) and zero(Q_prob(1).subs(to01) + 4*A))
ok("{0,1}: Q_2 = -(4A+3S-5AS), Q_3 = 4A+S-9AS", zero(Q_prob(2).subs(to01) + (4*A + 3*S - 5*A*S)) and zero(Q_prob(3).subs(to01) - (4*A + S - 9*A*S)))
ok("7a <= 2a(1-b)+(9/4)b  <=>  b(9-8a) >= 20a", zero(4*(2*a*(1 - b) + Q(9, 4)*b - 7*a) - (b*(9 - 8*a) - 20*a)))
ok("(4A+S-9AS) - (4A+3S-5AS)/3 = (A/3)(8-22S)", zero(4*A + S - 9*A*S - (4*A + 3*S - 5*A*S)/3 - (A/3)*(8 - 22*S)))
ok("8 - 22/4 > 0", 8 - Q(22, 4) > 0)
ok("27/7 - (3/2)(20/9) + (33/14)(1/3) = 55/42 < 7/3", Q(27, 7) - Q(3, 2)*Q(20, 9) + Q(33, 14)*Q(1, 3) == Q(55, 42) and Q(55, 42) < Q(7, 3))
ok("b <= 1/3 from 3b/4 <= 1/4", Q(1, 4)*4/3 == Q(1, 3))

# ------------------------------------------------------------------ 8. the bound Y_0 <= 3
ok("rewards of player 0 for {1}, {3}, {1,3} are -1, 3, -2", (R[frozenset({1})][0], R[frozenset({3})][0], R[frozenset({1, 3})][0]) == (-1, 3, -2))
# Q_0 <= 2 (statement of f2:b:lem:q0, rechecked at the corners)
ok("Q_0 <= 2 at the corners of [0,1/2]x[0,4/7]x[0,4/7]", multiaffine(Q_prob(0), [p1, p2, p3]) and
   max(corners(Q_prob(0), {p1: (0, Q(1, 2)), p2: (0, Q(4, 7)), p3: (0, Q(4, 7))})) <= 2)

# ------------------------------------------------------------------ 9. dates with support {0,1}
z01 = {b: 0, c: 0}
ok("{0,1}: H_0 = 5s, H_1 = -2a", zero(H_odds(0).subs(z01) - 5*s) and zero(H_odds(1).subs(z01) + 2*a))
ok("{0,1}: H_2 = -7a-6s+as, H_3 = 5a+3s-4as", zero(H_odds(2).subs(z01) - (-7*a - 6*s + a*s)) and zero(H_odds(3).subs(z01) - (5*a + 3*s - 4*a*s)))
a2 = sp.together((a/2)/(1 - a/2)); s2 = sp.together((5*s/4)/(1 - 5*s/4))
ok("{0,1}->{0,1}: a' = a/(2-a), s' = 5s/(4-5s)", sp.simplify(a2 - a/(2 - a)) == 0 and sp.simplify(s2 - 5*s/(4 - 5*s)) == 0)
ok("{0,1}->{0,1}: a'/s' = (a/s)(4-5s)/(10-5a)", sp.simplify(a2/s2 - (a/s)*(4 - 5*s)/(10 - 5*a)) == 0)
# separator at {0,2,3}
sep = sp.expand((3*(1 + c)*A_odds(3) + 4*(1 + a)*A_odds(0) + 3*(1 + b)*A_odds(2)).subs(s, 0))
ok("3 D l(Y) = (-5b-16c+7bc) + a(-2b-13c+13bc) at {0,2,3}", zero(sep - ((-5*b - 16*c + 7*b*c) + a*(-2*b - 13*c + 13*b*c))))
ok("D_3(1+c) = D_0(1+a) = D_2(1+b) = (1+a)(1+b)(1+c) at s = 0",
   zero((D_odds(3)*(1 + c) - (1 + a)*(1 + b)*(1 + c)).subs(s, 0)) and zero((D_odds(0)*(1 + a) - (1 + a)*(1 + b)*(1 + c)).subs(s, 0))
   and zero((D_odds(2)*(1 + b) - (1 + a)*(1 + b)*(1 + c)).subs(s, 0)))
ok("7bc <= (28/3)c: -16 + 28/3 < 0;  20bc <= (80/3)c: -29 + 80/3 < 0", -16 + Q(28, 3) < 0 and -29 + Q(80, 3) < 0)
ok("value at a = 1: -7b-29c+20bc", zero(sep.subs(a, 1) - (-7*b - 29*c + 20*b*c)))
ok("l(X) lower bound at {0,1}: H_3 + (4/3)5s + H_2 = -2a + (11/3)s - 3as",
   zero(H_odds(3).subs(z01) + Q(4, 3)*5*s + H_odds(2).subs(z01) - (-2*a + Q(11, 3)*s - 3*a*s)))
ok("11/(6+9s) at s = 4/35 is 385/246", 11/(6 + 9*Q(4, 35)) == Q(385, 246))
ok("385/246 < 5/2 and 385/246 > 1", Q(385, 246) < Q(5, 2) and Q(385, 246) > 1)
# {0,1} -> {0,2} with a <= (5/2)s
ap, bp = sp.symbols('ap bp', positive=True)          # odds a', b' of the {0,2} date
ok("X_1(u) at Y_1 = -p_2': -(1+a')(1+b')b'/(1+b') + 2a'+b'-a'b' = 2a'(1-b')",
   sp.simplify(-(1 + ap)*(1 + bp)*(bp/(1 + bp)) + 2*ap + bp - ap*bp - 2*ap*(1 - bp)) == 0)
ok("(7(5/2)+6)/4 = 47/8", (7*Q(5, 2) + 6)/4 == Q(47, 8))
ok("5 (3/4)/(47/8) = 30/47", 5*Q(3, 4)/Q(47, 8) == Q(30, 47))
ok("ratio grows: (17/47)(1/3) < 5/21", Q(17, 47)*Q(1, 3) < Q(5, 21))
# {0,2} -> {0,1} in an avoiding equilibrium
ok("3b/4 < a(1-b)/2 gives b/a < (2/3)(1-b); 2/3 < 20/9", Q(2, 3) < Q(20, 9))

# ------------------------------------------------------------------ 10. further displays of the text
ok("Phi(0) = 7a-9b+(21/4)ab at U = 7a, V = 3b", sp.simplify(Phi.subs(x, 0).subs(sub) - (7*a - 9*b + Q(21, 4)*a*b)) == 0)
ok("Phi(4/7) = (91/10)a-(9/5)b-48/35+(49/40)ab", sp.simplify(Phi.subs(x, Q(4, 7)).subs(sub) - (Q(91, 10)*a - Q(9, 5)*b - Q(48, 35) + Q(49, 40)*a*b)) == 0)
K = 3 - 5*A - 7*C + 8*A*C
Eres = A*(-2 + Q(11, 2)*C + Q(41, 2)*C**2) - 10*C**2
ok("(1+C)(-Q_2 - 3m/2) = E + beta K at S = (beta+C)/(1+C)",
   sp.simplify((1 + C)*(-Q2r - Q(3, 2)*m).subs(S, (be + C)/(1 + C)) - (Eres + be*K)) == 0)
ok("3(1+C) - K = 5A(1-C) + C(10-3A)", zero(3*(1 + C) - K - (5*A*(1 - C) + C*(10 - 3*A))))
ok("S = (beta+C)/(1+C) solves 3b = 4(S-C+SC) with beta = 3b/4", sp.simplify(4*(S - C + S*C).subs(S, (be + C)/(1 + C)) - 4*be) == 0)
ok("4(S-C+SC) = 4S - 4C(1-S)", zero(4*(S - C + S*C) - (4*S - 4*C*(1 - S))))
ok("(27/7 - 8/3 + 11/14) = 83/42; (27/7 - 10/3 + 11/14) = 55/42", Q(27, 7) - Q(8, 3) + Q(11, 14) == Q(83, 42) and Q(27, 7) - Q(10, 3) + Q(11, 14) == Q(55, 42))
ok("7/3 = 343/147", Q(7, 3) == Q(343, 147))
ok("(20/7)(7a/4) - (1/2)(3b) = 5a - (3/2)b", zero(Q(20, 7)*(7*a/4) - Q(1, 2)*3*b - (5*a - Q(3, 2)*b)))

# ------------------------------------------------------------------ 11. the one-date relations, straight from the table
# (exact fractions; appendix_polys.step computes Y from p and X by summing over the quitting sets)
from fractions import Fraction as Fr
cnt = 0
for (ar, br) in [(Fr(1, 5), Fr(1, 7)), (Fr(1, 3), Fr(4, 21)), (Fr(2, 19), Fr(5, 4)), (Fr(1, 100), Fr(1, 3))]:
    for (x1, x3) in [(Fr(0), Fr(0)), (Fr(-1, 3), Fr(2, 5)), (Fr(7, 9), Fr(-1, 2))]:
        p = [ar/(1 + ar), Fr(0), br/(1 + br), Fr(0)]
        X = [3*br, x1, -7*ar, x3]
        Y = appendix_polys.step(p, X)
        assert Y[0] == p[2] == appendix_polys.Qnum(0, p) and Y[2] == -4*p[0] == appendix_polys.Qnum(2, p)
        assert x3 == (1 + ar)*(1 + br)*Y[3] + ar - br
        assert x1 == (1 + ar)*(1 + br)*Y[1] + 2*ar + br - ar*br
        # the inactive players prefer to continue exactly when X_i >= H_i
        assert (Y[1] >= appendix_polys.Qnum(1, p)) == (x1 >= -2*ar*(1 - br))
        assert (Y[3] >= appendix_polys.Qnum(3, p)) == (x3 >= 5*ar - 4*br + 2*ar*br)
        cnt += 1
for (ar, sr) in [(Fr(1, 5), Fr(1, 7)), (Fr(1, 9), Fr(1, 3)), (Fr(1, 50), Fr(4, 35))]:
    for (x2, x3) in [(Fr(0), Fr(0)), (Fr(-2), Fr(1)), (Fr(-1, 2), Fr(1, 3))]:
        p = [ar/(1 + ar), sr/(1 + sr), Fr(0), Fr(0)]
        X = [5*sr, -2*ar, x2, x3]
        Y = appendix_polys.step(p, X)
        assert Y[0] == 4*p[1] == appendix_polys.Qnum(0, p) and Y[1] == -4*p[0] == appendix_polys.Qnum(1, p)
        assert (Y[2] >= appendix_polys.Qnum(2, p)) == (x2 >= -7*ar - 6*sr + ar*sr)
        assert (Y[3] >= appendix_polys.Qnum(3, p)) == (x3 >= 5*ar + 3*sr - 4*ar*sr)
        cnt += 1
ok("one-date relations at {0,2} and {0,1} from the table (%d exact samples)" % cnt, True)

print("all %d checks passed" % n_ok)
