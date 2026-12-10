# Checks of Section A.3 (the supports that occur): every identity and every numerical inequality of the text, exact.
# Built on appendix_polys.py (the payoff table typed from Table 1 of the paper).
# Run:  python3 -I check_appendixA_A3_supports.py
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from appendix_polys import R, A_odds, B_odds, H_odds, D_odds, Q_prob, F_prob, a, s, b, c, p0, p1, p2, p3

Q = sp.Rational
n_ok = 0
n_fail = 0

def ident(name, expr):
    """expr must be identically zero."""
    global n_ok, n_fail
    e = sp.simplify(sp.together(sp.expand(expr)))
    if e == 0:
        n_ok += 1
        print("OK    " + name)
    else:
        n_fail += 1
        print("FAIL  " + name + "   residual: " + str(e))

def true(name, cond):
    """cond is an exact boolean."""
    global n_ok, n_fail
    if bool(cond):
        n_ok += 1
        print("OK    " + name)
    else:
        n_fail += 1
        print("FAIL  " + name)

def at(expr, **kw):
    d = {'a': a, 's': s, 'b': b, 'c': c, 'p0': p0, 'p1': p1, 'p2': p2, 'p3': p3}
    return sp.expand(expr.subs({d[k]: v for k, v in kw.items()}, simultaneous=True))

A = [A_odds(i) for i in range(4)]
B = [B_odds(i) for i in range(4)]
H = [H_odds(i) for i in range(4)]
D = [D_odds(i) for i in range(4)]
Qp = [Q_prob(i) for i in range(4)]
z = sp.symbols('zeta', positive=True)
t = sp.symbols('t', real=True)
U, V, W = sp.symbols('U V W', real=True)

print("=== 0. the polynomials of Section A.1 ===")
ident("A0", A[0] - (4*s + b - 4*c + 2*s*b + 4*s*c + 4*b*c))
ident("A1", A[1] - (-4*a - b - 2*c + 3*a*b + 3*a*c - 4*b*c - 4*a*b*c))
ident("A2", A[2] - (-4*a - 3*s - 2*a*s - 3*a*c + 4*s*c - 2*a*s*c))
ident("A3", A[3] - (4*a + s - 3*b - 4*a*s + 2*a*b - 3*s*b + 2*a*s*b))
ident("H0", H[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c))
ident("H1", H[1] - (2*a*(b - 1) - c*(5 + a + 6*b + 8*a*b)))
ident("H2", H[2] - (-7*a - 6*s + a*s + c*(3 - 2*a + 2*s - a*s)))
ident("H3", H[3] - ((5 - 4*s)*a + 3*s - b*(4 - 2*a + 3*s - 4*a*s)))

print("=== 1. Lemma signs ===")
# (i) player 1 with company
ident("(i) A1 at a=0", at(A[1], a=0) - (-b - 2*c - 4*b*c))
ident("(i) A1 at a=1", at(A[1], a=1) - (-4 + 2*b + c - 8*b*c))
corners = [at(A[1], a=1, b=u, c=v) for u in (0, Q(4, 3)) for v in (0, Q(4, 3))]
print("      A1(a=1) at the corners of [0,4/3]^2:", corners)
true("(i) corners are -4, -8/3, -4/3, -128/9, all negative", sorted(corners) == sorted([Q(-4), Q(-8, 3), Q(-4, 3), Q(-128, 9)]) and all(x < 0 for x in corners))
ident("(i) A1 is affine in a", sp.diff(A[1], a, 2))
ident("(i) A1(a=1) is bilinear in b,c", sp.diff(at(A[1], a=1), b, 2)**2 + sp.diff(at(A[1], a=1), c, 2)**2)
# (ii)
ident("(ii) A0 at c=0", at(A[0], c=0) - (4*s + b + 2*s*b))
ident("(ii) Q0 at support {0,3}", at(Qp[0], p1=0, p2=0) - (-4*p3))
# (iii)
ident("(iii) A2 regrouped", A[2] - (-4*a - 2*a*s - 3*a*c - 2*a*s*c - s*(3 - 4*c)))
ident("(iii) Q2 at p0=p1=0", at(Qp[2], p0=0, p1=0))
true("(iii) 3 - 4c > 0 at c = 2/5", 3 - 4*Q(2, 5) > 0)
# (iv)
ident("(iv) Q3 at p2=0", at(Qp[3], p2=0) - (4*p0 + p1 - 9*p0*p1))
cr = [at(Qp[3], p2=0, p0=u, p1=v) for u in (0, Q(1, 2)) for v in (0, Q(1, 2))]
true("(iv) corners of 4p0+p1-9p0p1 on [0,1/2]^2 are 0, 1/2, 2, 1/4", cr == [0, Q(1, 2), 2, Q(1, 4)])
ident("(iv) Q3 at support {2,3}", at(Qp[3], p0=0, p1=0) - (-3*p2))

print("=== 2. supports {2,3} and {3} ===")
ident("{2,3}: H2 = 3c", at(H[2], a=0, s=0) - 3*c)
ident("{2,3}: H3 = -4b", at(H[3], a=0, s=0) + 4*b)
ident("{3}: H3 = 0 (b=0)", at(H[3], a=0, s=0, b=0))
true("r_2({3}) = -3", R[frozenset({3})][2] == -3)

print("=== 3. formulas at {0,2} and {0,2,3} ===")
# support {0,2}: odds (a,b), s=c=0
ident("{0,2}: Y0 = p2", at(Qp[0], p1=0, p3=0) - p2)
ident("{0,2}: Y2 = -4 p0", at(Qp[2], p1=0, p3=0) + 4*p0)
ident("{0,2}: X0 = 3b", at(H[0], s=0, c=0) - 3*b)
ident("{0,2}: X2 = -7a", at(H[2], s=0, c=0) + 7*a)
ident("{0,2}: D1 = (1+a)(1+b)", at(D[1], c=0) - (1 + a)*(1 + b))
ident("{0,2}: B1 = -2a-b+ab", at(B[1], c=0) - (-2*a - b + a*b))
ident("{0,2}: H3 = 5a-4b+2ab", at(H[3], s=0) - (5*a - 4*b + 2*a*b))
ident("{0,2}: Q3 = 4p0-(3-p0)p2", at(Qp[3], p1=0) - (4*p0 - (3 - p0)*p2))
# support {0,2,3}
ident("{0,2,3}: Q0 = p2 - p3(4-7p2)", at(Qp[0], p1=0) - (p2 - p3*(4 - 7*p2)))
ident("{0,2,3}: -Q2 = p0(4-p3)", -at(Qp[2], p1=0) - p0*(4 - p3))
ident("{0,2,3}: Q3 = 4p0-(3-p0)p2", at(Qp[3], p1=0) - (4*p0 - (3 - p0)*p2))
ident("{0,2,3}: H0 = 3b-7c", at(H[0], s=0) - (3*b - 7*c))
ident("{0,2,3}: H2 = -(7+2c)a+3c", at(H[2], s=0) - (-(7 + 2*c)*a + 3*c))
ident("{0,2,3}: H3 = 5a-(4-2a)b", at(H[3], s=0) - (5*a - (4 - 2*a)*b))
ident("{0,2,3}: A0 = b-4c+4bc", at(A[0], s=0) - (b - 4*c + 4*b*c))
ident("{0,2,3}: A2 = -a(4+3c)", at(A[2], s=0) + a*(4 + 3*c))
ident("{0,2,3}: B1", at(B[1]) - (-2*a - b + 3*c + a*b + 4*a*c + 2*b*c + 4*a*b*c))
F1 = at(F_prob(1), p1=0)
ident("{0,2,3}: N = F_1 in probabilities", F1 - (-2*p0 - p2 + 3*p3 + 4*p0*p2 + 3*p0*p3 - 3*p0*p2*p3))
# U <= 19/14
ident("19/14 identity", 19*(28 + 15*c)*(1 + c) - 14*(7 + 9*c)*(4 + 3*c) - (4 - 3*c)*(35 + 31*c))
ident("a/(1+a) at a=(7+9c)/(21+6c)", ((7 + 9*c)/(21 + 6*c))/(1 + (7 + 9*c)/(21 + 6*c)) - (7 + 9*c)/(28 + 15*c))
ident("X2 >= -7/3 iff a <= (7+9c)/(21+6c)", (-(7 + 2*c)*a + 3*c + Q(7, 3)) - Q(1, 3)*((7 + 9*c) - a*(21 + 6*c)))
# the quadratic of a {0,2,3} date with given current values
WA = 4*U/(4 - t) - (3 - U/(4 - t))*(V + 4*t)/(1 + 7*t)
Pq = sp.expand(sp.cancel((4 - t)*(1 + 7*t)*(WA - W)))
Cc = 4*U - (12 - U)*V - 4*W
Gc = 32*U + 3*V - 48 - 27*W
Kc = 12 + 7*W
ident("quadratic: (4-t)(1+7t)(F(t)-W) = C + G t + K t^2", Pq - (Cc + Gc*t + Kc*t**2))
true("K >= 4 when W >= -8/7", 12 + 7*Q(-8, 7) == 4)

print("=== 4. the trap at {0,2} ===")
true("2a+b-ab = a(2-b)+b", sp.expand(2*a + b - a*b - (a*(2 - b) + b)) == 0)
Wreq = 5*a - 4*b + 2*a*b
F0 = WA.subs({t: 0, U: 7*a, V: 3*b})
F47 = WA.subs({t: Q(4, 7), U: 7*a, V: 3*b})
ident("trap: H3 - F(0) = -2a+5b-(13/4)ab", Wreq - F0 - (-2*a + 5*b - Q(13, 4)*a*b))
ident("trap: -2a+5b-(13/4)ab = b(5-13a/4) - 2a", (-2*a + 5*b - Q(13, 4)*a*b) - (b*(5 - Q(13, 4)*a) - 2*a))
true("trap: (24/47)(5 - 13/12) = 2", Q(24, 47)*(5 - Q(13, 12)) == 2)
ident("trap: H3 - F(4/7)", Wreq - F47 - (Q(48, 35) - Q(41, 10)*a - Q(11, 5)*b + Q(31, 40)*a*b))
val = Q(48, 35) - Q(41, 10)*Q(19, 98) - Q(11, 5)*Q(4, 21)
print("      48/35 - (41/10)(19/98) - (11/5)(4/21) =", val)
true("trap: that constant is 463/2940 > 0", val == Q(463, 2940) and val > 0)
true("trap: (4-4/7)(1+7*4/7) = 120/7", (4 - Q(4, 7))*(1 + 4) == Q(120, 7))
ident("trap: P(0) = 4(F(0)-W)", Pq.subs(t, 0) - 4*(WA.subs(t, 0) - W))
ident("trap: successor odds a' = 7a/(4-7a) from 4a'/(1+a') = 7a", 4*(7*a/(4 - 7*a))/(1 + 7*a/(4 - 7*a)) - 7*a)
ident("trap: successor odds b' = 3b/(1-3b) from b'/(1+b') = 3b", (3*b/(1 - 3*b))/(1 + 3*b/(1 - 3*b)) - 3*b)
ident("trap: (b'/a')/(b/a) = (12-21a)/(7-21b)", (3*b/(1 - 3*b))/(7*a/(4 - 7*a))/(b/a) - (12 - 21*a)/(7 - 21*b))
true("trap: 21*(23/47)*(1/3) < 5", 21*Q(23, 47)*Q(1, 3) < 5)
true("trap: a <= 1/3 from -7a >= -7/3; 19/98 = (19/14)/7; 4/21 = (4/7)/3", Q(19, 14)/7 == Q(19, 98) and Q(4, 7)/3 == Q(4, 21))

print("=== 5. supports {1} and {2} ===")
ident("{1}: H0 = 5s", at(H[0], b=0, c=0) - 5*s)
ident("{1}: H1 = 0", at(H[1], a=0, b=0, c=0))
ident("{1}: H2 = -6s", at(H[2], a=0, c=0) + 6*s)
ident("{1}: H3 = 3s", at(H[3], a=0, b=0) - 3*s)
ident("{2}: H0 = 3b", at(H[0], s=0, c=0) - 3*b)
ident("{2}: H1 = 0", at(H[1], a=0, c=0))
ident("{2}: H2 = 0", at(H[2], a=0, s=0, c=0))
ident("{2}: H3 = -4b", at(H[3], a=0, s=0) + 4*b)
true("r_0({1}) = -1, r_0({2}) = -2", R[frozenset({1})][0] == -1 and R[frozenset({2})][0] == -2)
# {1} then {0,2,3}:  Y3 >= U/2, Y0 >= 5U/6, U >= 3 p0
ident("{1}->{0,2,3}: 4p0 - (3/2)p0 = (5/2)p0", 4*p0 - Q(3, 2)*p0 - Q(5, 2)*p0)
true("{1}->{0,2,3}: 3 - 1/2 = 5/2", 3 - Q(1, 2) == Q(5, 2))
# {1} then {0,2}: ratio
ident("{1}->{0,2}: 3(1+a)(1+b)[b/(1+b) - (10/3) a/(1+a)] = 3b - 10a - 7ab", 3*(1 + a)*(1 + b)*(b/(1 + b) - Q(10, 3)*a/(1 + a)) - (3*b - 10*a - 7*a*b))
true("10/3 > 24/47", Q(10, 3) > Q(24, 47))

print("=== 6. support {1,2} ===")
ident("{1,2}: H0 = 5s+3b+4sb", at(H[0], c=0) - (5*s + 3*b + 4*s*b))
ident("{1,2}: H1 = 0", at(H[1], a=0, c=0))
ident("{1,2}: H2 = -6s", at(H[2], a=0, c=0) + 6*s)
ident("{1,2}: H3 = 3s-4b-3sb", at(H[3], a=0) - (3*s - 4*b - 3*s*b))
Lx = at(H[3], a=0) + Q(4, 3)*at(H[0], c=0) + at(H[2], a=0, c=0)
ident("{1,2}: L of the thresholds = (11s+7sb)/3", Lx - (11*s + 7*s*b)/3)
A0, A2, A3 = at(A[0], s=0), at(A[2], s=0), at(A[3], s=0)
L13 = 3*(1 + c)*A3 + 4*(1 + a)*A0 + 3*(1 + b)*A2
ident("{0,2,3}: 3 D L(Y) = (-5b-16c+7bc) + a(-2b-13c+13bc)", L13 - ((-5*b - 16*c + 7*b*c) + a*(-2*b - 13*c + 13*b*c)))
ident("{0,2,3}: at a=1: -7b-29c+20bc", (L13.subs(a, 1)) - (-7*b - 29*c + 20*b*c))
true("7*(4/3) - 16 = -20/3 and 20*(4/3) - 29 = -7/3", 7*Q(4, 3) - 16 == Q(-20, 3) and 20*Q(4, 3) - 29 == Q(-7, 3))

print("=== 7. support {0}: the exit ===")
ident("{0}: H1 = -2 zeta", H[1].subs({a: z, b: 0, c: 0}) + 2*z)
ident("{0}: H2 = -7 zeta", H[2].subs({a: z, s: 0, c: 0}) + 7*z)
ident("{0}: H3 = 5 zeta", H[3].subs({a: z, s: 0, b: 0}) - 5*z)
ident("{0}: H0 = 0", at(H[0], s=0, b=0, c=0))
true("r_3({0}) = -1", R[frozenset({0})][3] == -1)
# exit to {1,3}, {1,2,3}
ident("exit: A0 <= 0 gives 4c(1-s) - 4s = -A0 + b + 2sb + 4bc", (4*c*(1 - s) - 4*s) - (-A[0] + b + 2*s*b + 4*b*c))
ident("exit {1,3},{1,2,3}: A1 at a=0 plus 2c(1+b) = -b-2bc", at(A[1], a=0) + 2*c*(1 + b) - (-b - 2*b*c))
ident("exit {1,3},{1,2,3}: A3 at a=0 = s - 3b - 3sb", at(A[3], a=0) - (s - 3*b - 3*s*b))
# exit to {0,1,3}
ident("exit {0,1,3}: A0 at b=0 is 4s - 4c(1-s)", at(A[0], b=0) - (4*s - 4*c*(1 - s)))
Y1_013 = at(Qp[1], p2=0)
Y3_013 = at(Qp[3], p2=0)
ident("exit {0,1,3}: Q1 = -4p0-2p3+9p0p3", Y1_013 - (-4*p0 - 2*p3 + 9*p0*p3))
ident("exit {0,1,3}: 2Q3+5Q1", 2*Y3_013 + 5*Y1_013 - (-12*p0 - 18*p0*p1 + 2*p1 - 10*p3 + 45*p0*p3))
true("exit {0,1,3}: 45/6 - 8 < 0", Q(45, 6) - 8 < 0)
# variant with p3 = s only (not used in the text; kept as a cross-check by a second route)
sv = sp.symbols('sv', positive=True)
ident("exit {0,1,3} (second route): Q1+Q3 at p3=s, p1=s/(1+s)", (Y1_013 + Y3_013).subs({p3: sv, p1: sv/(1 + sv)}) - sv*(-1 - 2*sv + 9*p0*sv)/(1 + sv))
# exit to {0,1,2,3}
ident("full: A0 = 0 reads 4c(1-s-b) = 4s+b+2sb", (4*c*(1 - s - b) - (4*s + b + 2*s*b)) + A[0])
ident("full: H1 = -2a(1-b) - c(5+a+6b+8ab)", H[1] - (-2*a*(1 - b) - c*(5 + a + 6*b + 8*a*b)))
ident("full: 8/(13+6b) from c = 2/(5+6b) in 4c/(1+4c)", (4*c/(1 + 4*c)).subs(c, 2/(5 + 6*b)) - 8/(13 + 6*b))
ident("full: 6b^2+13b-8 = (2b-1)(3b+8)", 6*b**2 + 13*b - 8 - (2*b - 1)*(3*b + 8))
G = sp.expand(2*(1 + c)*A[3] + 5*(1 + s)*A[1])
K0 = 2*(1 + c)*(s - 3*b - 3*s*b) + 5*(1 + s)*(-b - 2*c - 4*b*c)
K1 = 2*(1 + c)*(4 - 4*s + 2*b + 2*s*b) + 5*(1 + s)*(-4 + 3*b + 3*c - 4*b*c)
ident("full: G = K0 + a K1", G - sp.expand(K0 + a*K1))
ident("full: D-weights: 2Y3+5Y1 = G / prod(1+odds)", 2*A[3]/D[3] + 5*A[1]/D[1] - G/((1 + a)*(1 + s)*(1 + b)*(1 + c)))
ident("full: dK1/ds", sp.diff(K1, s) - (2*(1 + c)*(-4 + 2*b) + 5*(-4 + 3*b + 3*c - 4*b*c)))
ident("full: K1 at s=0", K1.subs(s, 0) - (-12 + 19*b + 23*c - 16*b*c))
true("full: -4 + 3/2 + 6/5 < 0", -4 + Q(3, 2) + Q(6, 5) < 0)
ident("full: bound of K0: [-11b + 2(1+c)s - 10c] - K0 = 6bc+6sb(1+c)+5sb+10sc+20bc(1+s)", (-11*b + 2*(1 + c)*s - 10*c) - sp.expand(K0) - (6*b*c + 6*s*b*(1 + c) + 5*s*b + 10*s*c + 20*b*c*(1 + s)))
true("full: -8 + 2*(2/5) = -36/5", -8 + 2*Q(2, 5) == Q(-36, 5))
ident("full: (-11b-(36/5)c) + (-12+19b+23c-16bc)", (-11*b - Q(36, 5)*c) + (-12 + 19*b + 23*c - 16*b*c) - (-12 + 8*b + Q(79, 5)*c - 16*b*c))
true("full: -12 + 8/2 + (79/5)(2/5) = -42/25", -12 + 4 + Q(79, 5)*Q(2, 5) == Q(-42, 25))

print("=== 8. the first {0,2,3} date after {0} ===")
bb = 4*c/(1 + 4*c)
ident("first: A0 = 0 iff b = 4c/(1+4c)", sp.cancel((b - 4*c + 4*b*c).subs(b, bb)))
Y3f = sp.cancel((A3/((1 + a)*(1 + b))).subs(b, bb))
ident("first: Y3 = [4a+(24a-12)c]/((1+a)(1+8c))", Y3f - (4*a + (24*a - 12)*c)/((1 + a)*(1 + 8*c)))
Uf = a*(4 + 3*c)/((1 + a)*(1 + c))
ident("first: -Y2 = a(4+3c)/((1+a)(1+c))", -A2/((1 + a)*(1 + c)) - Uf)
gate = sp.expand(sp.cancel((7*Y3f - 5*Uf)*(1 + a)*(1 + 8*c)*(1 + c)))
ident("first: (7Y3+5Y2)(1+a)(1+8c)(1+c) = a(8+21c+48c^2) - 84c(1+c)", gate - (a*(8 + 21*c + 48*c**2) - 84*c*(1 + c)))
ident("first: c-polynomial", sp.expand((7 + 9*c)*(8 + 21*c + 48*c**2) - 84*c*(1 + c)*(21 + 6*c)) - (56 - 1545*c - 1743*c**2 - 72*c**3))
v125 = (56 - 1545*c - 1743*c**2 - 72*c**3).subs(c, Q(1, 25))
print("      56-1545c-1743c^2-72c^3 at c=1/25:", v125)
true("first: that value is negative", v125 < 0)
ident("first: 3*84(1+c) - 29(8+21c+48c^2) = 20-357c-1392c^2", 3*84*(1 + c) - 29*(8 + 21*c + 48*c**2) - (20 - 357*c - 1392*c**2))
v = (20 - 357*c - 1392*c**2).subs(c, Q(1, 25))
print("      20-357c-1392c^2 at c=1/25:", v)
true("first: that value is 2183/625 > 0", v == Q(2183, 625))
ident("first: X0 = c(5-28c)/(1+4c)", sp.cancel((3*b - 7*c).subs(b, bb)) - c*(5 - 28*c)/(1 + 4*c))
X1low = sp.cancel((-Q(2, 5)*(1 + c)*A3 - at(B[1], s=0)).subs(b, bb))
ident("first: 5(1+4c)[-(2/5)(1+c)A3 - B1] = 29c-76c^2+a(2-56c-208c^2)", sp.expand(sp.cancel(5*(1 + 4*c)*X1low)) - (29*c - 76*c**2 + a*(2 - 56*c - 208*c**2)))
ident("first: D1 Y3 = (1+c) A3 at s=0", at(D[1], s=0)*A3/((1 + a)*(1 + b)) - (1 + c)*A3)
ident("first: at a=1: 2-27c-284c^2", (29*c - 76*c**2 + (2 - 56*c - 208*c**2)) - (2 - 27*c - 284*c**2))
true("first: 2-27/25-284/625 = 291/625", 2 - Q(27, 25) - Q(284, 625) == Q(291, 625))
Wf = 5*a - (4 - 2*a)*b
Ufn = (7 + 2*c)*a - 3*c
ident("first: W - U/2 = (3/2)a + (3/2-a)c - (4-2a)b", Wf - Ufn/2 - (Q(3, 2)*a + (Q(3, 2) - a)*c - (4 - 2*a)*b))
ident("first: with b replaced by 4c: (3/2)a - (29/2-7a)c", (Q(3, 2)*a + (Q(3, 2) - a)*c - (4 - 2*a)*4*c) - (Q(3, 2)*a - (Q(29, 2) - 7*a)*c))
true("first: (3/2)(29/3) = 29/2", Q(3, 2)*Q(29, 3) == Q(29, 2))
true("first: (19/14)/(20/3) = 57/280", Q(19, 14)/Q(20, 3) == Q(57, 280))
true("first: 7 - 3/9 = 20/3", 7 - Q(3, 9) == Q(20, 3))
ident("first: 12-105c-432c^2 = 84(1+c) - 9(8+21c+48c^2)", 84*(1 + c) - 9*(8 + 21*c + 48*c**2) - (12 - 105*c - 432*c**2))

print("=== 9. from {0,2,3} to {0,2} ===")
ident("transfer: Q3 at {0,2} with p0=U/4, p2=V is U - 3V + UV/4", (4*p0 - (3 - p0)*p2).subs({p0: U/4, p2: V}) - (U - 3*V + U*V/4))
ident("transfer: W+3V-U = -2a+(5+2a)b-(18+2a)c", Wf + 3*(3*b - 7*c) - Ufn - (-2*a + (5 + 2*a)*b - (18 + 2*a)*c))
ident("transfer: 3[2a+(18+2a)c]/(5+2a) - 7c = [6a+(19-8a)c]/(5+2a)", 3*(2*a + (18 + 2*a)*c)/(5 + 2*a) - 7*c - (6*a + (19 - 8*a)*c)/(5 + 2*a))
x = sp.symbols('x', positive=True)
ident("transfer: V/(1-V) at V=6a/(5+2a) is 6a/(5-4a)", (x/(1 - x)).subs(x, 6*a/(5 + 2*a)) - 6*a/(5 - 4*a))
ident("transfer: odds of player 0: p0 = U/4 gives a' = U/(4-U)", (U/4)/(1 - U/4) - U/(4 - U))
f1 = 6*a/(5 - 4*a)*(4 - 7*a)/(7*a)
ident("transfer: branch a<=1/7: 6(4-7a)/(7(5-4a))", f1 - 6*(4 - 7*a)/(7*(5 - 4*a)))
ident("transfer: d/da (4-7a)/(5-4a) = -19/(5-4a)^2", sp.diff((4 - 7*a)/(5 - 4*a), a) + 19/(5 - 4*a)**2)
true("transfer: branch values at a=1/7 are 18/31", f1.subs(a, Q(1, 7)) == Q(18, 31) and (18*a/(5 - 4*a)).subs(a, Q(1, 7)) == Q(18, 31))
true("transfer: 18/31 > 24/47", Q(18, 31) > Q(24, 47))
ident("transfer: U - 7a = -(3-2a)c", Ufn - 7*a + (3 - 2*a)*c)

print("=== 10. the second {0,2,3} date ===")
WU = (4*p0 - (3 - p0)*p2) - p0*(4 - p3)/2
ident("second: W - U/2 = p0(2+p3/2) - (3-p0)p2", WU - (p0*(2 + p3/2) - (3 - p0)*p2))
ub = (Q(19, 14)/(4 - t))*(2 + t/2 + 4*t/(1 + 7*t)) - 12*t/(1 + 7*t)
ident("second: 28(4-t)(1+7t) * bound = 76-641t+469t^2", sp.cancel(28*(4 - t)*(1 + 7*t)*ub) - (76 - 641*t + 469*t**2))
q1 = (76 - 641*t + 469*t**2).subs(t, Q(3, 20)); q2 = (76 - 641*t + 469*t**2).subs(t, Q(4, 7))
print("      76-641t+469t^2 at 3/20 and 4/7:", q1, q2)
true("second: values -3839/400 and -6720/49", q1 == Q(-3839, 400) and q2 == Q(-6720, 49))
true("second: (19/14)/(4-3/20) = 190/539 < 9/25", Q(19, 14)/(4 - Q(3, 20)) == Q(190, 539) and Q(190, 539) < Q(9, 25))
true("second: (2+3/40)/(3-9/25) = 2075/2640", (2 + Q(3, 40))/(3 - Q(9, 25)) == Q(2075, 2640))
true("second: (41/80)(2075/2640) = 85075/211200", Q(41, 80)*Q(2075, 2640) == Q(85075, 211200))
true("second: 1 + 7*(3/20) = 41/20, and (41/20)/4 = 41/80", 1 + 7*Q(3, 20) == Q(41, 20) and Q(41, 20)/4 == Q(41, 80))
nb = -2 + 3*Q(34, 25)*Q(85075, 211200) + Q(11, 25)*Q(2075, 2640)
print("      -2 + 3(34/25)(85075/211200) + (11/25)(2075/2640) =", nb)
true("second: that bound equals -56350/5280000 = -1127/105600 < 0", nb == Q(-56350, 5280000) and nb == Q(-1127, 105600) and nb < 0)
Nn = -2*p0 - p2 + 3*p3 + 4*p0*p2 + 3*p0*p3 - 3*p0*p2*p3
ident("second: N = -2p0 - p2(1-4p0) + 3p3(1+p0) - 3p0p2p3", Nn - (-2*p0 - p2*(1 - 4*p0) + 3*p3*(1 + p0) - 3*p0*p2*p3))
true("second: 4*(9/25) - 1 = 11/25 and 1 + 9/25 = 34/25", 4*Q(9, 25) - 1 == Q(11, 25) and 1 + Q(9, 25) == Q(34, 25))
true("second: (3/20)/(1-3/20) = 3/17 < 5/28", Q(3, 20)/(1 - Q(3, 20)) == Q(3, 17) and Q(3, 17) < Q(5, 28))
true("second: (20/17)(85075/211200) < 1", Q(20, 17)*Q(85075, 211200) < 1)
ident("second: Y = F + (1-h)X for inactive player 1: D1*Y1 = B1 + X1 in probabilities",
      sp.simplify((at(B[1], s=0)/at(D[1], s=0)).subs({a: p0/(1 - p0), b: p2/(1 - p2), c: p3/(1 - p3)}) - Nn))
ident("second: 1/D1 = (1-p0)(1-p2)(1-p3)", sp.simplify((1/at(D[1], s=0)).subs({a: p0/(1 - p0), b: p2/(1 - p2), c: p3/(1 - p3)}) - (1 - p0)*(1 - p2)*(1 - p3)))
# A0 > 0 iff b > 4c/(1+4c); V > 0 iff p2 > 4t/(1+7t)
ident("second: V = (1+7t)p2 - 4t", (p2 - p3*(4 - 7*p2)) - ((1 + 7*p3)*p2 - 4*p3))
ident("second: 12c/(1+4c) - 7c = c(5-28c)/(1+4c)", 12*c/(1 + 4*c) - 7*c - c*(5 - 28*c)/(1 + 4*c))

print("=== 11. the recursion used in the cover ===")
ident("cover: bound of t: (5/4)*((7/6)U - W)/(5/2) = ((7/6)U - W)/2", Q(5, 4)*((Q(7, 6)*U - W)/Q(5, 2)) - (Q(7, 6)*U - W)/2)
true("cover: 4/(4 - 4/7) = 7/6", 4/(4 - Q(4, 7)) == Q(7, 6))
ident("cover: (4p0 - W) = (3-p0) p2 when W = 4p0-(3-p0)p2", (4*p0 - (4*p0 - (3 - p0)*p2)) - (3 - p0)*p2)
# normalization by rho: coefficients of the quadratic in r = t/rho
rho, g_, r_, u_, v_, w_ = sp.symbols('rho g r u v w', positive=True)
Pn = (Cc + Gc*t + Kc*t**2).subs({U: rho*u_, V: rho*v_, W: rho*w_, t: rho*r_})
ident("cover: P(rho r)/rho = [4u-(12-U)v-4w] + G r + (K rho) r^2",
      sp.expand(Pn/rho) - sp.expand((4*u_ - (12 - rho*u_)*v_ - 4*w_) + (32*rho*u_ + 3*rho*v_ - 48 - 27*rho*w_)*r_ + (12 + 7*rho*w_)*rho*r_**2))
cc = rho*g_
ident("cover: q_1/rho", sp.cancel((29*cc - 76*cc**2 + rho*(2 - 56*cc - 208*cc**2))/(5*(1 + 4*cc))/rho) - sp.cancel((g_*(29 - 76*cc) + 2 - 56*cc - 208*cc**2)/(5*(1 + 4*cc))))
ident("cover: V_1/rho", sp.cancel(cc*(5 - 28*cc)/(1 + 4*cc)/rho) - sp.cancel(g_*(5 - 28*cc)/(1 + 4*cc)))
ident("cover: gate divided by rho", sp.expand((rho*(8 + 21*cc + 48*cc**2) - 84*cc*(1 + cc))/rho) - sp.expand(8 + 21*cc + 48*cc**2 - 84*g_*(1 + cc)))

print()
print("identities and exact comparisons passed: %d ; failed: %d" % (n_ok, n_fail))
print("ALL OK" if n_fail == 0 else "SOME FAILED")
