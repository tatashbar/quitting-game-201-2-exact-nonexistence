# Checks of Section A.8 (accumulation points with a nonzero value): exact checks of every formula printed there.
# Uses appendix_polys.py (payoff table of the paper). Run:  python3 -I check_appendixA_A8_nonzero.py
# Exact arithmetic only (sympy rationals). No sampling.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from appendix_polys import R, A_odds, B_odds, H_odds, D_odds, Q_prob, F_prob, score_odds, a, s, b, c, p0, p1, p2, p3

Q = sp.Rational
NFAIL = 0
OUT = []
Z = [a, s, b, c]
P = [p0, p1, p2, p3]

def say(*x):
    line = ' '.join(str(y) for y in x)
    print(line)
    OUT.append(line)

def ident(name, expr):
    global NFAIL
    e = sp.simplify(sp.together(sp.expand(expr)))
    ok = (e == 0)
    if not ok:
        NFAIL += 1
    say(('OK    ' if ok else 'FAIL  ') + name + ('' if ok else '   residual ' + str(e)))

def truth(name, cond):
    global NFAIL
    ok = bool(cond)
    if not ok:
        NFAIL += 1
    say(('OK    ' if ok else 'FAIL  ') + name)

def ro(expr, act):
    """odds of the players outside act put equal to zero."""
    return sp.expand(expr.subs({Z[j]: 0 for j in range(4) if j not in act}))

def rp(expr, act):
    return sp.expand(expr.subs({P[j]: 0 for j in range(4) if j not in act}))

H = [H_odds(i) for i in range(4)]
A = [A_odds(i) for i in range(4)]
B = [B_odds(i) for i in range(4)]
D = [D_odds(i) for i in range(4)]
Qp = [Q_prob(i) for i in range(4)]

say('=== 0. the polynomials H_i and Q_i of the setup section')
ident('H_0', H[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c))
ident('H_1', H[1] - (2*a*(b - 1) - c*(5 + a + 6*b + 8*a*b)))
ident('H_2', H[2] - (-7*a - 6*s + a*s + c*(3 - 2*a + 2*s - a*s)))
ident('H_3', H[3] - ((5 - 4*s)*a + 3*s - b*(4 - 2*a + 3*s - 4*a*s)))
ident('Q_0', Qp[0] - (4*p1 + p2 - 4*p3 - 3*p1*p2 + 4*p1*p3 + 7*p2*p3 - 9*p1*p2*p3))
ident('Q_1', Qp[1] - (-4*p0 - p2 - 2*p3 + 8*p0*p2 + 9*p0*p3 - p2*p3 - 13*p0*p2*p3))
ident('Q_2', Qp[2] - (-4*p0 - 3*p1 + 5*p0*p1 + p0*p3 + 7*p1*p3 - 8*p0*p1*p3))
ident('Q_3', Qp[3] - (4*p0 + p1 - 3*p2 - 9*p0*p1 + p0*p2 - p1*p2 + 9*p0*p1*p2))

say('=== 1. table of the marks: values of marked players at both ends')
# mark {0,1}
ident('{0,1}: Q_0 = 4 p_1', rp(Qp[0], [0, 1]) - 4*p1)
ident('{0,1}: Q_1 = -4 p_0', rp(Qp[1], [0, 1]) + 4*p0)
ident('{0,1}: H_0 = 5 s', ro(H[0], [0, 1]) - 5*s)
ident('{0,1}: H_1 = -2 a', ro(H[1], [0, 1]) + 2*a)
ident('{0,1}: H_3 = 5a + 3s - 4as', ro(H[3], [0, 1]) - (5*a + 3*s - 4*a*s))
# mark {0,2}
ident('{0,2}: Q_0 = p_2', rp(Qp[0], [0, 2]) - p2)
ident('{0,2}: Q_2 = -4 p_0', rp(Qp[2], [0, 2]) + 4*p0)
ident('{0,2}: H_0 = 3 b', ro(H[0], [0, 2]) - 3*b)
ident('{0,2}: H_2 = -7 a', ro(H[2], [0, 2]) + 7*a)
ident('{0,2}: H_1 = 2a(b-1)', ro(H[1], [0, 2]) - 2*a*(b - 1))
ident('{0,2}: H_3 = 5a - 4b + 2ab', ro(H[3], [0, 2]) - (5*a - 4*b + 2*a*b))
# mark {0,3}
ident('{0,3}: Q_0 = -4 p_3', rp(Qp[0], [0, 3]) + 4*p3)
ident('{0,3}: Q_3 = 4 p_0', rp(Qp[3], [0, 3]) - 4*p0)
ident('{0,3}: H_0 = -7 c', ro(H[0], [0, 3]) + 7*c)
ident('{0,3}: H_3 = 5 a', ro(H[3], [0, 3]) - 5*a)
ident('{0,3}, c=0: H_1 = -2a', ro(H[1], [0]) + 2*a)
ident('{0,3}, c=0: H_2 = -7a', ro(H[2], [0]) + 7*a)
# mark {1,3}
ident('{1,3}: Q_1 = -2 p_3', rp(Qp[1], [1, 3]) + 2*p3)
ident('{1,3}: Q_3 = p_1', rp(Qp[3], [1, 3]) - p1)
ident('{1,3}: H_1 = -5 c', ro(H[1], [1, 3]) + 5*c)
ident('{1,3}: H_3 = 3 s', ro(H[3], [1, 3]) - 3*s)
ident('{1,3}: H_0 = 5s - 7c + 6sc', ro(H[0], [1, 3]) - (5*s - 7*c + 6*s*c))
ident('{1,3}: H_2 = -6s + 3c + 2sc', ro(H[2], [1, 3]) - (-6*s + 3*c + 2*s*c))
# mark {0,1,3}
ident('{0,1,3}: H_1 = -2a - 5c - ac', ro(H[1], [0, 1, 3]) - (-2*a - 5*c - a*c))
ident('{0,1,3}: H_3 = 5a + 3s - 4as', ro(H[3], [0, 1, 3]) - (5*a + 3*s - 4*a*s))
ident('{0,1,3}: H_0 = 5s - 7c + 6sc', ro(H[0], [0, 1, 3]) - (5*s - 7*c + 6*s*c))
# mark {0,2,3}
ident('{0,2,3}: H_0 = 3b - 7c', ro(H[0], [0, 2, 3]) - (3*b - 7*c))
ident('{0,2,3}: H_2 = -7a + c(3 - 2a)', ro(H[2], [0, 2, 3]) - (-7*a + c*(3 - 2*a)))
ident('{0,2,3}: H_3 = 5a - b(4 - 2a)', ro(H[3], [0, 2, 3]) - (5*a - b*(4 - 2*a)))
ident('{0,2,3}: A_0 = b - 4c + 4bc', ro(A[0], [0, 2, 3]) - (b - 4*c + 4*b*c))
ident('{0,2,3}: A_3 = 4a - 3b + 2ab', ro(A[3], [0, 2, 3]) - (4*a - 3*b + 2*a*b))
ident('{0,2,3}: H_1 = 2a(b-1) - c(5+a+6b+8ab)', ro(H[1], [0, 2, 3]) - (2*a*(b - 1) - c*(5 + a + 6*b + 8*a*b)))
# mark {0,1,2}
ident('{0,1,2}: H_2 = -7a - 6s + as', ro(H[2], [0, 1, 2]) - (-7*a - 6*s + a*s))
ident('{0,1,2}: H_0 = 5s + 3b + 4sb', ro(H[0], [0, 1, 2]) - (5*s + 3*b + 4*s*b))
ident('{0,1,2}: A_0 = 4s + b + 2sb', ro(A[0], [0, 1, 2]) - (4*s + b + 2*s*b))
ident('{0,1,2}: H_1 = 2a(b-1)', ro(H[1], [0, 1, 2]) - 2*a*(b - 1))
# mark {1,2,3}
ident('{1,2,3}: H_1 = -5c - 6bc', ro(H[1], [1, 2, 3]) - (-5*c - 6*b*c))
ident('{1,2,3}: H_2 = -6s + 3c + 2sc', ro(H[2], [1, 2, 3]) - (-6*s + 3*c + 2*s*c))
ident('{1,2,3}: H_3 = 3s - 4b - 3sb', ro(H[3], [1, 2, 3]) - (3*s - 4*b - 3*s*b))
# no player 2: A_3, B_3
ident('b=0: A_3 = 4a(1-s) + s', ro(A[3], [0, 1, 3]) - (4*a*(1 - s) + s))
ident('b=0: B_3 = -a - 2s', ro(B[3], [0, 1, 3]) - (-a - 2*s))
ident('p_3=0: Q_0 = 4p_1 + p_2 - 3p_1p_2', rp(Qp[0], [0, 1, 2]) - (4*p1 + p2 - 3*p1*p2))
ident('p_3=0: Q_0 - (p_1+p_2) = 3p_1(1-p_2)', rp(Qp[0], [0, 1, 2]) - (p1 + p2) - 3*p1*(1 - p2))
# only one active player
truth('r({0}) = (0,-2,3,-1)', R[frozenset([0])] == (0, -2, 3, -1))
truth('r({3}) = (3,3,-3,0)', R[frozenset([3])] == (3, 3, -3, 0))
truth('r({2}) = (-2,-1,0,1)', R[frozenset([2])] == (-2, -1, 0, 1))
truth('only player 0 active: 2 W_2\' + 3 W_1\' = 2(-3) + 3(2) = 0', 2*(-R[frozenset([0])][2]) + 3*(-R[frozenset([0])][1]) == 0)
ident('only player 0 active, mark {0,2}: Q_3 = 4 p_0', rp(Qp[3], [0]) - 4*p0)
ident('only player 0 active: B_3 = -a', ro(B[3], [0]) + a)
ident('only player 0 active: D_3 = 1 + a', ro(D[3], [0]) - (1 + a))
ident('{0,2}: F_2 = p_0 (3 - 7 p_2)', rp(F_prob(2), [0, 2]) - p0*(3 - 7*p2))

say('=== 2. eliminations at the mark {0,2,3} (s = 0)')
h0, h2, h3 = ro(H[0], [0, 2, 3]), ro(H[2], [0, 2, 3]), ro(H[3], [0, 2, 3])
# (E1) H_0 = H_3 = 0
bb = Q(7, 3)*c
aa = 28*c/(15 + 14*c)
ident('(E1) b = 7c/3 solves H_0 = 0', h0.subs(b, bb))
ident('(E1) a = 28c/(15+14c) solves H_3 = 0', h3.subs({b: bb}).subs(a, aa))
ident('(E1) then H_2 = -c(151+14c)/(15+14c)', h2.subs({a: aa}) + c*(151 + 14*c)/(15 + 14*c))
ident('(E1) uniqueness: H_3 = a(5+2b) - 4b', h3 - (a*(5 + 2*b) - 4*b))
# (E2) H_0 = H_2 = 0
aa2 = 3*c/(7 + 2*c)
ident('(E2) a = 3c/(7+2c) solves H_2 = 0', h2.subs(a, aa2))
ident('(E2) uniqueness: H_2 = 3c - a(7+2c)', h2 - (3*c - a*(7 + 2*c)))
ident('(E2) then H_3 = -c(151+14c)/(3(7+2c))', h3.subs({a: aa2, b: bb}) + c*(151 + 14*c)/(3*(7 + 2*c)))
# (E3) H_2 = H_3 = 0
bb3 = 15*c/(28 + 2*c)
ident('(E3) b = 5a/(4-2a) with a = 3c/(7+2c) is 15c/(28+2c)', (5*aa2/(4 - 2*aa2)) - bb3)
ident('(E3) solves H_3 = 0', h3.subs({a: aa2, b: bb3}))
ident('(E3) then H_0 = -c(151+14c)/(28+2c)', h0.subs({b: bb3}) + c*(151 + 14*c)/(28 + 2*c))

say('=== 3. only player 2 active, X = (3b,0,0,0): Y = (r,-r,0,r), r = b/(1+b)')
r_ = b/(1 + b)
Xv = [3*b, 0, 0, 0]
for i, tgt in enumerate([r_, -r_, 0, r_]):
    Yi = (ro(B[i], [2]) + Xv[i]) / ro(D[i], [2])
    ident('Y_%d' % i, Yi - tgt)
truth('b <= 4/3 gives r <= 4/7', (Q(4, 3)/(1 + Q(4, 3))) == Q(4, 7))

say('=== 4. the strict predecessor: X = (r,-r,0,r), 0 < r <= 4/7')
r = sp.symbols('r', positive=True)
X = [r, -r, 0, r]
# one active player
for j in range(4):
    truth('support {%d}: H_%d = 0 identically' % (j, j), ro(H[j], [j]) == 0)
ident('support {2}: H_1 = 0', ro(H[1], [2]))
# {0,2}, {0,3}, {2,3}
ident('support {0,2}: H_2 = -7a', ro(H[2], [0, 2]) + 7*a)
ident('support {0,3}: H_0 = -7c', ro(H[0], [0, 3]) + 7*c)
ident('support {2,3}: H_2 = 3c', ro(H[2], [2, 3]) - 3*c)
# {0,2,3}
ident('support {0,2,3}: H_2 = 0 gives c = 7a/(3-2a)', h2.subs(c, 7*a/(3 - 2*a)))
truth('98/9 > 5', Q(98, 9) > 5)
# {0,1}
h3_01 = ro(H[3], [0, 1]).subs({a: r/2, s: r/5})
ident('support {0,1}: H_3 = 31r/10 - 2r^2/5', h3_01 - (Q(31, 10)*r - Q(2, 5)*r**2))
ident('support {0,1}: r - H_3 = -(r/10)(21 - 4r)', r - h3_01 + (r/10)*(21 - 4*r))
# {0,1,3}
s_a = (r - 5*a)/(3 - 4*a)
c_a = (r - 2*a)/(5 + a)
ident('support {0,1,3}: c(a) solves H_1 = -r', ro(H[1], [0, 1, 3]).subs(c, c_a) + r)
ident('support {0,1,3}: s(a) solves H_3 = r', ro(H[3], [0, 1, 3]).subs(s, s_a) - r)
N = sp.expand(sp.cancel((r - ro(H[0], [0, 1, 3]).subs({s: s_a, c: c_a})) * (3 - 4*a) * (5 + a)))
ident('support {0,1,3}: (3-4a)(5+a)(r - H_0) = r(11-6r) + a(83-8r) + a^2(21-4r)',
      N - (r*(11 - 6*r) + a*(83 - 8*r) + a**2*(21 - 4*r)))
truth('11 - 6r, 83 - 8r, 21 - 4r > 0 at r = 4/7', all(e.subs(r, Q(4, 7)) > 0 for e in [11 - 6*r, 83 - 8*r, 21 - 4*r]))
truth('r/2 <= 2/7 < 3/4', Q(4, 7)/2 == Q(2, 7) and Q(2, 7) < Q(3, 4))
# {1,3}
sv, cv = r/3, r/5
Dv = (1 + sv)*(1 + cv)
ident('support {1,3}: D = (3+r)(5+r)/15', Dv - (3 + r)*(5 + r)/15)
Y0 = (r + ro(B[0], [1, 3]).subs({s: sv, c: cv}))/Dv
Y2 = (0 + ro(B[2], [1, 3]).subs({s: sv, c: cv}))/Dv
Y1 = (-r + ro(B[1], [1, 3]).subs({s: sv, c: cv}))/(1 + cv)
Y3 = (r + ro(B[3], [1, 3]).subs({s: sv, c: cv}))/(1 + sv)
ident('support {1,3}: B_0 = -s + 3c - 2sc', ro(B[0], [1, 3]) - (-s + 3*c - 2*s*c))
ident('support {1,3}: B_2 = 3s - 3c + 2sc', ro(B[2], [1, 3]) - (3*s - 3*c + 2*s*c))
ident('support {1,3}: Y_0 = (19r - 2r^2)/((3+r)(5+r))', Y0 - (19*r - 2*r**2)/((3 + r)*(5 + r)))
ident('support {1,3}: Y_1 = -2r/(5+r)', Y1 + 2*r/(5 + r))
ident('support {1,3}: Y_2 = 2r/(5+r)', Y2 - 2*r/(5 + r))
ident('support {1,3}: Y_3 = r/(3+r)', Y3 - r/(3 + r))
ident('support {1,3}: H_0 = 4r/15 + 2r^2/5', ro(H[0], [1, 3]).subs({s: sv, c: cv}) - (Q(4, 15)*r + Q(2, 5)*r**2))
truth('t = 2r/(5+r) at r = 4/7 is 8/39 < 4/7', (2*r/(5 + r)).subs(r, Q(4, 7)) == Q(8, 39) and Q(8, 39) < Q(4, 7))
tt = 2*r/(5 + r)
E = Y2 - tt + Y3*(Q(3, 2) + 3*tt/26)
ident('E(Y) = w (3/2 + 3t/26)', E - (r/(3 + r))*(Q(3, 2) + 3*tt/26))
ident('Y_2 - 3t/5 = 2t/5', Y2 - Q(3, 5)*tt - Q(2, 5)*tt)

say('=== 5. the linear function ell(v) = -v_0 - v_2 - (21/10) v_3 on marks without player 1')
ell = [-1, 0, -1, -Q(21, 10)]
sig = ro(score_odds(ell), [0, 2, 3])
ident('score = -(9/10)a - b/10 + 3ab - (17/5)ac + (23/10)bc - (26/5)abc',
      sig - (-Q(9, 10)*a - b/10 + 3*a*b - Q(17, 5)*a*c + Q(23, 10)*b*c - Q(26, 5)*a*b*c))
ident('score + (39/50)a + b/125 = -3a(1/25 - b) - (23/10)b(1/25 - c) - (17/5)ac - (26/5)abc',
      sig + Q(39, 50)*a + b/125 - (-3*a*(Q(1, 25) - b) - Q(23, 10)*b*(Q(1, 25) - c) - Q(17, 5)*a*c - Q(26, 5)*a*b*c))
ellX = -h0 - h2 - Q(21, 10)*h3
ident('ell(X) at mark {0,2,3} = -(7/2)a + (27/5)b + 4c + 2ac - (21/5)ab',
      ellX - (-Q(7, 2)*a + Q(27, 5)*b + 4*c + 2*a*c - Q(21, 5)*a*b))
truth('7/2 + (21/5)/25 < 27/5 and 7/2 - 2/25 > 0', Q(7, 2) + Q(21, 5)/25 < Q(27, 5) and Q(7, 2) - Q(2, 25) > 0)
ident('{0,2,3}: H_0 - A_0 = (2-4c)b - 3c', h0 - ro(A[0], [0, 2, 3]) - ((2 - 4*c)*b - 3*c))
ident('(2-4c) 4c/(1+4c) - 3c = c(5-28c)/(1+4c)', (2 - 4*c)*4*c/(1 + 4*c) - 3*c - c*(5 - 28*c)/(1 + 4*c))
ident('{0,2,3}: H_3 - A_3 = a - b', h3 - ro(A[3], [0, 2, 3]) - (a - b))
ident('{0,2,3}: A_3 - a = 3(a-b) + 2ab', ro(A[3], [0, 2, 3]) - a - (3*(a - b) + 2*a*b))
truth('p <= 1/26 gives odds <= 1/25', Q(1, 26)/(1 - Q(1, 26)) == Q(1, 25))

say('=== 6. polynomials used in the lists of marks (cells that end at a given value)')
ident('{0,1}, a=0: H_3 = 3s', ro(H[3], [1]) - 3*s)
ident('{1,3}, c=0: H_0 = 5s', ro(H[0], [1]) - 5*s)
ident('b=0: H_1 = -2a - 5c - ac', ro(H[1], [0, 1, 3]) - (-2*a - 5*c - a*c))
ident('a=b=c=0: H_2 = -6s', ro(H[2], [1]) + 6*s)
ident('a=0: H_1 = -c(5+6b)', ro(H[1], [1, 2, 3]) + c*(5 + 6*b))
ident('a=c=s=0: H_3 = -4b', ro(H[3], [2]) + 4*b)
ident('c=0: -7a-5s - H_2 = s(1-a)', (-7*a - 5*s) - ro(H[2], [0, 1, 2]) - s*(1 - a))
ident('a=s=c=0: H_0 = 3b', ro(H[0], [2]) - 3*b)
ident('a=s=c=0: B = (-2b,-b,0,b)', sum(abs(ro(B[i], [2]) - e) for i, e in enumerate([-2*b, -b, 0, b])))
ident('c=0, sb=0: A_0 = 4s + b', ro(A[0], [0, 1, 2]) - 2*s*b - (4*s + b))
ident('c=0, sb=0: H_0 = 5s + 3b', ro(H[0], [0, 1, 2]) - 4*s*b - (5*s + 3*b))

say('=== 6b. two stages in numbers (fractions), from the table itself: appendix_polys.step and appendix_polys.Qnum')
from fractions import Fraction as Fr
from appendix_polys import step, Qnum
def stage_ok(p, X, support):
    Y = step(p, X)
    ok = True
    for i in range(4):
        q = Qnum(i, p)
        if i in support:
            ok = ok and (Y[i] == q)
        else:
            ok = ok and (Y[i] >= q)
    return ok, Y
for rr in [Fr(4, 7), Fr(1, 2), Fr(1, 10), Fr(1, 1000)]:
    sv_, cv_ = rr/3, rr/5
    pvec = [Fr(0), sv_/(1 + sv_), Fr(0), cv_/(1 + cv_)]
    ok, Y = stage_ok(pvec, [rr, -rr, Fr(0), rr], [1, 3])
    tgt = [(19*rr - 2*rr*rr)/((3 + rr)*(5 + rr)), -2*rr/(5 + rr), 2*rr/(5 + rr), rr/(3 + rr)]
    truth('r = %s: (p,X,Y) with support {1,3} is a stage and Y is the displayed vector' % rr, ok and Y == tgt)
    tt_ = -Y[1]
    truth('r = %s: Y_0>0, Y_3>0, 0<t<4/7, Y_2>3t/5, E>0' % rr,
          Y[0] > 0 and Y[3] > 0 and 0 < tt_ < Fr(4, 7) and Y[2] > Fr(3, 5)*tt_
          and Y[2] - tt_ + Y[3]*(Fr(3, 2) + 3*tt_/26) > 0)
for bb_ in [Fr(4, 3), Fr(1, 2), Fr(1, 50)]:
    pvec = [Fr(0), Fr(0), bb_/(1 + bb_), Fr(0)]
    ok, Y = stage_ok(pvec, [3*bb_, Fr(0), Fr(0), Fr(0)], [0, 2])
    rr = bb_/(1 + bb_)
    truth('b = %s: only player 2 active, X = (3b,0,0,0), mark {0,2}: stage with Y = (r,-r,0,r)' % bb_,
          ok and Y == [rr, -rr, Fr(0), rr])

say('=== 7. the tests of K_0 at dates with support {0,1} whose value is close to (3/2) t in coordinate 2')
tk = sp.symbols('tk', positive=True)
ident('(3/2)t - (3/5)t = (9/10)t', Q(3, 2)*tk - Q(3, 5)*tk - Q(9, 10)*tk)

say('')
say('FAILURES:', NFAIL)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_appendixA_A8_nonzero_out.txt'), 'w') as f:
    f.write('\n'.join(OUT) + '\n')
