# Checks of Section A.4 (the compact set K*): exact checks of every identity and inequality printed there.
# Uses appendix_polys.py (payoff table of the paper, exact). Run:  python3 -I check_appendixA_A4_compact.py
# Exact arithmetic only (sympy rationals / fractions). No sampling here.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import sympy as sp
from appendix_polys import R, A_odds, B_odds, H_odds, D_odds, Q_prob, F_prob, score_odds, a, s, b, c, p0, p1, p2, p3

Q = sp.Rational
NFAIL = 0
OUT = []

def say(*x):
    line = ' '.join(str(y) for y in x)
    print(line)
    OUT.append(line)

def ident(name, expr):
    """expr must be identically zero (rational function identity)."""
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

def restrict(expr, act):
    """put the odds of the players outside act equal to zero."""
    Z = [a, s, b, c]
    return sp.expand(expr.subs({Z[j]: 0 for j in range(4) if j not in act}))

def restrictp(expr, act):
    P = [p0, p1, p2, p3]
    return sp.expand(expr.subs({P[j]: 0 for j in range(4) if j not in act}))

H = [H_odds(i) for i in range(4)]
A = [A_odds(i) for i in range(4)]
B = [B_odds(i) for i in range(4)]
D = [D_odds(i) for i in range(4)]
Qp = [Q_prob(i) for i in range(4)]
Fp = [F_prob(i) for i in range(4)]
CAP = Q(37, 27)          # odds cap of players 2, 3:  p <= 37/64

say('=== 0. constants')
truth('37/64 in odds is 37/27', Q(37, 64) / (1 - Q(37, 64)) == CAP)
truth('4/7 < 37/64', Q(4, 7) < Q(37, 64))
truth('44*56 = 2464', 44 * 56 == 2464)
truth('1/2+1/2+37/64+37/64 = 69/32', Q(1, 2) * 2 + Q(37, 64) * 2 == Q(69, 32))
truth('(1/5)(3/7) = 3/35', Q(1, 5) * Q(3, 7) == Q(3, 35))
TK = 2 * 2464 + sp.log(Q(35, 3)) + 3 * Q(69, 32)
say('      T_K =', sp.N(TK, 12), ';  bound without exit stage =', sp.N(TK - Q(69, 32), 12))
# H_j with all other odds zero is zero; the same for a single other active player
for j in range(4):
    truth('H_%d vanishes when all odds vanish' % j, restrict(H[j], ()) == 0)

say('=== 1. Lemma f2:k:neg (a): a negative active coordinate at every support with two or more players')
ident('{0,1}: H_1 = -2a', restrict(H[1], (0, 1)) + 2 * a)
ident('{0,2}: H_2 = -7a', restrict(H[2], (0, 2)) + 7 * a)
ident('{0,3}: H_0 = -7c', restrict(H[0], (0, 3)) + 7 * c)
ident('{1,2}: H_2 = -6s', restrict(H[2], (1, 2)) + 6 * s)
ident('{1,3}: H_1 = -5c', restrict(H[1], (1, 3)) + 5 * c)
ident('{2,3}: H_3 = -4b', restrict(H[3], (2, 3)) + 4 * b)
ident('{0,1,2}: H_2 = -7a - s(6-a)', restrict(H[2], (0, 1, 2)) - (-7 * a - s * (6 - a)))
ident('{0,1,3}: H_1 = -2a-5c-ac', restrict(H[1], (0, 1, 3)) - (-2 * a - 5 * c - a * c))
ident('{1,2,3}: H_1 = -5c-6bc', restrict(H[1], (1, 2, 3)) - (-5 * c - 6 * b * c))
e023 = 3 * restrict(H[0], (0, 2, 3)) + 4 * restrict(H[2], (0, 2, 3)) + 3 * restrict(H[3], (0, 2, 3))
ident('{0,2,3}: 3H_0+4H_2+3H_3 = -13a-3b-9c-8ac+6ab', e023 - (-13 * a - 3 * b - 9 * c - 8 * a * c + 6 * a * b))
ident('{0,2,3}: = -(43/9)a - 6a(37/27-b) - 3b - 9c - 8ac',
      e023 - (-Q(43, 9) * a - 6 * a * (CAP - b) - 3 * b - 9 * c - 8 * a * c))
efull = sp.expand(H[1] + H[2])
ident('all four: H_1+H_2 printed form',
      efull - (-9 * a - 6 * s + a * s + 2 * a * b - 2 * c - 3 * a * c + 2 * s * c - 6 * b * c - 8 * a * b * c - a * s * c))
ident('all four: H_1+H_2 = -(169/27)a-(61/27)s-2c - s(1-a) - 2a(37/27-b) - 2s(37/27-c) - 3ac-6bc-8abc-asc',
      efull - (-Q(169, 27) * a - Q(61, 27) * s - 2 * c - s * (1 - a) - 2 * a * (CAP - b) - 2 * s * (CAP - c)
               - 3 * a * c - 6 * b * c - 8 * a * b * c - a * s * c))

say('=== 2. Lemma f2:k:neg (b): players 1 and 2 both active')
e12 = sp.expand(H[2] + Q(3, 5) * H[1])
ident('H_2+(3/5)H_1 printed form',
      e12 - (-7 * a - 6 * s + a * s - Q(6, 5) * a * (1 - b)
             + c * (-Q(13, 5) * a + 2 * s - a * s - Q(18, 5) * b - Q(24, 5) * a * b)))
ident('H_2+(3/5)H_1 = -(50/9)a-(88/27)s - a(1-s) - (6/5)a(37/27-b) - 2s(37/27-c) - c((13/5)a+as+(18/5)b+(24/5)ab)',
      e12 - (-Q(50, 9) * a - Q(88, 27) * s - a * (1 - s) - Q(6, 5) * a * (CAP - b) - 2 * s * (CAP - c)
             - c * (Q(13, 5) * a + a * s + Q(18, 5) * b + Q(24, 5) * a * b)))

say('=== 3. support {0,1}')
ident('X_1 = H_1 = -2a', restrict(H[1], (0, 1)) + 2 * a)
ident('X_0 = H_0 = 5s', restrict(H[0], (0, 1)) - 5 * s)
ident('H_3 = 5a+(3-4a)s', restrict(H[3], (0, 1)) - (5 * a + (3 - 4 * a) * s))
ident('Q_0 = 4p_1', restrictp(Qp[0], (0, 1)) - 4 * p1)
ident('Q_1 = -4p_0', restrictp(Qp[1], (0, 1)) + 4 * p0)
ident('Q_3 = 4p_0+p_1-9p_0p_1', restrictp(Qp[3], (0, 1)) - (4 * p0 + p1 - 9 * p0 * p1))
ident('Q_3 - p_1 = 9p_0(4/9-p_1)', (4 * p0 + p1 - 9 * p0 * p1) - p1 - 9 * p0 * (Q(4, 9) - p1))
# Y_2 = N_2 = (1-p0)(1-p1) X_2 + F_2 with F_2 the reward of 2 collected (player 2 not active)
F2_01 = restrictp(Fp[2], (0, 1))
ident('F_2 = 3p_0+3p_1-9p_0p_1', F2_01 - (3 * p0 + 3 * p1 - 9 * p0 * p1))
ident('B_2/D_2 in probabilities = F_2', (restrict(B[2], (0, 1)) / restrict(D[2], (0, 1))).subs(
    {a: p0 / (1 - p0), s: p1 / (1 - p1)}) - F2_01)
truth('a>3/4: (9/5)a+12/5 <= 4 gives a <= 8/9', sp.solve(sp.Eq(Q(9, 5) * a + Q(12, 5), 4), a) == [Q(8, 9)])
ident('5a+(3-4a)(4/5) = (9/5)a+12/5', 5 * a + (3 - 4 * a) * Q(4, 5) - (Q(9, 5) * a + Q(12, 5)))
truth('odds 8/9 is p_0 = 8/17, odds 4/5 is p_1 = 4/9', Q(8, 9) / (1 + Q(8, 9)) == Q(8, 17) and Q(4, 5) / (1 + Q(4, 5)) == Q(4, 9))
truth('odds 37/128 is p_0 = 37/165', Q(37, 128) / (1 + Q(37, 128)) == Q(37, 165))
X2 = sp.Symbol('X2', real=True)
tpr = 4 * p0                       # t'
wlow = 4 * p0 + p1 - 9 * p0 * p1   # lower bound for w'
# regular input: (1-p0)(1-p1) X_2 >= (1-p0)(1-p1) (3/5)(2a) = (6/5) p0 (1-p1)
Y2reg = Q(6, 5) * p0 * (1 - p1) + F2_01
ident('(1-p0)(1-p1)(3/5)(2a) = (6/5)p_0(1-p_1)', ((1 - p0) * (1 - p1) * Q(3, 5) * 2 * a).subs(a, p0 / (1 - p0)) - Q(6, 5) * p0 * (1 - p1))
reg = [Q(9, 5) * p0 + 3 * p1 - Q(51, 5) * p0 * p1,
       Q(121, 25) * p0 + 4 * p1 - Q(96, 5) * p0 * p1,
       Q(31, 5) * p0 + Q(9, 2) * p1 - Q(3021, 130) * p0 * p1]
ident('regular: Y_2-3t\'/5 bound', Y2reg - Q(3, 5) * tpr - reg[0])
ident('regular: Y_2+w\'-21t\'/25 bound', Y2reg + wlow - Q(21, 25) * tpr - reg[1])
ident('regular: E(Y) bound (with (3t\'/26)w\' >= (6/13)p_0p_1)', Y2reg - tpr + Q(3, 2) * wlow + Q(6, 13) * p0 * p1 - reg[2])
truth('-237/10+6/13 = -3021/130', -Q(237, 10) + Q(6, 13) == -Q(3021, 130))
vals = [e.subs({p0: Q(8, 17), p1: Q(4, 9)}) for e in reg]
say('      regular corner (8/17,4/9):', vals)
truth('regular corner values are 4/85, 152/3825, 38/663', vals == [Q(4, 85), Q(152, 3825), Q(38, 663)])
Y2ent = F2_01
ent = [Q(3, 5) * p0 + 3 * p1 - 9 * p0 * p1,
       Q(91, 25) * p0 + 4 * p1 - 18 * p0 * p1,
       5 * p0 + Q(9, 2) * p1 - Q(45, 2) * p0 * p1]
ident('entry: Y_2-3t\'/5', Y2ent - Q(3, 5) * tpr - ent[0])
ident('entry: Y_2+w\'-21t\'/25 bound', Y2ent + wlow - Q(21, 25) * tpr - ent[1])
ident('entry: E(Y) bound', Y2ent - tpr + Q(3, 2) * wlow - ent[2])
vals = [e.subs({p0: Q(37, 165), p1: Q(4, 9)}) for e in ent]
say('      entry corner (37/165,4/9):', vals)
truth('entry corner values are 157/275, 9901/12375, 29/33', vals == [Q(157, 275), Q(9901, 12375), Q(29, 33)])
for e in reg + ent:
    P = sp.Poly(e, p0, p1)
    truth('   bilinear with nonnegative linear coefficients: ' + str(e),
          P.coeff_monomial(p0) >= 0 and P.coeff_monomial(p1) >= 0 and P.total_degree() == 2
          and P.coeff_monomial(p0**2) == 0 and P.coeff_monomial(p1**2) == 0)

say('=== 4. support {1,3}')
ident('X_1 = -5c', restrict(H[1], (1, 3)) + 5 * c)
ident('X_3 = 3s', restrict(H[3], (1, 3)) - 3 * s)
ident('Q_1 = -2p_3', restrictp(Qp[1], (1, 3)) + 2 * p3)
ident('Q_3 = p_1', restrictp(Qp[3], (1, 3)) - p1)
ident('Q_0 = 4p_1-4p_3+4p_1p_3', restrictp(Qp[0], (1, 3)) - (4 * p1 - 4 * p3 + 4 * p1 * p3))
F0_13 = restrictp(Fp[0], (1, 3))
F2_13 = restrictp(Fp[2], (1, 3))
ident('F_0 = -p_1+3p_3-4p_1p_3', F0_13 - (-p1 + 3 * p3 - 4 * p1 * p3))
ident('F_2 = 3p_1-3p_3+2p_1p_3', F2_13 - (3 * p1 - 3 * p3 + 2 * p1 * p3))
q = (1 - p1) * (1 - p3)
tt = 5 * p3 / (1 - p3)      # t = 5c
ww = 3 * p1 / (1 - p1)      # w = 3s
Y2 = q * X2 + F2_13
ident('Y_2 - t\' = q(X_2-t+w)', Y2 - 2 * p3 - q * (X2 - tt + ww))
EX = X2 - tt + ww * (Q(3, 2) + 3 * tt / 26)
EY = Y2 - 2 * p3 + p1 * (Q(3, 2) + 3 * (2 * p3) / 26)
ident('E(Y) = qE(X)', EY - q * EX)
ident('q w = 3p_1(1-p_3)', q * ww - 3 * p1 * (1 - p3))
ident('q t w = 15 p_1 p_3', q * tt * ww - 15 * p1 * p3)
ident('q t = 5p_3(1-p_1)', q * tt - 5 * p3 * (1 - p1))
ident('q(w-t) = 3p_1-5p_3+2p_1p_3', q * (ww - tt) - (3 * p1 - 5 * p3 + 2 * p1 * p3))
ident('q(w/2+3tw/26) = (3/2)p_1(1-p_3)+(45/26)p_1p_3 = (3/2)p_1+(3/13)p_1p_3 = w\'(3/2+3t\'/26)',
      q * (ww / 2 + 3 * tt * ww / 26) - p1 * (Q(3, 2) + 3 * (2 * p3) / 26))
ident('   middle forms agree', Q(3, 2) * p1 * (1 - p3) + Q(45, 26) * p1 * p3 - (Q(3, 2) * p1 + Q(3, 13) * p1 * p3))
# Y_0 > 0: both bounds <= 0 would give 3p_3/(1+4p_3) <= p_1 <= p_3/(1+p_3)
ident('3(1+p_3)-(1+4p_3) = 2-p_3', 3 * (1 + p3) - (1 + 4 * p3) - (2 - p3))
tsym, wsym = sp.symbols('t w', positive=True)
ident('t\' = 2t/(t+5)', (2 * p3).subs(p3, (tsym / 5) / (1 + tsym / 5)) - 2 * tsym / (tsym + 5))
ident('4/7 - 2t/(t+5) = 10(2-t)/(7(t+5))', Q(4, 7) - 2 * tsym / (tsym + 5) - 10 * (2 - tsym) / (7 * (tsym + 5)))
ident('Y_2-3t\'/5 = q(X_2+w-t)+(4/5)p_3', Y2 - Q(3, 5) * 2 * p3 - (q * (X2 + ww - tt) + Q(4, 5) * p3))
ident('-(4/25) q t + (4/5)p_3 = (4/5)p_1p_3', -Q(4, 25) * q * tt + Q(4, 5) * p3 - Q(4, 5) * p1 * p3)
ident('w\'/t\' = (w/t)(t+5)/(2(w+3))',
      (p1 / (2 * p3)).subs({p1: (wsym / 3) / (1 + wsym / 3), p3: (tsym / 5) / (1 + tsym / 5)})
      - (wsym / tsym) * (tsym + 5) / (2 * (wsym + 3)))
truth('1-(6/25)(3/2+(3/26)(4/7)) = 284/455 > 3/5',
      1 - Q(6, 25) * (Q(3, 2) + Q(3, 26) * Q(4, 7)) == Q(284, 455) and Q(284, 455) > Q(3, 5))
truth('21/25-3/5 = 6/25', Q(21, 25) - Q(3, 5) == Q(6, 25))

say('=== 5. support {0,1,3}, input X_2 >= 3t/5')
t013 = -restrict(H[1], (0, 1, 3))
ident('t = 2a+(5+a)c', t013 - (2 * a + (5 + a) * c))
ident('X_0 = (5+6c)s-7c', restrict(H[0], (0, 1, 3)) - ((5 + 6 * c) * s - 7 * c))
ident('X_3 = 5a+(3-4a)s', restrict(H[3], (0, 1, 3)) - (5 * a + (3 - 4 * a) * s))
ident('(2/5)(1-a)(5+a) - (2-2a) = (2/5)a(1-a)', Q(2, 5) * (1 - a) * (5 + a) - (2 - 2 * a) - Q(2, 5) * a * (1 - a))
truth('7/(5+6c) >= 35/37 at c = 2/5', Q(7) / (5 + 6 * Q(2, 5)) == Q(35, 37))
ident('(4/5+(11/25)c)(5+6c)-(4+7c) = (66/25)c^2', (Q(4, 5) + Q(11, 25) * c) * (5 + 6 * c) - (4 + 7 * c) - Q(66, 25) * c**2)
ident('4/5+(11/25)(2/5)(1-a) = 122/125-(22/125)a', Q(4, 5) + Q(11, 25) * Q(2, 5) * (1 - a) - (Q(122, 125) - Q(22, 125) * a))
ident('5a+(3-4a)(122/125-(22/125)a) = (366+71a+88a^2)/125',
      5 * a + (3 - 4 * a) * (Q(122, 125) - Q(22, 125) * a) - (366 + 71 * a + 88 * a**2) / 125)
v = ((366 + 71 * a + 88 * a**2) / 125).subs(a, Q(9, 10))
truth('(366+71a+88a^2)/125 at a=9/10 is 25059/6250 > 4', v == Q(25059, 6250) and v > 4)
ident('A_0 = 4[s(1+c)-c]', restrict(A[0], (0, 1, 3)) - 4 * (s * (1 + c) - c))
ident('7(1+c)-(5+6c) = 2+c', 7 * (1 + c) - (5 + 6 * c) - (2 + c))
ident('A_3 = 4a(1-s)+s', restrict(A[3], (0, 1, 3)) - (4 * a * (1 - s) + s))
ident('-A_1 = 4a+2c-3ac', -restrict(A[1], (0, 1, 3)) - (4 * a + 2 * c - 3 * a * c))
B2_013 = restrict(B[2], (0, 1, 3))
ident('B_2 = 3a+3s-3c-3as-ac+2sc-asc', B2_013 - (3 * a + 3 * s - 3 * c - 3 * a * s - a * c + 2 * s * c - a * s * c))
d = (1 + a) * (1 + s) * (1 + c)
tp = (4 * a + 2 * c - 3 * a * c) / ((1 + a) * (1 + c))
wp = (4 * a * (1 - s) + s) / ((1 + a) * (1 + s))
G = Q(9, 5) * a + (3 - Q(27, 5) * a) * s + c * (-Q(6, 5) + Q(7, 5) * a + Q(4, 5) * s * (1 + a))
J = 121 * a + (100 - 259 * a) * s + c * (-42 + 153 * a + (33 - 62 * a) * s)
U = 62 * a + (45 - 130 * a) * s + c * (-20 + 86 * a + (15 - 40 * a) * s)
Y2 = (X2 + B2_013) / d
ident('d(Y_2-3t\'/5) = (X_2-3t/5) + G', d * (Y2 - Q(3, 5) * tp) - ((X2 - Q(3, 5) * t013) + G))
ident('25d(Y_2+w\'-21t\'/25) = 25(X_2-3t/5) + J', 25 * d * (Y2 + wp - Q(21, 25) * tp) - (25 * (X2 - Q(3, 5) * t013) + J))
ident('10d(Y_2+(3/2)w\'-t\') = 10(X_2-3t/5) + U', 10 * d * (Y2 + Q(3, 2) * wp - tp) - (10 * (X2 - Q(3, 5) * t013) + U))
# G
G0 = sp.expand(G - Q(4, 5) * s * c * (1 + a))
ident('G case a<=5/9: G0 - [(293/925)a+(303/185)c] = (3-27a/5)(s-35c/37) + (686/185)a(2/5-c)',
      G0 - (Q(293, 925) * a + Q(303, 185) * c) - ((3 - Q(27, 5) * a) * (s - Q(35, 37) * c) + Q(686, 185) * a * (Q(2, 5) - c)))
gB = Q(12, 5) - Q(63, 25) * a + c * (Q(3, 25) - Q(122, 125) * a)
ident('G case a>=5/9: G0 - gB = (27a/5-3)(4/5+11c/25-s)', G0 - gB - (Q(27, 5) * a - 3) * (Q(4, 5) + Q(11, 25) * c - s))
gC = Q(306, 125) - Q(1849, 625) * a + Q(244, 625) * a**2
ident('gB - gC = (122a/125-3/25)((2/5)(1-a)-c)', gB - gC - (Q(122, 125) * a - Q(3, 25)) * (Q(2, 5) * (1 - a) - c))
truth('122a/125-3/25 > 0 at a = 5/9', Q(122, 125) * Q(5, 9) - Q(3, 25) > 0)
truth('gC decreasing on [0,9/10]: derivative at 9/10 negative', sp.diff(gC, a).subs(a, Q(9, 10)) < 0 and sp.diff(gC, a, 2) > 0)
say('      gC(9/10) =', gC.subs(a, Q(9, 10)))
truth('gC(9/10) = 3177/31250 > 0', gC.subs(a, Q(9, 10)) == Q(3177, 31250) and Q(3177, 31250) > 0)
# J
ident('J case a<=1/5: J - 121a - c[153a+(33-62a)s] - (s-35c/37)(100-259a) - c[(35/37)(100-259a)-42] = 0',
      J - 121 * a - c * (153 * a + (33 - 62 * a) * s) - (s - Q(35, 37) * c) * (100 - 259 * a)
      - c * (Q(35, 37) * (100 - 259 * a) - 42))
truth('(35/37)(100-259/5)-42 = 133/37 >= 0', Q(35, 37) * (100 - Q(259, 5)) - 42 == Q(133, 37))
truth('J case 1/5<=a<=2/5: 121/5 - 18/5 - 84/5 = 19/5 > 0; 100-259(2/5) = -18/5; 33-62(2/5) > 0',
      Q(121, 5) - Q(18, 5) - Q(84, 5) == Q(19, 5) and 100 - 259 * Q(2, 5) == -Q(18, 5) and 33 - 62 * Q(2, 5) > 0)
jB = 80 - Q(431, 5) * a + c * (2 + Q(976, 25) * a + (33 - 62 * a) * s)
ident('J case a>=2/5: J - jB = (259a-100)(4/5+11c/25-s)', J - jB - (259 * a - 100) * (Q(4, 5) + Q(11, 25) * c - s))
truth('80-(431/5)(9/10) = 121/50 > 0;  2+(976/25)a+33-62a = 35-(574/25)a > 0 at a=9/10',
      80 - Q(431, 5) * Q(9, 10) == Q(121, 50) and 35 - Q(574, 25) * Q(9, 10) > 0
      and sp.expand(2 + Q(976, 25) * a + 33 - 62 * a - (35 - Q(574, 25) * a)) == 0)
# U
ident('U case a<=3/20: U - 62a - c[86a+(15-40a)s] - (s-35c/37)(45-130a) - c[(35/37)(45-130a)-20] = 0',
      U - 62 * a - c * (86 * a + (15 - 40 * a) * s) - (s - Q(35, 37) * c) * (45 - 130 * a)
      - c * (Q(35, 37) * (45 - 130 * a) - 20))
truth('(35/37)(45-130(3/20))-20 = 305/74 >= 0', Q(35, 37) * (45 - 130 * Q(3, 20)) - 20 == Q(305, 74))
truth('U middle cases: 62(3/20) = 93/10 > 8; 45-130(3/10) = 6 >= 0; 62(3/10) = 93/5 > 7+8; 45-130(2/5) = -7',
      62 * Q(3, 20) == Q(93, 10) and 45 - 130 * Q(3, 10) == 6 and 62 * Q(3, 10) == Q(93, 5) and 45 - 130 * Q(2, 5) == -7)
ident('86a+(15-40a) = 15+46a', 86 * a + 15 - 40 * a - (15 + 46 * a))
uB = 36 - 42 * a + c * (-Q(1, 5) + Q(144, 5) * a + (15 - 40 * a) * s)
ident('U case a>=2/5: U - uB = (130a-45)(4/5+11c/25-s)', U - uB - (130 * a - 45) * (Q(4, 5) + Q(11, 25) * c - s))
ident('-1/5+(144/5)a+15-40a = 74/5-(56/5)a', -Q(1, 5) + Q(144, 5) * a + 15 - 40 * a - (Q(74, 5) - Q(56, 5) * a))
truth('-1/5+(144/5)(2/5) > 0 ; 74/5-(56/5)(9/10) > 0', -Q(1, 5) + Q(144, 5) * Q(2, 5) > 0 and Q(74, 5) - Q(56, 5) * Q(9, 10) > 0)
truth('36-42a >= 0 iff a <= 6/7; 36-42(9/10) = -9/5', sp.solve(sp.Eq(36 - 42 * a, 0), a) == [Q(6, 7)] and 36 - 42 * Q(9, 10) == -Q(9, 5))
ident('d tp/da numerator: (4-5c)', sp.diff(tp, a) - (4 - 5 * c) / ((1 + a)**2 * (1 + c)))
ident('d tp/dc numerator: (2-7a)', sp.diff(tp, c) - (2 - 7 * a) / ((1 + a) * (1 + c)**2))
truth('(2/5)(1-6/7) = 2/35', Q(2, 5) * (1 - Q(6, 7)) == Q(2, 35))
truth('t\' at (6/7,2/35) = 64/37 > 8/5', tp.subs({a: Q(6, 7), c: Q(2, 35)}) == Q(64, 37) and Q(64, 37) > Q(8, 5))
ident('4a(1-s)+s-1 = (4a-1)(1-s)', 4 * a * (1 - s) + s - 1 - (4 * a - 1) * (1 - s))
ident('d w\' = (1+c)(4a(1-s)+s)', d * wp - (1 + c) * (4 * a * (1 - s) + s))
truth('(3/26)(8/5) = 12/65 > 9/50', Q(3, 26) * Q(8, 5) == Q(12, 65) and Q(12, 65) > Q(9, 50))
truth('122/125 - (22/125)a < 1', Q(122, 125) < 1)

say('=== 6. support {0,1,3}, input in I_2')
truth('37/128 < 3/10 and 37/320 < 3/25', Q(37, 128) < Q(3, 10) and Q(37, 320) < Q(3, 25))
ident('X_0 - t = (5+6c)s - (2a+12c+ac)', restrict(H[0], (0, 1, 3)) - t013 - ((5 + 6 * c) * s - (2 * a + 12 * c + a * c)))
Ge = sp.expand(G - Q(3, 5) * t013)
Je = sp.expand(J - 15 * t013)
Ue = sp.expand(U - 6 * t013)
ident('G-(3/5)t', Ge - (Q(3, 5) * a + (3 - Q(27, 5) * a) * s + c * (-Q(21, 5) + Q(4, 5) * a) + Q(4, 5) * s * c * (1 + a)))
ident('J-15t', Je - (91 * a + (100 - 259 * a) * s + c * (-117 + 138 * a) + (33 - 62 * a) * s * c))
ident('U-6t', Ue - (50 * a + (45 - 130 * a) * s + c * (-50 + 80 * a) + (15 - 40 * a) * s * c))
truth('at a = 3/10: 3-27a/5, 100-259a, 45-130a, 33-62a, 15-40a are positive',
      all(x.subs(a, Q(3, 10)) > 0 for x in (3 - Q(27, 5) * a, 100 - 259 * a, 45 - 130 * a, 33 - 62 * a, 15 - 40 * a)))
polys = [9 * a - Q(54, 5) * a**2 + 15 * c - Q(126, 5) * c**2 - Q(286, 5) * a * c + Q(24, 5) * a * c**2,
         655 * a - 518 * a**2 + 615 * c - 702 * c**2 - 1872 * a * c + 828 * a * c**2,
         340 * a - 260 * a**2 + 290 * c - 300 * c**2 - 860 * a * c + 480 * a * c**2]
lin = [(Q(3, 5) * a + c * (-Q(21, 5) + Q(4, 5) * a), 3 - Q(27, 5) * a),
       (91 * a + c * (-117 + 138 * a), 100 - 259 * a),
       (50 * a + c * (-50 + 80 * a), 45 - 130 * a)]
claimed = [(Q(291, 125), Q(849, 250)), (Q(9682, 25), Q(6249, 25)), (Q(1052, 5), Q(125))]
for nm, (rest, cs), pol, cl in zip('GJU', lin, polys, claimed):
    ident('entry polynomial for ' + nm + ': (5+6c)*rest + coef_s*(2a+12c)', (5 + 6 * c) * rest + cs * (2 * a + 12 * c) - pol)
    P = sp.Poly(pol, a, c)
    k = -P.coeff_monomial(a * c)
    ca = P.coeff_monomial(a) + P.coeff_monomial(a**2) * Q(3, 10) - (k / 2) * Q(3, 25)
    cc = P.coeff_monomial(c) + P.coeff_monomial(c**2) * Q(3, 25) - (k / 2) * Q(3, 10)
    say('      remaining coefficients of a and c:', ca, cc, ' = ', float(ca), float(cc))
    truth('   they are the printed ones and positive', (ca, cc) == cl and ca > 0 and cc > 0)
    # the lower bound as an identity:  pol - ca*a - cc*c = nonnegative terms
    ident('   pol - ca*a - cc*c = -a2coef*a(3/10-a) - c2coef*c(3/25-c) + (k/2)a(3/25-c) + (k/2)c(3/10-a) + ac^2 term',
          pol - ca * a - cc * c - (-P.coeff_monomial(a**2) * a * (Q(3, 10) - a) - P.coeff_monomial(c**2) * c * (Q(3, 25) - c)
                                   + (k / 2) * a * (Q(3, 25) - c) + (k / 2) * c * (Q(3, 10) - a)
                                   + P.coeff_monomial(a * c**2) * a * c**2))
    truth('   signs: a^2 and c^2 coefficients negative, ac negative, ac^2 positive',
          P.coeff_monomial(a**2) < 0 and P.coeff_monomial(c**2) < 0 and k > 0 and P.coeff_monomial(a * c**2) > 0)

say('=== 7. predecessors')
def rr(S, i):
    return R[frozenset(S)][i]
neg = [(i, j) for j in range(4) for i in range(4) if i != j and rr((j,), i) < 0 and rr((i, j), i) < 0]
say('      pairs (i,j) with r_i({j}) < 0 and r_i({i,j}) < 0:', neg)
truth('they are (1,0) and (1,2)', sorted(neg) == [(1, 0), (1, 2)])
truth('r({0}) = (0,-2,3,-1), r_1({0,1}) = -4, r_3({0,3}) = 4', R[frozenset((0,))] == (0, -2, 3, -1) and rr((0, 1), 1) == -4 and rr((0, 3), 3) == 4)
truth('r({2}) = (-2,-1,0,1), r_0({0,2}) = 1, r_1({1,2}) = -1, r_3({2,3}) = -3',
      R[frozenset((2,))] == (-2, -1, 0, 1) and rr((0, 2), 0) == 1 and rr((1, 2), 1) == -1 and rr((2, 3), 3) == -3)
truth('r({3}) = (3,3,-3,0), r_2({2,3}) = 0', R[frozenset((3,))] == (3, 3, -3, 0) and rr((2, 3), 2) == 0)
truth('r({1}) = (-1,0,3,-2)', R[frozenset((1,))] == (-1, 0, 3, -2))
# one active player j: for i != j, H_i = (r_i({i,j}) - r_i({j})) w_j and Q_i = p_j r_i({i,j}), N_i = (1-p_j)X_i + p_j r_i({j})
Z = [a, s, b, c]
P = [p0, p1, p2, p3]
for j in range(4):
    for i in range(4):
        if i != j:
            ident('single %d: H_%d = (r_%d({%d,%d})-r_%d({%d})) w_%d' % (j, i, i, i, j, i, j, j),
                  restrict(H[i], (j,)) - (rr((i, j), i) - rr((j,), i)) * Z[j])
            ident('single %d: Q_%d = p_%d r_%d({%d,%d})' % (j, i, j, i, i, j), restrictp(Qp[i], (j,)) - P[j] * rr((i, j), i))
            ident('single %d: F_%d = p_%d r_%d({%d})' % (j, i, j, i, j), restrictp(Fp[i], (j,)) - P[j] * rr((j,), i))
# single 0 from signed K_0 (X_0 = 0): the three guards
tq, pp, X2s, ts = sp.symbols('tq pp X2s ts')
ident('single 0: Y_2-3t\'/5 = (1-p)(X_2-3t/5)+9p/5',
      ((1 - pp) * X2s + 3 * pp) - Q(3, 5) * ((1 - pp) * ts + 2 * pp) - ((1 - pp) * (X2s - Q(3, 5) * ts) + Q(9, 5) * pp))
truth('3/5-1+3/2 = 11/10 and 3/5+1 = 8/5 >= 21/25', Q(3, 5) - 1 + Q(3, 2) == Q(11, 10) and Q(8, 5) >= Q(21, 25))
truth('single 0 from O: 3p >= (3/5)(2p); 3p-2p+(3/2)4p >= 0; 3p+4p >= (21/25) 2p', 3 >= Q(6, 5) and 3 - 2 + 6 >= 0 and 7 >= Q(42, 25))
# {1,2,3} at I_2
ident('{1,2,3}: H_2 = -6s+3c+2sc', restrict(H[2], (1, 2, 3)) - (-6 * s + 3 * c + 2 * s * c))
ident('{1,2,3}: H_3 = 3s-b(4+3s)', restrict(H[3], (1, 2, 3)) - (3 * s - b * (4 + 3 * s)))
ident('5c - 9c/(6-2c) = c(21-10c)/(6-2c)', 5 * c - 9 * c / (6 - 2 * c) - c * (21 - 10 * c) / (6 - 2 * c))
truth('37/64 / 5 = 37/320', Q(37, 64) / 5 == Q(37, 320))
# all four at I_2
ident('all four: H_2 = -6(a+s)+5c - a(1-s) - c(2-2s) - c(2a+as)',
      H[2] - (-6 * (a + s) + 5 * c - a * (1 - s) - c * (2 - 2 * s) - c * (2 * a + a * s)))
ident('all four: -H_1 = 2a(1-b)+c(5+a+6b+8ab)', -H[1] - (2 * a * (1 - b) + c * (5 + a + 6 * b + 8 * a * b)))
ident('-H_1 - [-(20/27)a+5c] = 2a(37/27-b)+c(a+6b+8ab)', -H[1] - (-Q(20, 27) * a + 5 * c) - (2 * a * (CAP - b) + c * (a + 6 * b + 8 * a * b)))
truth('-(20/27)+6 = 142/27 > 5', -Q(20, 27) + 6 == Q(142, 27) and Q(142, 27) > 5)
ident('H_3 = (5-4s)a+3s-b(4-2a+3s-4as)', H[3] - ((5 - 4 * s) * a + 3 * s - b * (4 - 2 * a + 3 * s - 4 * a * s)))
cb = 4 - 2 * a + 3 * s - 4 * a * s
cor = [cb.subs({a: u, s: w_}) for u in (0, 1) for w_ in (0, 1)]
say('      4-2a+3s-4as at the corners of [0,1]^2:', cor)
truth('corner values 4, 7, 2, 1', cor == [4, 7, 2, 1])

say('=== 8. the potential Phi = V_0 + 2V_2 + 8V_3')
vec = (1, 0, 2, 8)
def phi(S):
    return sum(vec[i] * R[frozenset(S)][i] for i in range(4))
sc = {S: phi(S) for S in [(0,), (1,), (3,), (0, 1), (0, 3), (1, 3), (0, 1, 3)]}
say('      Phi(r(S)):', sc)
truth('scores -2, -11, -3, -2, 26, 10, -30', [sc[k] for k in [(0,), (1,), (3,), (0, 1), (0, 3), (1, 3), (0, 1, 3)]] == [-2, -11, -3, -2, 26, 10, -30])
eprob = sum(vec[i] * Fp[i] for i in range(4))
ident('e at {0}: -2p_0', restrictp(eprob, (0,)) + 2 * p0)
ident('e at {3}: -3p_3', restrictp(eprob, (3,)) + 3 * p3)
ident('e at {0,1}: -2p_0-11p_1+11p_0p_1', restrictp(eprob, (0, 1)) - (-2 * p0 - 11 * p1 + 11 * p0 * p1))
ident('   = -2p_0-(11/2)p_1-11p_1(1/2-p_0)', (-2 * p0 - 11 * p1 + 11 * p0 * p1) - (-2 * p0 - Q(11, 2) * p1 - 11 * p1 * (Q(1, 2) - p0)))
ident('e at {1,3}: -11p_1-3p_3+24p_1p_3', restrictp(eprob, (1, 3)) - (-11 * p1 - 3 * p3 + 24 * p1 * p3))
ident('   = -(29/7)p_1-3p_3-24p_1(2/7-p_3)', (-11 * p1 - 3 * p3 + 24 * p1 * p3) - (-Q(29, 7) * p1 - 3 * p3 - 24 * p1 * (Q(2, 7) - p3)))
truth('odds 2/5 is probability 2/7', Q(2, 5) / (1 + Q(2, 5)) == Q(2, 7))
Rr = restrict(score_odds(vec), (0, 1, 3))
ident('R at {0,1,3}', Rr - (-2 * a - 11 * s - 3 * c - 2 * a * s + 26 * a * c + 10 * s * c - 30 * a * s * c))
ident('e = R/D at {0,1,3}', restrictp(eprob, (0, 1, 3)).subs({p0: a / (1 + a), p1: s / (1 + s), p3: c / (1 + c)}) - Rr / ((1 + a) * (1 + s) * (1 + c)))
ident('R+(a+s+c)/10 - [-(19/10)a + c(26a-1744/185)] = -(69/10)(s-35c/37) - s(10(2/5-c)+2a+30ac)',
      Rr + (a + s + c) / 10 - (-Q(19, 10) * a + c * (26 * a - Q(1744, 185)))
      - (-Q(69, 10) * (s - Q(35, 37) * c) - s * (10 * (Q(2, 5) - c) + 2 * a + 30 * a * c)))
truth('29/10+(69/10)(35/37) = 1744/185', Q(29, 10) + Q(69, 10) * Q(35, 37) == Q(1744, 185))
quad = sp.expand(1850 * (-Q(19, 10) * a + Q(2, 5) * (1 - a) * (26 * a - Q(1744, 185))))
ident('1850[-(19/10)a+(2/5)(1-a)(26a-1744/185)] = -19240a^2+22701a-6976', quad - (-19240 * a**2 + 22701 * a - 6976))
truth('discriminant = -21537559 < 0', sp.discriminant(quad, a) == -21537559)
truth('(1+1)(1+1)(1+2/5) = 28/5 and 10*28/5 = 56', 2 * 2 * Q(7, 5) == Q(28, 5) and 10 * Q(28, 5) == 56)
truth('Phi <= 4+2*4+8*4 = 44', 4 + 8 + 32 == 44)

say('=== 9. stages with one active player and all values in O')
allowed = []
for i in range(4):
    for j in range(4):
        if i != j and rr((i, j), i) <= 0 and rr((i,), j) >= rr((i, j), j):
            allowed.append((i, j))
say('      changes i -> j (earlier -> later) with r_i({i,j}) <= 0 and r_j({i}) >= r_j({i,j}):', allowed)
truth('they are 1->2, 2->1, 2->3', sorted(allowed) == [(1, 2), (2, 1), (2, 3)])
truth('r_3({0}) = -1 ; r_0({1}) = -1, r_0({2}) = -2 ; r_2({3}) = -3',
      rr((0,), 3) == -1 and rr((1,), 0) == -1 and rr((2,), 0) == -2 and rr((3,), 2) == -3)

say('=== 10. the example of Remark f2:k:example')
from fractions import Fraction as Fr
from appendix_polys import step, Qnum
X = [Fr(1), Fr(0), Fr(4), Fr(0)]
p = [Fr(0), Fr(0), Fr(0), Fr(1, 10)]
Y = step(p, X)
say('      Y =', Y)
truth('Y = (6/5,3/10,33/10,0)', Y == [Fr(6, 5), Fr(3, 10), Fr(33, 10), Fr(0)])
truth('stage conditions: Y_i >= Q_i, equality for player 3', all(Y[i] >= Qnum(i, p) for i in range(4)) and Y[3] == Qnum(3, p))
truth('Q = (-2/5, -1/5, 0, 0)', [Qnum(i, p) for i in range(4)] == [Fr(-2, 5), Fr(-1, 5), Fr(0), Fr(0)])

say('')
say('NUMBER OF FAILED CHECKS:', NFAIL)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_appendixA_A4_compact_out.txt'), 'w') as f:
    f.write('\n'.join(OUT) + '\n')
