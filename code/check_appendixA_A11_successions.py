# Checks of Section A.11: exact checks (sympy, rationals) of every identity and numerical comparison printed there.
# Uses appendix_polys.py (payoff table of game 201/2).  Run:  python3 -I check_appendixA_A11_successions.py
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import appendix_polys
from appendix_polys import a, s, b, c, p0, p1, p2, p3

Rq = sp.Rational
res = []
def chk(name, cond):
    ok = bool(cond)
    res.append(ok)
    print(("OK    " if ok else "FAIL  ") + name, flush=True)
def zero(e):
    return sp.expand(e) == 0
def restrict(e, zero_vars):
    return sp.expand(e.subs({v: 0 for v in zero_vars}))

H = [appendix_polys.H_odds(i) for i in range(4)]
A = [appendix_polys.A_odds(i) for i in range(4)]
B = [appendix_polys.B_odds(i) for i in range(4)]
D = [appendix_polys.D_odds(i) for i in range(4)]
Q = [appendix_polys.Q_prob(i) for i in range(4)]
F = [appendix_polys.F_prob(i) for i in range(4)]
chk("table of appendix_polys agrees with the json file of the package", appendix_polys.check_json())

print("--- formulas for the supports without player 2 (Lemma f2:o:lem:formulas)")
# {0,1}
h = [restrict(x, [b, c]) for x in H]; q = [restrict(x, [p2, p3]) for x in Q]
chk("{0,1}: X0=5s, X1=-2a, H2=-7a-6s+as, H3=5a+3s-4as",
    zero(h[0]-5*s) and zero(h[1]+2*a) and zero(h[2]-(-7*a-6*s+a*s)) and zero(h[3]-(5*a+3*s-4*a*s)))
chk("{0,1}: Y0=4p1, Y1=-4p0, Q2=-4p0-3p1+5p0p1, Q3=4p0+p1-9p0p1",
    zero(q[0]-4*p1) and zero(q[1]+4*p0) and zero(q[2]-(-4*p0-3*p1+5*p0*p1)) and zero(q[3]-(4*p0+p1-9*p0*p1)))
# {0,3}
h = [restrict(x, [s, b]) for x in H]; q = [restrict(x, [p1, p2]) for x in Q]
chk("{0,3}: X0=-7c, X3=5a", zero(h[0]+7*c) and zero(h[3]-5*a))
chk("{0,3}: Y0=-4p3, Y3=4p0, Q2=-p0(4-p3)", zero(q[0]+4*p3) and zero(q[3]-4*p0) and zero(q[2]+p0*(4-p3)))
chk("{0,3}: B2=3a-3c-ac, D2=(1+a)(1+c)", zero(restrict(B[2], [s, b])-(3*a-3*c-a*c)) and zero(restrict(D[2], [s, b])-(1+a)*(1+c)))
# {1,3}
h = [restrict(x, [a, b]) for x in H]; q = [restrict(x, [p0, p2]) for x in Q]
chk("{1,3}: X1=-5c, X3=3s, H0=5s-7c+6sc, H2=-6s+3c+2sc",
    zero(h[1]+5*c) and zero(h[3]-3*s) and zero(h[0]-(5*s-7*c+6*s*c)) and zero(h[2]-(-6*s+3*c+2*s*c)))
chk("{1,3}: Y1=-2p3, Y3=p1, Q0=4(p1-p3+p1p3), Q2=-p1(3-7p3)",
    zero(q[1]+2*p3) and zero(q[3]-p1) and zero(q[0]-4*(p1-p3+p1*p3)) and zero(q[2]+p1*(3-7*p3)))
chk("{1,3}: A0=4(s-c+sc), B0=-s+3c-2sc, D0=(1+s)(1+c), A2=-3s+4sc, B2=3s-3c+2sc, D2=(1+s)(1+c)",
    zero(restrict(A[0], [a, b])-4*(s-c+s*c)) and zero(restrict(B[0], [a, b])-(-s+3*c-2*s*c))
    and zero(restrict(D[0], [a, b])-(1+s)*(1+c)) and zero(restrict(A[2], [a, b])-(-3*s+4*s*c))
    and zero(restrict(B[2], [a, b])-(3*s-3*c+2*s*c)) and zero(restrict(D[2], [a, b])-(1+s)*(1+c)))
# {0,1,3}
h = [restrict(x, [b]) for x in H]; q = [restrict(x, [p2]) for x in Q]
chk("{0,1,3}: X0=5s-(7-6s)c, X1=-2a-(5+a)c, X3=5a+3s-4as, H2=-7a-6s+as+c(3-2a+(2-a)s)",
    zero(h[0]-(5*s-(7-6*s)*c)) and zero(h[1]-(-2*a-(5+a)*c)) and zero(h[3]-(5*a+3*s-4*a*s))
    and zero(h[2]-(-7*a-6*s+a*s+c*(3-2*a+(2-a)*s))))
chk("{0,1,3}: Y0=4(p1-p3+p1p3), Y1=-4p0-2p3+9p0p3, Y3=4p0+p1-9p0p1",
    zero(q[0]-4*(p1-p3+p1*p3)) and zero(q[1]-(-4*p0-2*p3+9*p0*p3)) and zero(q[3]-(4*p0+p1-9*p0*p1)))
chk("{0,1,3}: Q2=(1-p3)(-4p0-3p1+5p0p1)+p3(-3p0+4p1-3p0p1)",
    zero(q[2]-((1-p3)*(-4*p0-3*p1+5*p0*p1)+p3*(-3*p0+4*p1-3*p0*p1))))
chk("{0,1,3}: A0=4(s-c+sc), D0=(1+s)(1+c), A3=4a+s-4as, D3=(1+a)(1+s)",
    zero(restrict(A[0], [b])-4*(s-c+s*c)) and zero(restrict(D[0], [b])-(1+s)*(1+c))
    and zero(restrict(A[3], [b])-(4*a+s-4*a*s)) and zero(restrict(D[3], [b])-(1+a)*(1+s)))
# expected rewards without player 2
f = [restrict(x, [p2]) for x in F]
F0 = -p1+3*p3+5*p0*p1-7*p0*p3-4*p1*p3+8*p0*p1*p3
F2 = 3*p0+3*p1-3*p3-9*p0*p1-p0*p3+2*p1*p3+4*p0*p1*p3
F3 = -p0-2*p1+3*p0*p1+5*p0*p3+3*p1*p3-12*p0*p1*p3
chk("p2=0: F0, F2, F3 as printed (eq. f2:o:eq:F)", zero(f[0]-F0) and zero(f[2]-F2) and zero(f[3]-F3))

print("--- Lemma f2:lem:R1")
chk("b=0: B3=-a-2s, D3=(1+a)(1+s)", zero(restrict(B[3], [b])+a+2*s) and zero(restrict(D[3], [b])-(1+a)*(1+s)))
chk("p2=0: Q3=4p0(1-2p1)+p1(1-p0)", zero(restrict(Q[3], [p2])-(4*p0*(1-2*p1)+p1*(1-p0))))
chk("b=0: H2-(3c-(29/3)a-6s) = a(8/3-2c)+s(a+c(2-a))",
    zero(restrict(H[2], [b])-(3*c-Rq(29, 3)*a-6*s)-(a*(Rq(8, 3)-2*c)+s*(a+c*(2-a)))))
chk("F2+3p3-3p0-5p1 = -2p1(1-p3)-p0p3-p0p1(9-4p3)", zero(F2+3*p3-3*p0-5*p1-(-2*p1*(1-p3)-p0*p3-p0*p1*(9-4*p3))))
chk("8+2*(29/3)=82/3, 8+12=20, 3+7/3=16/3, 16/3+82/3=98/3, 1+98/9=107/9, (1/2)*20=10<82/3",
    8+2*Rq(29, 3) == Rq(82, 3) and 3+Rq(7, 3) == Rq(16, 3) and Rq(16, 3)+Rq(82, 3) == Rq(98, 3)
    and 1+Rq(98, 9) == Rq(107, 9) and 10 < Rq(82, 3))

print("--- Lemma f2:lem:after01")
chk("{1,3} after {0,1}: 4(1+a)(5a+(3-4a)s)-4a-5s = 16a+20a^2+s(7-4a-16a^2)",
    zero(4*(1+a)*(5*a+(3-4*a)*s)-4*a-5*s-(16*a+20*a**2+s*(7-4*a-16*a**2))))
chk("7-4/5-16/25 > 0", 7-Rq(4, 5)-Rq(16, 25) > 0)
A_, S_, C_ = sp.symbols('A_ S_ C_')
chk("{0,1,3} after {0,1}: 4A+S-9AS = (4A+2C-9AC)+S-2C+9A(C-S)",
    zero(4*A_+S_-9*A_*S_-((4*A_+2*C_-9*A_*C_)+S_-2*C_+9*A_*(C_-S_))))
chk("S-2C+(3/2)(C-S) = -(S+C)/2 ; 3-4/5 = 11/5 > 5/4", zero(S_-2*C_+Rq(3, 2)*(C_-S_)+(S_+C_)/2) and 3-Rq(4, 5) == Rq(11, 5) and Rq(11, 5) > Rq(5, 4))

print("--- Lemma f2:o:lem:023to01")
h = [restrict(x, [s]) for x in H]
chk("{0,2,3}: X0=3b-7c, X2=-(7+2c)a+3c, X3=5a-(4-2a)b, H1=-2a+2ab-c(5+a+6b+8ab)",
    zero(h[0]-(3*b-7*c)) and zero(h[2]-(-(7+2*c)*a+3*c)) and zero(h[3]-(5*a-(4-2*a)*b))
    and zero(h[1]-(-2*a+2*a*b-c*(5+a+6*b+8*a*b))))
q01 = [restrict(x, [p2, p3]) for x in Q]
chk("{0,1}: -Q2-Q3 = (2+4p0)p1", zero(-q01[2]-q01[3]-(2+4*p0)*p1))
U = (7+2*c)*a-3*c; W = 5*a-(4-2*a)*b
chk("U-W = 2a+(4-2a)b-(3-2a)c", zero(U-W-(2*a+(4-2*a)*b-(3-2*a)*c)))
chk("2a+(4-2a)b-(3-2a)(3b/7) = 2a+2b+(5-8a)b/7", zero(2*a+(4-2*a)*b-(3-2*a)*3*b/7-(2*a+2*b+(5-8*a)*b/7)))
chk("2a+(5-8a)(4/3)/7 = (10a+20)/21 ; (2+4/6) = 8/3 ; (8/3)(3/4) = 2",
    zero(2*a+(5-8*a)*Rq(4, 3)/7-(10*a+20)/21) and 2+Rq(4, 6) == Rq(8, 3) and Rq(8, 3)*Rq(3, 4) == 2)

print("--- Lemma f2:lem:cone")
q023 = [restrict(x, [p1]) for x in Q]
chk("{0,2,3}: 7(-Y2)-6Y3 = p0(4-7p3-6p2)+18p2 = p0(4-7p3)+6p2(3-p0)",
    zero(-7*q023[2]-6*q023[3]-(p0*(4-7*p3-6*p2)+18*p2)) and zero(p0*(4-7*p3-6*p2)+18*p2-(p0*(4-7*p3)+6*p2*(3-p0))))
chk("{0,2,3}: Y0, Y2, Y3 as in Lemma f2:al:lem:formulas(ii)",
    zero(q023[0]-(p2-(4-7*p2)*p3)) and zero(q023[2]+p0*(4-p3)) and zero(q023[3]-(4*p0-(3-p0)*p2)))
chk("{0,3}: p0<=(4/5)p3 in odds: 5a(1+c)-4c(1+a) = 5a+ac-4c", zero(5*a*(1+c)-4*c*(1+a)-(5*a+a*c-4*c)))
chk("{0,3}: 3a-3c-ac+(24/7)a(1+c) = (45/7)a-3c+(17/7)ac ; minus (30/7)a = (15a+17ac-21c)/7",
    zero(3*a-3*c-a*c+Rq(24, 7)*a*(1+c)-(Rq(45, 7)*a-3*c+Rq(17, 7)*a*c))
    and zero(Rq(45, 7)*a-3*c+Rq(17, 7)*a*c-Rq(30, 7)*a-(15*a+17*a*c-21*c)/7))
chk("{0,3}: (24/7)p0 (1+a)(1+c) = (24/7)a(1+c) with p0=a/(1+a)", sp.simplify(Rq(24, 7)*(a/(1+a))*(1+a)*(1+c)-Rq(24, 7)*a*(1+c)) == 0)
chk("{0,3}: 15*(4/5)+17/5 = 77/5 < 21", 15*Rq(4, 5)+Rq(17, 5) == Rq(77, 5) and Rq(77, 5) < 21)
P1 = sp.expand(5*F3+4*F0); P2 = sp.expand(-7*F2-6*F3)
K = 20*p0+21*p1-45*p0*p1-16*p3+16*p1*p3
chk("K = 5Q3+4Q0 at p2=0", zero(K-(5*(4*p0+p1-9*p0*p1)+16*(p1-p3+p1*p3))))
chk("5F3+4F0 = -5p0-14p1+12p3+35p0p1-3p0p3-p1p3-28p0p1p3",
    zero(P1-(-5*p0-14*p1+12*p3+35*p0*p1-3*p0*p3-p1*p3-28*p0*p1*p3)))
chk("-7F2-6F3 = -15p0-9p1+21p3+45p0p1-23p0p3-32p1p3+44p0p1p3",
    zero(P2-(-15*p0-9*p1+21*p3+45*p0*p1-23*p0*p3-32*p1*p3+44*p0*p1*p3)))
chk("5F3+4F0+(2/3)K = (25/3)p0+5p0p1+p3(4/3-3p0)+p1p3(29/3-28p0)",
    zero(P1+Rq(2, 3)*K-(Rq(25, 3)*p0+5*p0*p1+p3*(Rq(4, 3)-3*p0)+p1*p3*(Rq(29, 3)-28*p0))))
chk("-7F2-6F3+(3/4)K = p1(27/4-20p3)+p3(9-23p0)+(45/4)p0p1+44p0p1p3",
    zero(P2+Rq(3, 4)*K-(p1*(Rq(27, 4)-20*p3)+p3*(9-23*p0)+Rq(45, 4)*p0*p1+44*p0*p1*p3)))
chk("4/3-3/6>0, 29/3-28/6>0, 27/4-40/7>0, 9-23/6>0",
    Rq(4, 3)-Rq(1, 2) > 0 and Rq(29, 3)-Rq(28, 6) > 0 and Rq(27, 4)-Rq(40, 7) > 0 and 9-Rq(23, 6) > 0)
chk("{1,3},{0,1,3}: X3 = 5a+(3-4a)s", zero(restrict(H[3], [b])-(5*a+(3-4*a)*s)))

print("--- Lemma f2:o:lem:023to03")
E = 7*c-3*b; G = (7+2*c)*a-3*c
chk("7[W(1-E/16)-G] = (3-2a-7W/16)E-14a-(19-8a)b",
    zero(7*(W*(1-E/16)-G)-((3-2*a-7*W/16)*E-14*a-(19-8*a)*b)))
w_, d_, e_ = sp.symbols('w_ d_ e_', positive=True)
chk("14(W/5)/(3-2W/5-7W/16) = 224W/(240-67W)", sp.simplify(14*(w_/5)/(3-2*w_/5-7*w_/16)-224*w_/(240-67*w_)) == 0)
x_ = sp.symbols('x_')
chk("with W=4p: 224W/(240-67W) = 4*56p/(60-67p)", sp.simplify(224*(4*x_)/(240-67*4*x_)-4*56*x_/(60-67*x_)) == 0)
pp = 56*(d_/(1+d_))/(60-67*d_/(1+d_))
chk("p3'>=56p0'/(60-67p0') in odds: bound/(1-bound) = 56d/(60-63d)", sp.simplify(pp/(1-pp)-56*d_/(60-63*d_)) == 0)
chk("3d-3e-de+d(4+3e) = 7d-(3-2d)e", zero(3*d_-3*e_-d_*e_+d_*(4+3*e_)-(7*d_-(3-2*d_)*e_)))
chk("(1+d)(1+e)p0'(4-p3') = d(4+3e)", sp.simplify((1+d_)*(1+e_)*(d_/(1+d_))*(4-e_/(1+e_))-d_*(4+3*e_)) == 0)
chk("7*56(3-2d)-19(60-63d) = 36+413d", zero(7*56*(3-2*d_)-19*(60-63*d_)-(36+413*d_)))
chk("28*(14/15) = 392/15 > 25 ; 56/60 = 14/15 ; 60-63/5 > 0", 28*Rq(14, 15) == Rq(392, 15) and Rq(392, 15) > 25 and 60-Rq(63, 5) > 0)

print("--- Lemma f2:lem:excess")
chk("{1,3}: 4(s-c+sc)+s(1+c) = 5s(1+c)-4c", zero(4*(s-c+s*c)+s*(1+c)-(5*s*(1+c)-4*c)))
chk("{1,3}: -s(1+c)+s-3c+2sc = -(3-s)c", zero(-s*(1+c)+s-3*c+2*s*c+(3-s)*c))
chk("{1,3}: 3s-3c+2sc+(3s-4sc) = 6s-(3+2s)c", zero(3*s-3*c+2*s*c+(3*s-4*s*c)-(6*s-(3+2*s)*c)))
chk("{1,3}: 4(3-s)-3(4-5s) = 11s ; 3*(5/4) = 15/4 > 24/7 ; 6-18/7 = 24/7",
    zero(4*(3-s)-3*(4-5*s)-11*s) and Rq(15, 4) > Rq(24, 7) and 6-Rq(18, 7) == Rq(24, 7))
L0 = 4*a+s-4*a*s; C3 = 5*a+3*s-4*a*s; Bc = 3-2*a+(2-a)*s
L = 4*s*(1+a)+Rq(21, 20)*L0; M = 4*(1-s)*(1+a)-Rq(21, 20)*L0
chk("{0,1,3}: (1+a)A0+(21/20)(1+c)A3 = L-cM", zero((1+a)*4*(s-c+s*c)+Rq(21, 20)*(1+c)*L0-(L-c*M)))
T1 = -2*a**2*s**2-27*a**2*s-55*a**2+Rq(429, 10)*a*s**2+Rq(333, 20)*a*s+Rq(61, 5)*a+Rq(1919, 10)*s**2+Rq(201, 20)*s
T2 = 4*a**2*s**2-9*a**2*s+5*a**2-Rq(516, 5)*a*s**2+Rq(2137, 20)*a*s+Rq(88, 5)*a+Rq(1111, 20)*s**2+Rq(7, 5)*s
chk("{0,1,3}: 7BL-(19a+24s+17as)M = first polynomial", zero(7*Bc*L-(19*a+24*s+17*a*s)*M-T1))
chk("{0,1,3}: 4(7-6s)L-(20s+5C)M = second polynomial", zero(4*(7-6*s)*L-(20*s+5*C3)*M-T2))
chk("{0,1,3}: 49a+42s-7as-6C = 19a+24s+17as", zero(49*a+42*s-7*a*s-6*C3-(19*a+24*s+17*a*s)))
chk("{0,1,3}: 61/5-11>0, 333/20-27/5>0, 429/10-2/5>0, 5-3>0, 2137/20-172/5>0",
    Rq(61, 5)-11 > 0 and Rq(333, 20)-Rq(27, 5) > 0 and Rq(429, 10)-Rq(2, 5) > 0 and Rq(2137, 20)-Rq(172, 5) > 0)
chk("ratio: (15*(4/3)+6)/35 = 26/35", (15*Rq(4, 3)+6)/35 == Rq(26, 35))
chk("ratio before {1,3}: (3/4+3*26/35)/7 = 417/980 < 1/2", (Rq(3, 4)+3*Rq(26, 35))/7 == Rq(417, 980) and Rq(417, 980) < Rq(1, 2))
chk("ratio before {1,3}: X0+X3 = 5a-(1-2a)b-7c", zero((3*b-7*c)+W-(5*a-(1-2*a)*b-7*c)))
chk("ratio before {0,1,3}: X0+(21/20)X3 = (21/4)a-(6/5-(21/10)a)b-7c", zero((3*b-7*c)+Rq(21, 20)*W-(Rq(21, 4)*a-(Rq(6, 5)-Rq(21, 10)*a)*b-7*c)))
chk("ratio before {0,1,3}: (7/3+3*26/35)/(7+2*26/35) = 479/891 < 4/7 ; 6/5-(21/10)(4/7) = 0",
    (Rq(7, 3)+3*Rq(26, 35))/(7+2*Rq(26, 35)) == Rq(479, 891) and Rq(479, 891) < Rq(4, 7) and Rq(6, 5)-Rq(21, 10)*Rq(4, 7) == 0)
chk("ratio: d/dc of (7/3+3c)/(7+2c) has numerator 49/3 > 0", sp.simplify(sp.diff((Rq(7, 3)+3*c)/(7+2*c), c)*(7+2*c)**2-Rq(49, 3)) == 0)
chk("7-15/7 = 34/7 > 19/4 ; 7-9/4 = 19/4", 7-Rq(15, 7) == Rq(34, 7) and Rq(34, 7) > Rq(19, 4) and 7-Rq(9, 4) == Rq(19, 4))

print("--- Lemma f2:lem:clock023")
Psi = lambda v: -v[0]-Rq(6, 5)*v[2]-Rq(13, 6)*v[3]
X023 = [3*b-7*c, None, -(7+2*c)*a+3*c, 5*a-(4-2*a)*b]
A023 = [restrict(A[i], [s]) for i in range(4)]; D023 = [restrict(D[i], [s]) for i in range(4)]
Y023 = [A023[i]/D023[i] for i in range(4)]
Dall = (1+a)*(1+b)*(1+c)
C0 = a*(43-73*a)+c*(-18+133*a-a**2)+c**2*(102+174*a+72*a**2)
Lc = 5-17*a-203*a**2+c*(197+283*a-131*a**2)+c**2*(102+174*a+72*a**2)
Ac = (1+c)*(170+40*a-130*a**2)
lhs = sp.cancel(sp.together(30*Dall*((Psi(X023))-(-Y023[0]-Rq(6, 5)*Y023[2]-Rq(13, 6)*Y023[3]))))
chk("clock: 30D[Psi(X)-Psi(Y)] = C0+L b+A b^2", zero(lhs-(C0+Lc*b+Ac*b**2)))
chk("clock: 170+40a-130a^2 = 80+(1-a)(90+130a)", zero(170+40*a-130*a**2-(80+(1-a)*(90+130*a))))
chk("clock: 197+283a-131a^2 > 0 on [0,1]: = 197+a(283-131a)", zero(197+283*a-131*a**2-(197+a*(283-131*a))) and 283-131 > 0)
chk("clock: -17a-203a^2+(254/3)a = (203/3)a(1-3a)", zero(-17*a-203*a**2+Rq(254, 3)*a-Rq(203, 3)*a*(1-3*a)))
chk("clock: 197*(7/3)(a-1/3)-17a-203a^2+(254/3)a = (a-1/3)(1379/3-203a)",
    zero(197*Rq(7, 3)*(a-Rq(1, 3))-17*a-203*a**2+Rq(254, 3)*a-(a-Rq(1, 3))*(Rq(1379, 3)-203*a)))
chk("clock: 80b^2-(254/3)ab = 80(b-(127/240)a)^2-(16129/720)a^2 ; 16129/720 < 23",
    zero(80*b**2-Rq(254, 3)*a*b-(80*(b-Rq(127, 240)*a)**2-Rq(16129, 720)*a**2)) and Rq(16129, 720) < 23)
chk("clock: a(43-73a)-23a^2 = a(43-96a)", zero(a*(43-73*a)-23*a**2-a*(43-96*a)))
chk("clock, a<=3/22: (43-96a)(3-2a)-7(18-132a) = 3+550a+192a^2 ; 132*(3/22) = 18",
    zero((43-96*a)*(3-2*a)-7*(18-132*a)-(3+550*a+192*a**2)) and 132*Rq(3, 22) == 18)
chk("clock, 3/22<=a<=1/3: 43-96/3 = 11", 43-Rq(96, 3) == 11)
chk("clock, a>=1/3: a(43-96a)+(7/3)(a-1/3)(132a-18)-a = [30+(3a-1)(116+212(3a-1))]/9",
    zero(a*(43-96*a)+Rq(7, 3)*(a-Rq(1, 3))*(132*a-18)-a-(30+(3*a-1)*(116+212*(3*a-1)))/9))
chk("clock: D <= 2*(7/3)^2 = 98/9 ; 8*30*98/9 = 7840/3 < 2700", 2*Rq(7, 3)**2 == Rq(98, 9) and 8*30*Rq(98, 9) == Rq(7840, 3) and Rq(7840, 3) < 2700)
chk("clock: |Psi| <= 4(1+6/5+13/6) = 262/15", 4*(1+Rq(6, 5)+Rq(13, 6)) == Rq(262, 15))

print("--- Lemma f2:lem:double: the reduction")
be, ga, nu, mu, ka = sp.symbols('beta gamma nu mu kappa')
sub2 = {b: a*be, c: a*ga}
xo = 3*be-7*ga; Uo = 7-(3-2*a)*ga; Wo = 5-(4-2*a)*be
chk("t2: X0=a x0, -X2=a U0, X3=a W0", zero((3*b-7*c).subs(sub2)-a*xo) and zero(((7+2*c)*a-3*c).subs(sub2)-a*Uo) and zero((5*a-(4-2*a)*b).subs(sub2)-a*Wo))
xc = (be-4*ga+4*a*be*ga)/((1+a*be)*(1+a*ga)); Uc = (4+3*a*ga)/((1+a)*(1+a*ga)); Wc = (4-(3-2*a)*be)/((1+a)*(1+a*be))
chk("t2: Y0=a x, -Y2=a U, Y3=a W", sp.simplify(Y023[0].subs(sub2)-a*xc) == 0 and sp.simplify(-Y023[2].subs(sub2)-a*Uc) == 0 and sp.simplify(Y023[3].subs(sub2)-a*Wc) == 0)
Tn = -2-be+3*ga+a*be+4*a*ga+2*a*be*ga+4*a**2*be*ga
chk("t2: B1 = a T, D1 = (1+a)(1+a beta)(1+a gamma)", zero(restrict(B[1], [s]).subs(sub2)-a*Tn) and zero(restrict(D[1], [s]).subs(sub2)-(1+a)*(1+a*be)*(1+a*ga)))
Gam = 2*(1-a*be)+ga*(5+a+6*a*be+8*a**2*be)
chk("t2: -H1 = a Gamma", zero(-restrict(H[1], [s]).subs(sub2)-a*Gam))
x, Us, Ws = sp.symbols('x U W')
sub1 = {a: a*mu, b: a*nu, c: a*ka}   # odds of t1 (simultaneous substitution)
h1 = [restrict(hh, [s]) for hh in H]
e0 = sp.expand(h1[0].subs(sub1, simultaneous=True)-a*x)       # 3nu-7kappa = x
e3 = sp.expand(h1[3].subs(sub1, simultaneous=True)-a*Ws)      # 5mu-(4-2a mu)nu = W
e2 = sp.expand(-h1[2].subs(sub1, simultaneous=True)-a*Us)     # (7+2a kappa)mu-3kappa = U
chk("t1: equations of players 0 and 3 give kappa=(3nu-x)/7, mu=(W+4nu)/(5+2a nu)",
    sp.simplify(e0.subs(ka, (3*nu-x)/7)) == 0 and sp.simplify(e3.subs(mu, (Ws+4*nu)/(5+2*a*nu))) == 0)
quad = 6*a*nu**2+(151-2*a*x+6*a*Ws-14*a*Us)*nu-(35*Us-(49-2*a*x)*Ws-15*x)
chk("t1: equation of player 2 times 7(5+2a nu)/a is the quadratic (f2:o:eq:quad)",
    sp.simplify(e2.subs({ka: (3*nu-x)/7, mu: (Ws+4*nu)/(5+2*a*nu)})*7*(5+2*a*nu)/a-quad) == 0)
chk("t1: -H1(t1)/a = 2mu-2a mu nu+kappa(5+a mu+6a nu+8a^2 mu nu)",
    zero(-h1[1].subs(sub1, simultaneous=True)/a-(2*mu-2*a*mu*nu+ka*(5+a*mu+6*a*nu+8*a**2*mu*nu))))
chk("Y3<=0 at {0,2,3} gives X3<0: (3-2a)(5a)-(4-2a)(4a) = -a(1+2a)", zero((3-2*a)*5*a-(4-2*a)*4*a+a*(1+2*a)))
chk("box 1: (3/4)/(34/7) = 21/136 < 1/6 ; (8+15/7)/11 = 71/77 ; (34/7)/3 = 34/21",
    Rq(3, 4)/Rq(34, 7) == Rq(21, 136) and Rq(21, 136) < Rq(1, 6) and (8+Rq(15, 7))/11 == Rq(71, 77) and Rq(34, 7)/3 == Rq(34, 21))
chk("box 1: U0<=3W0 reads (12-6a)beta <= 8+(3-2a)gamma", zero(3*Wo-Uo-(8+(3-2*a)*ga-(12-6*a)*be)))
chk("box 2: (4/6+3/4)/(19/4) = 17/57 < 3/10 ; (8+9/4)/(12-18/10) = 205/204 ; (19/4)/3 = 19/12 ; 4/6+1/4 = 11/12",
    (Rq(4, 6)+Rq(3, 4))/Rq(19, 4) == Rq(17, 57) and Rq(17, 57) < Rq(3, 10) and (8+Rq(9, 4))/(12-Rq(18, 10)) == Rq(205, 204)
    and Rq(19, 4)/3 == Rq(19, 12) and Rq(4, 6)+Rq(1, 4) == Rq(11, 12))
q013 = [restrict(xq, [p2]) for xq in Q]
chk("{0,1,3}: 4p0+3p1+Q2 = 5p0p1(1-p3)+p0p3+p1p3(7-3p0) (so -Q2 <= 4p0+3p1)",
    zero(4*p0+3*p1+q013[2]-(5*p0*p1*(1-p3)+p0*p3+p1*p3*(7-3*p0))))
chk("{0,1,3}: 3Q3-(4p0+3p1) = p0(8-27p1) ; 8-27/4 = 5/4", zero(3*q013[3]-(4*p0+3*p1)-p0*(8-27*p1)) and 8-Rq(27, 4) == Rq(5, 4))
chk("{1,3}: -Q2 = p1(3-7p3)", zero(-restrict(Q[2], [p0, p2])-p1*(3-7*p3)))

print()
print("ALL OK" if all(res) else "SOME FAIL", len(res), "checks")
