# Checks of Sections A.5 to A.7 (blocks, clock limit, marks): exact checks of every identity, constant and
# inequality printed there.  Uses appendix_polys.py (payoff table of game 201/2 in exact arithmetic).
# Run:  python3 -I -B check_appendixA_A5_A7_clock.py      (from this folder; about 10 seconds, one core)
# Sections 1-7 are exact (sympy / fractions); section 8 runs z3 (nonlinear real arithmetic) as a second
# route to the two sign statements of Lemma f2:lem:sign1 (ii); section 9 is sampling in exact
# arithmetic (evidence only).
import sys, os, itertools, random
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import appendix_polys
from appendix_polys import R, a, s, b, c, p0, p1, p2, p3, A_odds, B_odds, H_odds, D_odds, Q_prob, F_prob

OK = []
def check(name, cond):
    OK.append((name, bool(cond)))
    print(("OK    " if cond else "FAIL  ") + name)

def iszero(e):
    return sp.expand(e) == 0

print("== 0. table ==")
check("table of appendix_polys.py agrees with the JSON file of the package", appendix_polys.check_json())
check("r_i({i}) = 0 and |r_i(S)| <= 4", all(R[frozenset([i])][i] == 0 for i in range(4))
      and all(abs(x) <= 4 for v in R.values() for x in v))

print("== 1. the matrix of the rewards r_i({j}) and its principal minors (Proposition f2:prop:dust) ==")
M = sp.Matrix(4, 4, lambda i, j: R[frozenset([j])][i])
print("M =", M.tolist())
check("M as printed", M.tolist() == [[0, -1, -2, 3], [-2, 0, -1, 3], [3, 3, 0, -3], [-1, -2, 1, 0]])
minors = {}
for k in (2, 3, 4):
    for Z in itertools.combinations(range(4), k):
        minors[Z] = M.extract(list(Z), list(Z)).det()
print("minors:", minors)
check("pairs  {0,1},{0,2},{0,3},{1,2},{1,3},{2,3}: -2, 6, 3, 3, 6, 3",
      [minors[Z] for Z in itertools.combinations(range(4), 2)] == [-2, 6, 3, 3, 6, 3])
check("triples {0,1,2},{0,1,3},{0,2,3},{1,2,3}: 15, 15, 3, 3",
      [minors[Z] for Z in itertools.combinations(range(4), 3)] == [15, 15, 3, 3])
check("full: 3", minors[(0, 1, 2, 3)] == 3)
check("all eleven principal minors of size >= 2 are nonzero", all(v != 0 for v in minors.values()))

print("== 2. one date: Y = F + (1-h) X, and the increments of W (Lemma f2:c:lem:clock) ==")
P = [p0, p1, p2, p3]
X = sp.symbols('X0:4', real=True)
hz = 1 - sp.prod([1 - q for q in P])
okY = True
for i in range(4):
    oth = [j for j in range(4) if j != i]
    Ni = 0
    for J in appendix_polys.subsets(oth):
        pr = sp.prod([P[j] if j in J else 1 - P[j] for j in oth])
        Ni += pr * (R[frozenset(J)][i] if J else X[i])
    Yi = P[i] * Q_prob(i) + (1 - P[i]) * Ni          # value when Q_i and N_i are mixed with weight p_i
    okY &= iszero(Yi - (F_prob(i) + (1 - hz) * X[i]))
check("p_i Q_i + (1-p_i) N_i = F_i + (1-h) X_i  (all i, symbolic)", okY)
S_, h_ = sp.symbols('S h', positive=True)
Fs, Xs = sp.symbols('F Xn', real=True)
Ys = Fs + (1 - h_) * Xs
check("S(1-h) X - S Y = -S F  and  slope = -F/h on a cell of width S h",
      iszero(S_ * (1 - h_) * Xs - S_ * Ys + S_ * Fs) and sp.simplify((S_ * (1 - h_) * Xs - S_ * Ys) / (S_ * h_) + Fs / h_) == 0)
al = sp.symbols('al', real=True)   # a = 1 - S (left end), b = 1 - S(1-h)
check("(L1): b - a = (1-a) h and 1 - b = (1-a)(1-h) for a = 1-S, b = 1-S(1-h)",
      iszero((1 - S_ * (1 - h_)) - (1 - S_) - S_ * h_) and iszero(1 - (1 - S_ * (1 - h_)) - S_ * (1 - h_)))
check("(L3): (1-b) X - (1-a) Y = -(1-a) F", iszero(S_ * (1 - h_) * Xs - S_ * Ys + S_ * Fs))
# sum of q_S over nonempty S is h; multi-quit probability <= sum of p_i p_j
qS = {J: sp.prod([P[j] if j in J else 1 - P[j] for j in range(4)]) for J in appendix_polys.subsets(range(4)) if J}
check("sum over nonempty S of q_S(p) = h(p)", iszero(sum(qS.values()) - hz))
multi = sum(v for J, v in qS.items() if len(J) >= 2)
pairs = sum(P[i] * P[j] for i in range(4) for j in range(i + 1, 4))
diff = sp.Poly(sp.expand(pairs - multi), *P)
# pairs - multi is a polynomial that is >= 0 on [0,1]^4: test at the 16 corners is not enough (not multiaffine
# reasoning needed): it IS multiaffine, so corners suffice.
check("sum_{i<j} p_i p_j - Pr(at least two quit) is multiaffine and >= 0 at the 16 corners of [0,1]^4",
      all(d <= 1 for mon in diff.monoms() for d in mon) and
      all(diff.eval(dict(zip(P, cor))) >= 0 for cor in itertools.product([0, 1], repeat=4)))
tau, al0, be0 = sp.symbols('tau alpha beta', real=True)
check("d/dtau (alpha + beta tau)/(1 - tau) = (alpha + beta)/(1 - tau)^2  (monotone coordinates of V on a cell)",
      sp.simplify(sp.diff((al0 + be0 * tau) / (1 - tau), tau) - (al0 + be0) / (1 - tau) ** 2) == 0)
hh = sp.symbols('hh', positive=True)
check("d/dh [h/(1-h) + log(1-h)] = h/(1-h)^2 >= 0, value 0 at h = 0   (so -log(1-h) <= h/(1-h))",
      sp.simplify(sp.diff(hh / (1 - hh) + sp.log(1 - hh), hh) - hh / (1 - hh) ** 2) == 0)
check("rho = 9/196 = (1/2)^2 (3/7)^2", Fr(9, 196) == Fr(1, 2) ** 2 * Fr(3, 7) ** 2)

print("== 3. polynomials of the table as printed in Section A.1 (f2:eq:H, f2:eq:Q) ==")
H = [H_odds(i) for i in range(4)]
Q = [Q_prob(i) for i in range(4)]
check("H_0 = 5s+3b-7c+4sb+6sc+3sbc", iszero(H[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c)))
check("H_1 = 2a(b-1) - c(5+a+6b+8ab)", iszero(H[1] - (2*a*(b - 1) - c*(5 + a + 6*b + 8*a*b))))
check("H_2 = -7a-6s+as + c(3-2a+2s-as)", iszero(H[2] - (-7*a - 6*s + a*s + c*(3 - 2*a + 2*s - a*s))))
check("H_3 = (5-4s)a+3s - b(4-2a+3s-4as)", iszero(H[3] - ((5 - 4*s)*a + 3*s - b*(4 - 2*a + 3*s - 4*a*s))))
check("Q_2 = -[(4-p3)p0 + (3-7p3)p1 + (-5+8p3)p0p1]",
      iszero(Q[2] + ((4 - p3)*p0 + (3 - 7*p3)*p1 + (-5 + 8*p3)*p0*p1)))
check("Q_3 = 4p0+p1-3p2-9p0p1+p0p2-p1p2+9p0p1p2",
      iszero(Q[3] - (4*p0 + p1 - 3*p2 - 9*p0*p1 + p0*p2 - p1*p2 + 9*p0*p1*p2)))

print("== 4. Lemma f2:lem:sign1 ==")
def corners(expr, box):
    vars_ = list(box.keys())
    vals = []
    for cor in itertools.product(*[box[v] for v in vars_]):
        vals.append((cor, sp.nsimplify(expr.subs(dict(zip(vars_, cor))))))
    return vals
def multiaffine(expr, vars_):
    pol = sp.Poly(sp.expand(expr), *vars_)
    return all(d <= 1 for mon in pol.monoms() for d in mon)
half, f47, f27 = sp.Rational(1, 2), sp.Rational(4, 7), sp.Rational(2, 7)
cv = corners(Q[1], {p0: [0, half], p2: [0, f47], p3: [0, f47]})
check("(cited, f2:b:lem:cur1) Q_1 multiaffine; corner values on p0<=1/2, p2,p3<=4/7: 0 at the origin, < 0 elsewhere",
      multiaffine(Q[1], [p0, p2, p3]) and all((v == 0) if cor == (0, 0, 0) else (v < 0) for cor, v in cv))
cv = corners(Q[0], {p1: [0, half], p2: [0, f47], p3: [0, f47]})
check("(cited, f2:b:lem:q0) Q_0 multiaffine; corner values on p1<=1/2, p2,p3<=4/7 are <= 2  (max %s)" % max(v for _, v in cv),
      multiaffine(Q[0], [p1, p2, p3]) and all(v <= 2 for _, v in cv))
check("odds c <= 2/5 means p3 <= 2/7; odds 1, 4/3 mean p = 1/2, 4/7",
      Fr(2, 5) / (1 + Fr(2, 5)) == Fr(2, 7) and Fr(4, 3) / (1 + Fr(4, 3)) == Fr(4, 7))
# case a = 0
check("a = 0: H_1 = -c(5+6b)", iszero(H[1].subs(a, 0) + c * (5 + 6 * b)))
check("support in {1,2} (a = c = 0): H_1 = 0 and H_2 = -6s", H[1].subs({a: 0, c: 0}) == 0 and iszero(H[2].subs({a: 0, c: 0}) + 6 * s))
# case a > 0, X_1 = H_1 >= 0:  c (5+a+6b+8ab) <= 2a(b-1); for 1 <= b <= 4/3 the right side is <= 2a/3 and
# the bracket is >= 11
check("2a(4/3 - 1) = 2a/3 and 5+a+6b+8ab - 11 = a + 6(b-1) + 8ab   (so c <= (2a/3)/11 = 2a/33 for 1<=b<=4/3)",
      iszero(2 * a * (sp.Rational(4, 3) - 1) - 2 * a / 3) and iszero((5 + a + 6 * b + 8 * a * b) - 11 - (a + 6 * (b - 1) + 8 * a * b))
      and sp.Rational(2, 3) / 11 == sp.Rational(2, 33))
check("H_0 = 3b - 7c + s(5+4b+6c+3bc)", iszero(H[0] - (3 * b - 7 * c + s * (5 + 4 * b + 6 * c + 3 * b * c))))
check("3 - 7(2/33) = 85/33 > 2", 3 - 7 * Fr(2, 33) == Fr(85, 33) and Fr(85, 33) > 2)
check("H_2 = -6a - 6s + 5c - a(1-s) - c(2(1-s) + 2a + as)",
      iszero(H[2] - (-6 * a - 6 * s + 5 * c - a * (1 - s) - c * (2 * (1 - s) + 2 * a + a * s))))
check("-6a + 5(2a/33) = -(188/33) a", iszero(-6 * a + 5 * 2 * a / 33 + sp.Rational(188, 33) * a))
check("Q_2 = 0 when p_0 = p_1 = 0  (r_2({2}) = r_2({2,3}) = 0)",
      Q[2].subs({p0: 0, p1: 0}) == 0 and R[frozenset([2])][2] == 0 and R[frozenset([2, 3])][2] == 0)

print("== 5. Lemma f2:lem:closed and Corollary f2:cor:reduce ==")
q3 = Q[3].subs(p2, 0)
check("p_2 = 0: Q_3 = 4p0 + p1 - 9p0p1", iszero(q3 - (4 * p0 + p1 - 9 * p0 * p1)))
cv = corners(q3, {p0: [0, half], p1: [0, half]})
print("   corner values of 4p0+p1-9p0p1 on [0,1/2]^2:", cv)
check("4p0+p1-9p0p1 is multiaffine and >= 0 at the four corners of [0,1/2]^2 (0, 2, 1/2, 1/4)",
      multiaffine(q3, [p0, p1]) and sorted(v for _, v in cv) == [0, sp.Rational(1, 4), half, 2])
check("-Q_2 - (17/14)p0 - p1 = (2/7-p3)p0 + (2-7p3)p1 + 5p0(1/2-p1) + 8p0p1p3",
      iszero(-Q[2] - sp.Rational(17, 14) * p0 - p1 - ((f27 - p3) * p0 + (2 - 7 * p3) * p1 + 5 * p0 * (half - p1) + 8 * p0 * p1 * p3)))
check("p_1 = 0: -Q_2 = (4-p3) p0, and 4 - 4/7 = 24/7", iszero(-Q[2].subs(p1, 0) - (4 - p3) * p0) and 4 - Fr(4, 7) == Fr(24, 7))
check("p_0 = p_1 = 0: Q_3 = -3 p2", iszero(Q[3].subs({p0: 0, p1: 0}) + 3 * p2))
check("a = s = 0: H_2 = 3c, H_3 = -4b, B_3 = b, D_3 = 1+b",
      iszero(H[2].subs({a: 0, s: 0}) - 3 * c) and iszero(H[3].subs({a: 0, s: 0}) + 4 * b)
      and iszero(B_odds(3).subs({a: 0, s: 0}) - b) and iszero(D_odds(3).subs({a: 0, s: 0}) - (1 + b)))
check("-4b = (4/3)(1+b) * (-3b/(1+b))", sp.simplify(-4 * b - sp.Rational(4, 3) * (1 + b) * (-3 * b / (1 + b))) == 0)
y3 = sp.symbols('y3', real=True)
check("(1+b)y - b - (4/3)y = b*y - (b + y/3)", iszero((1 + b) * y3 - b - sp.Rational(4, 3) * y3 - (b * y3 - (b + y3 / 3))))
check("p_2 <= odds b:  b - b/(1+b) = b^2/(1+b)", sp.simplify(b - b / (1 + b) - b ** 2 / (1 + b)) == 0)
check("17/14 = 26/7 - 5/2", Fr(26, 7) - Fr(5, 2) == Fr(17, 14))

print("== 6. constants of Lemma f2:lem:pin / f2:lem:lift ==")
check("Y_i >= -4h and X_i >= Y_i - 8h give X_i >= -12h; 1/2 over 12 is 1/24", Fr(1, 2) / 12 == Fr(1, 24))

print("== 7. exact clock identities on random chains of dates (not equilibria; identities only) ==")
random.seed(20261210)
def rnd(maxv, den=40):
    return Fr(random.randint(0, int(maxv * den)), den)
okc = True
worst = Fr(0)
for trial in range(60):
    N = random.randint(3, 14)
    ps = []
    for k in range(N):
        while True:
            p = [rnd(Fr(1, 2)), rnd(Fr(1, 2)), rnd(Fr(4, 7)), rnd(Fr(4, 7))]
            if any(x > 0 for x in p):
                break
        ps.append(p)
    Xend = [Fr(random.randint(-160, 160), 40) for _ in range(4)]
    Ys = [None] * (N + 1)
    Ys[N] = Xend
    for k in range(N - 1, -1, -1):
        Ys[k] = appendix_polys.step(ps[k], Ys[k + 1])
    S = Fr(1)
    for k in range(N):
        p = ps[k]
        h = 1 - (1 - p[0]) * (1 - p[1]) * (1 - p[2]) * (1 - p[3])
        q = {}
        for J in appendix_polys.subsets(range(4)):
            if J:
                pr = Fr(1)
                for j in range(4):
                    pr *= p[j] if j in J else 1 - p[j]
                q[J] = pr
        F = [sum(q[J] * R[frozenset(J)][i] for J in q) for i in range(4)]
        Wl = [S * y for y in Ys[k]]
        Wr = [S * (1 - h) * y for y in Ys[k + 1]]
        width = S * h
        slope = [(Wr[i] - Wl[i]) / width for i in range(4)]
        okc &= all(slope[i] == -F[i] / h for i in range(4))
        okc &= all(abs(x) <= 4 for x in slope)
        okc &= sum(q.values()) == h
        multi_ = sum(v for J, v in q.items() if len(J) >= 2) / h
        okc &= multi_ <= 6 * h
        okc &= all(abs(Ys[k][i]) <= 4 for i in range(4))
        okc &= (1 - S * (1 - h)) - (1 - S) == (1 - (1 - S)) * h
        okc &= S * (1 - h) >= Fr(9, 196) * S
        # |Q_i| <= 4h and |X - Y| <= 8h
        okc &= all(abs(appendix_polys.Qnum(i, p)) <= 4 * h for i in range(4))
        okc &= all(abs(Ys[k + 1][i] - Ys[k][i]) <= 8 * h for i in range(4))
        S *= (1 - h)
check("60 random chains (exact fractions): slope = -F/h, |slope| <= 4, sum q_S = h, multi-quit density <= 6h, "
      "(L1), |Q_i| <= 4h, |X-Y| <= 8h", okc)

print("== 8. z3 (nonlinear real arithmetic): second route to the two signs used in Lemma f2:lem:sign1 (ii) ==")
try:
    import z3
    za, zs, zb, zc = z3.Reals('a s b c')
    def zH(i):
        e = H[i]
        return sum(z3.RealVal(str(co)) * (za ** mon[0]) * (zs ** mon[1]) * (zb ** mon[2]) * (zc ** mon[3])
                for mon, co in sp.Poly(e, a, s, b, c).terms())
    base = [za > 0, za <= 1, zs >= 0, zs <= 1, zb >= 0, zb <= z3.Q(4, 3), zc >= 0, zc <= z3.Q(4, 3), zH(1) >= 0]
    for name, extra in (("H_0 <= 2", zH(0) <= 2), ("H_2 >= 0", zH(2) >= 0), ("b < 1", zb < 1)):
        sol = z3.Solver()
        sol.set("timeout", 120000)
        sol.add(*base)
        sol.add(extra)
        r = sol.check()
        check("z3: no (a,s,b,c) with 0<a<=1, 0<=s<=1, 0<=b,c<=4/3, H_1>=0 and %s  (result: %s)" % (name, r), r == z3.unsat)
except Exception as e:      # z3 is a second route only
    print("z3 part not run:", e)

print("== 9. sampling in exact arithmetic (evidence only) ==")
# stages with mark containing player 2, p_3 <= 2/7 if player 1 has positive probability: Q_2 <= -(17/14)p0 - p1
random.seed(7)
oks = True
for _ in range(20000):
    q0, q1 = rnd(Fr(1, 2)), rnd(Fr(1, 2))
    q3 = rnd(Fr(2, 7), 70)
    val = -((4 - q3) * q0 + (3 - 7 * q3) * q1 + (-5 + 8 * q3) * q0 * q1)
    oks &= val <= -(Fr(17, 14) * q0 + q1)
check("20000 samples: Q_2 <= -(17/14)p0 - p1 on p0,p1 <= 1/2, p3 <= 2/7", oks)

bad = [n for n, ok in OK if not ok]
print("\n%d checks, %d failed" % (len(OK), len(bad)))
if bad:
    print("FAILED:", bad)
    sys.exit(1)
print("ALL OK")
