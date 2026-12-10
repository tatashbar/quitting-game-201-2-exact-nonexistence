# Section 6 (approximate profiles): symbolic re-derivation of every formula from the payoff table.
# usage: python3 check_seed_identities.py payoffs_201_2.json
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import game201 as g

g.load(sys.argv[1])
ok = True


def chk(name, expr):
    global ok
    if isinstance(expr, sp.MatrixBase):
        good = all(sp.simplify(sp.together(x)) == 0 for x in expr)
    else:
        good = (sp.simplify(sp.together(expr)) == 0)
    ok = ok and good
    print(("OK   " if good else "FAIL ") + name)


# ---------- threshold polynomials
o0, o1, o2, o3 = sp.symbols("o0 o1 o2 o3")
om = [o0, o1, o2, o3]
Hs = [sp.expand(g.H(i, om)) for i in range(4)]
print("H_0 =", Hs[0]); print("H_1 =", Hs[1]); print("H_2 =", Hs[2]); print("H_3 =", Hs[3])
chk("H0", Hs[0] - (5*o1 + 3*o2 - 7*o3 + 4*o1*o2 + 6*o1*o3 + 3*o1*o2*o3))
chk("H1", Hs[1] - (-2*o0 - 5*o3 + 2*o0*o2 - o0*o3 - 6*o2*o3 - 8*o0*o2*o3))
chk("H2", Hs[2] - (-7*o0 - 6*o1 + 3*o3 + o0*o1 - 2*o0*o3 + 2*o1*o3 - o0*o1*o3))
chk("H3", Hs[3] - (5*o0 + 3*o1 - 4*o2 - 4*o0*o1 + 2*o0*o2 - 3*o1*o2 + 4*o0*o1*o2))

# identity Q_i - mu_i - lam_i X_i = lam_i (H_i - X_i), in probabilities
ps = sp.symbols("p0 p1 p2 p3")
X = sp.symbols("X0 X1 X2 X3")
omp = [p/(1-p) for p in ps]
for i in range(4):
    chk("quit-minus-continue identity, player %d" % i,
        g.quit_value(i, ps) - g.cont_reward(i, ps) - g.lam(i, ps)*X[i] - g.lam(i, ps)*(g.H(i, omp) - X[i]))

# ---------- a date with only player 0 active (probability r)
r = sp.symbols("r")
p = [r, 0, 0, 0]
e, s = g.honest(p)
print("only player 0: absorbed reward", e, "survival", s)
chk("only 0: thresholds", sp.Matrix([g.H(i, [r/(1-r), 0, 0, 0]) for i in range(4)])
    - sp.Matrix([0, -2*r/(1-r), -7*r/(1-r), 5*r/(1-r)]))

q, v, z = sp.symbols("q v z")
Z = [0, 0, v, 3*q/(1-q)]


def back(p, Xv):
    e, s = g.honest(p)
    return [sp.together(e[i] + s*Xv[i]) for i in range(4)]


r2 = q/(2-q)
T = back([r2, 0, 0, 0], Z)
chk("T1", T[1] + 2*q/(2-q)); chk("T2", T[2] - (2*(1-q)*v + 3*q)/(2-q)); chk("T3", T[3] - 5*q/(2-q)); chk("T0", T[0])
r1 = q/2
Xv = back([r1, 0, 0, 0], T)
chk("X (S3)", sp.Matrix(Xv) - sp.Matrix([0, -2*q, 3*q + (1-q)*v, 2*q]))
chk("joint survival 1-q", (1-r1)*(1-r2) - (1-q))
# thresholds at the two dates
chk("first only-0 date: player 1 exactly at threshold", T[1] - (-2*(r1/(1-r1))))
chk("first only-0 date: player 3 exactly at threshold", T[3] - (5*(r1/(1-r1))))
print("first only-0 date: player 2 slack T2+7q/(2-q) =", sp.factor(T[2] + 7*(r1/(1-r1))))
print("second only-0 date: slacks", [sp.factor(Z[1] + 2*r2/(1-r2)), sp.factor(Z[2] + 7*r2/(1-r2)), sp.factor(Z[3] - 5*r2/(1-r2))])
# merged date of probability q at Z: player 3
print("merged date: player 3 slack z - 5q/(1-q) =", sp.factor(Z[3] - 5*q/(1-q)))

# ---------- the date with players 0,1,3 active
dl = sp.symbols("dl")
E = 30 - 30*dl - 12*dl**2
qd = (83*dl - 11*dl**2)/E
w0 = 4*dl*(15*dl + 2)/E
w1 = 7*dl/(5 + 6*dl)
w3 = dl
om013 = [w0, w1, 0, w3]
chk("H0 = 0", g.H(0, om013) - 0)
chk("H1 = -2q", g.H(1, om013) + 2*qd)
chk("H3 = 2q", g.H(3, om013) - 2*qd)
a, b, d = sp.symbols("a b d")
print("H2 on {0,1,3} =", sp.expand(g.H(2, [a, b, 0, d])))
chk("H2 formula", g.H(2, [a, b, 0, d]) - (-7*a - 6*b + 3*d + a*b - 2*a*d + 2*b*d - a*b*d))
# derivation: b from H0=0, a from H1=-2q, quadratic from H3=2q
chk("b from H0=0", sp.solve(g.H(0, [a, b, 0, d]), b)[0] - 7*d/(5 + 6*d))
qq = sp.symbols("qq")
asol = sp.solve(g.H(1, [a, b, 0, d]) + 2*qq, a)[0]
chk("a from H1=-2q", asol - (2*qq - 5*d)/(2 + d))
third = sp.together(g.H(3, [asol, 7*d/(5 + 6*d), 0, d]) - 2*qq)
num = sp.numer(third)
print("third equation numerator:", sp.factor(num))
chk("quadratic (12q-11)d^2+(83+30q)d-30q, up to sign", sp.expand(num) + sp.expand((12*qq - 11)*d**2 + (83 + 30*qq)*d - 30*qq))
# current value at the {0,1,3} date
pa, pb, pd = a/(1+a), b/(1+b), d/(1+d)
p013 = [pa, pb, 0, pd]
chk("c0", g.quit_value(0, p013) - (4*b - 4*d + 4*b*d)/((1+b)*(1+d)))
chk("-t", g.quit_value(1, p013) + (4*a + 2*d - 3*a*d)/((1+a)*(1+d)))
chk("w", g.quit_value(3, p013) - (4*a + b - 4*a*b)/((1+a)*(1+b)))
x2 = sp.symbols("x2")
e, s = g.honest(p013)
chk("c2", e[2] + s*x2 - (x2 + 3*a + 3*b - 3*d - 3*a*b - a*d + 2*b*d - a*b*d)/((1+a)*(1+b)*(1+d)))
print("absorbed reward of player 0, 1, 3 at {0,1,3} (times (1+a)(1+b)(1+d)):",
      [sp.expand(sp.simplify(e[i]*(1+a)*(1+b)*(1+d))) for i in (0, 1, 3)])

# ---------- a date with players 1,3 active
t, w, c0, c2 = sp.symbols("t w c0 c2")
z1, z3 = sp.symbols("z1 z3")
print("H on {1,3}:", [sp.expand(g.H(i, [0, z1, 0, z3])) for i in range(4)])
sol = sp.solve([g.H(1, [0, z1, 0, z3]) + t, g.H(3, [0, z1, 0, z3]) - w], [z1, z3], dict=True)
print("odds:", sol)
z1v, z3v = w/3, t/5
p13 = [0, z1v/(1+z1v), 0, z3v/(1+z3v)]
e, s = g.honest(p13)
chk("survival 15/((3+w)(5+t))", s - 15/((3+w)*(5+t)))
Cc = [c0, -t, c2, w]
Y = [sp.together(e[i] + s*Cc[i]) for i in range(4)]
chk("t' (S7)", -Y[1] - 2*t/(5+t)); chk("w' (S7)", Y[3] - w/(3+w))
chk("c0' (S8)", Y[0] - s*(c0 - w/3 + 3*t/5 - 2*t*w/15))
chk("c2' (S8)", Y[2] - s*(c2 + w - 3*t/5 + 2*t*w/15))
chk("inactive 0 threshold (S9)", g.H(0, [0, z1v, 0, z3v]) - (5*w/3 - 7*t/5 + 2*t*w/5))
chk("inactive 2 threshold (S9)", g.H(2, [0, z1v, 0, z3v]) - (-2*w + 3*t/5 + 2*t*w/15))
F0 = lambda c0, t, w: c0 + t - w/2 - t*w/26
F2 = lambda c2, t, w: c2 - t + 3*w/2 + 3*t*w/26
chk("F0' = s F0", F0(Y[0], -Y[1], Y[3]) - s*F0(c0, t, w))
chk("F2' = s F2", F2(Y[2], -Y[1], Y[3]) - s*F2(c2, t, w))
# closed forms: induction step
n = sp.symbols("n")
al, be = sp.symbols("al be")   # al = (2/5)^n, be = (1/3)^n
tn = 3*t*al/(3 + t - t*al); wn = 2*w*be/(2 + w - w*be)
tn1 = 3*t*(al*sp.Rational(2, 5))/(3 + t - t*al*sp.Rational(2, 5)); wn1 = 2*w*(be/3)/(2 + w - w*be/3)
chk("t_n closed form step", 2*tn/(5 + tn) - tn1)
chk("w_n closed form step", wn/(3 + wn) - wn1)
Sn = 6/((3 + t - t*al)*(2 + w - w*be))
Sn1 = 6/((3 + t - t*al*sp.Rational(2, 5))*(2 + w - w*be/3))
chk("S_n closed form step", Sn*15/((3 + wn)*(5 + tn)) - Sn1)
# slacks at iterate n: continuation C_n, thresholds with (t_n,w_n)
F0s, F2s = sp.symbols("F0s F2s")
c0n = Sn*F0s - tn + wn/2 + tn*wn/26
c2n = Sn*F2s + tn - 3*wn/2 - 3*tn*wn/26
chk("G_0,n", c0n - (5*wn/3 - 7*tn/5 + 2*tn*wn/5) - (Sn*F0s + 2*tn/5 - 7*wn/6 - 47*tn*wn/130))
chk("G_2,n", c2n - (-2*wn + 3*tn/5 + 2*tn*wn/15) - (Sn*F2s + 2*tn/5 + wn/2 - 97*tn*wn/390))

# ---------- the three single-player stretches
M = [[g.R[frozenset([j])][i] for i in range(4)] for j in range(4)]
print("solo columns M_j:", M)
zz = sp.symbols("zz")
V0 = [0, 0, v, zz]
u0 = sp.solve(M[0][2] + (V0[2] - M[0][2])/sp.symbols("u"), sp.symbols("u"))[0]
chk("survival of the player-0 stretch", u0 - (3 - v)/3)
V1 = [sp.together(M[0][i] + (V0[i] - M[0][i])/u0) for i in range(4)]
chk("end of player-0 stretch", sp.Matrix(V1) - sp.Matrix([0, 2*v/(3-v), 0, (v + 3*zz)/(3-v)]))
u = sp.symbols("u")
u2 = sp.solve(sp.together(M[2][3] + (V1[3] - M[2][3])/u), u)[0]
chk("survival of the player-2 stretch", u2 - (3 - 2*v - 3*zz)/(3 - v))
V2 = [sp.together(M[2][i] + (V1[i] - M[2][i])/u2) for i in range(4)]
chk("end of player-2 stretch", sp.Matrix(V2) - sp.Matrix([2*(v + 3*zz)/(3 - 2*v - 3*zz), 3*(v + zz)/(3 - 2*v - 3*zz), 0, 0]))
u3 = sp.solve(sp.together(M[3][1] + (V2[1] - M[3][1])/u), u)[0]
chk("survival of the player-3 stretch", u3 - (3 - 3*v - 4*zz)/(3 - 2*v - 3*zz))
V3 = [sp.together(M[3][i] + (V2[i] - M[3][i])/u3) for i in range(4)]
chk("end of player-3 stretch (S15)", sp.Matrix(V3) - sp.Matrix([(3*zz - v)/(3 - 3*v - 4*zz), 0, 3*(v + zz)/(3 - 3*v - 4*zz), 0]))
chk("product of survivals", u0*u2*u3 - (3 - 3*v - 4*zz)/3)
# coordinate 0 on the player-3 stretch reaches zero at survival u3' ; compare
u3b = sp.solve(sp.together(M[3][0] + (V2[0] - M[3][0])/u), u)[0]
print("player-3 stretch: survival at which coordinate 0 would vanish minus u3 =", sp.factor(u3b - u3))
Aa = sp.symbols("Aa")
vs = sp.solve(sp.Eq(V3[0], Aa), v)[0]
chk("v (S16)", vs - (3*zz - 3*Aa + 4*Aa*zz)/(1 - 3*Aa))
# joining payoffs r_i({i,j})
print("joining payoffs r_i({i,j}) by actor j:", {j: {i: g.R[frozenset([i, j])][i] for i in range(4) if i != j} for j in range(4)})
print("max |r| =", max(abs(x) for S in g.R for x in g.R[S]))
print("ALL OK" if ok else "SOME FAILED")
