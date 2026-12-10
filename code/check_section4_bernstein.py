# Section 4, checks 7: Propositions C and D -- norm, budget, clock, gain at dates of class R, exits.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove, prove_alt
Rt = sp.Rational
f, g_, h = s, b, c
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name, flush=True)

S = sp.Matrix([[6873, 6222, 12365], [6222, 6817, 11990], [12365, 11990, 27507]])
J = sp.Matrix([[0, 3, -7], [-7, 0, 3], [5, -4, 0]])
Wm = sp.Matrix([[8, -7, -4], [-7, 9, 5], [-4, 5, 6]])
ok("J^T S J = 151^2 W", J.T*S*J == 151**2*Wm)
print("  det J =", J.det(), "; leading minors of W:", [Wm[:k, :k].det() for k in (1, 2, 3)],
      "; leading minors of S:", [S[:k, :k].det() for k in (1, 2, 3)])
ell = sp.Matrix([-1, -Rt(6, 5), -Rt(13, 6)])
dn = 151**2*(ell.T*S.inv()*ell)[0]
print("  151^2 l^T S^-1 l =", dn, "< 25/4:", dn < Rt(25, 4))
def quad(v):
    v = sp.Matrix(v)
    return sp.expand((v.T*S*v)[0])

LAM = sp.expand(-sum(B(i) + z[i]*A(i) for i in (1, 2, 3)))
which = sys.argv[1:] or ["P1", "P2", "P4", "P5", "X", "P3"]

# ---------------- dates with support {0,2,3}: odds a, g, h
if "P1" in which or "P2" in which or "P4" in which:
    th = [restrict(H(i), 13) for i in (0, 2, 3)]
    N = [sp.expand(restrict(A(i), 13)*(1 + z[i])) for i in (0, 2, 3)]
    D13 = (1 + a)*(1 + g_)*(1 + h)
    lam13 = restrict(LAM, 13)
    P1 = sp.expand(D13**2*quad(th) - quad(N))
    P2 = sp.expand(Rt(81, 100)*(D13 - 1)**2*quad(th) - 151**2*lam13**2)
    r, x1, x2 = sp.symbols("r x1 x2", nonnegative=True)
    caps = {a: 1, g_: Rt(4, 3), h: Rt(26, 35)}
    charts = [(a, g_, h), (g_, a, h), (h, a, g_)]
    for (big, o1, o2) in charts:
        sub = {big: r, o1: r*x1, o2: r*x2}
        bx = [(0, caps[big]), (0, 1), (0, 1)]
        if "P1" in which:
            p = sp.cancel(P1.subs(sub, simultaneous=True)/r**2)
            prove(sp.expand(p), (r, x1, x2), bx, name="norm nondecreasing, chart largest=%s" % big)
        if "P2" in which:
            p = sp.cancel(P2.subs(sub, simultaneous=True)/r**4)
            lam_r = sp.cancel(lam13.subs(sub, simultaneous=True)/r**2)
            # either the squared inequality, or lambda < 0 on the box
            prove_alt(sp.expand(p), [sp.expand(-lam_r)], (r, x1, x2), bx, name="budget, chart largest=%s" % big)
if "P4" in which:
    Psi = lambda v: -v[0] - Rt(6, 5)*v[1] - Rt(13, 6)*v[2]
    cur = [restrict(A(i), 13)/sp.prod([1 + z[j] for j in (0, 2, 3) if j != i]) for i in (0, 2, 3)]
    Pp = sp.expand(sp.simplify(30*D13*(Psi(th) - Psi(cur))))
    C0 = a*(43 - 73*a) + h*(-18 + 133*a - a**2) + h**2*(102 + 174*a + 72*a**2)
    L_ = 5 - 17*a - 203*a**2 + h*(197 + 283*a - 131*a**2) + h**2*(102 + 174*a + 72*a**2)
    A_ = (1 + h)*(170 + 40*a - 130*a**2)
    ok("clock polynomial P = C0 + L g + A g^2", sp.expand(Pp - (C0 + L_*g_ + A_*g_**2)) == 0)
    # The inequality for the clock, P >= (a+g+h)/8 when 0 <= T' <= 7/3, is tested in check_section4_clock.py
    # (in the coordinates h = 7ay/(3-2a) and in two radial charts; a test in the coordinates (a, g, h)
    # does not terminate near the origin, where P vanishes).
    print("  30*D <= 30*2*(7/3)^2 =", 30*2*Rt(49, 9), "; 8*30*98/9 =", 8*30*Rt(98, 9), "<= 2700")
    Pmax = Rt(6, 5) + Rt(6, 5)*Rt(7, 3) + Rt(13, 6)*Rt(8, 7); Pmin = -4 - Rt(6, 5)*3 - Rt(13, 6)
    print("  Psi range:", Pmin, Pmax, "; 2700*(max-min) =", 2700*(Pmax - Pmin), "<= 94320:", 2700*(Pmax - Pmin) <= 94320)

# ---------------- dates of class R: odds a, f, g, h (a = 0 at {1,2,3})
if "P5" in which:
    PhiR = sp.expand(-H(1) - H(2) - H(3))
    Dall = D()
    gain = sp.expand((Dall - 1)*PhiR - LAM)            # = D*(Phi' - Phi)
    box = [(0, Rt(53, 117)), (0, 1), (0, Rt(4, 3)), (0, Rt(2, 5))]
    prove(sp.expand(gain - f*g_*(1 + a)*(1 + h)), (a, f, g_, h), box, name="gain at R >= p1 p2")
    prove(sp.expand(gain - f), (a, f, g_, h), box, name="D*gain at R >= f")
    print("  a cap:", (Rt(7, 3) + 3*Rt(2, 5))/(7 + 2*Rt(2, 5)))
    co = sp.Poly(sp.expand(-H(2)), f).all_coeffs()
    print("  -theta2 = f*(", sp.factor(co[0]), ") +", sp.factor(co[1]))

# ---------------- exits of a run of {0,2,3}-dates into {0,2} / {0,1,2}
if "X" in which:
    x_, U_, W_ = sp.symbols("x_ U_ W_", nonnegative=True)
    q = quad([x_, -U_, W_])
    print("  v^T S v at (x,-U,W):", q)
    # W >= 0: 0 <= x <= 9U/14, 0 <= W <= 5U/7; convex => maximum at a vertex
    vals = [q.subs({x_: xx, W_: ww, U_: 1}) for xx in (0, Rt(9, 14)) for ww in (0, Rt(5, 7))]
    print("  vertex values / U^2:", vals)
    ok("W>=0 exit: even (9/10)u <= (3/5) U", max(vals) <= (151*Rt(10, 9)*Rt(3, 5))**2)
    w_ = sp.symbols("w_", nonnegative=True)
    q2 = quad([x_, -U_, -w_])
    print("  v^T S v at (x,-U,-w) minus value at x=0:", sp.factor(q2 - q2.subs(x_, 0)))
    print("  at x=0:", q2.subs(x_, 0), "; (151*10/9)^2 =", (151*Rt(10, 9))**2, float((151*Rt(10, 9))**2))
    print("  15/(28-14/3) =", 15/(28 - Rt(14, 3)), "; 21/(28-14/3) =", 21/(28 - Rt(14, 3)))

# ---------------- exit of a run of {0,2,3}-dates into a date of class R
if "P3" in which:
    r, x1, x2, x3 = sp.symbols("r x1 x2 x3", nonnegative=True)
    for mask in (14, 15):
        vs = [z[j] for j in range(4) if (mask >> j) & 1]
        Dm = sp.prod([1 + v for v in vs])
        Nn = {i: sp.expand(restrict(A(i), mask)*(1 + z[i])) for i in range(4)}   # N_i = D * Q_i (for active i)
        N0 = sp.expand(restrict(A(0), mask)*sp.prod([1 + z[j] for j in range(4) if (mask >> j) & 1 and j != 0])
                       * (1 if mask == 15 else 1))
        if mask == 14:
            # player 0 inactive: D0 = D, lower endpoint of v0 is alpha0/D
            N0 = sp.expand(restrict(A(0), mask))
        else:
            N0 = Nn[0]
        Fq = sp.expand(-Nn[1] - Nn[2] - Nn[3])
        low = sp.expand(151**2*Fq**2 - Rt(81, 100)*quad([N0, Nn[2], Nn[3]]))
        Jd = sp.expand(28*Dm + 2*Nn[2]); Jn = sp.expand(-3*(5*Nn[2] + 7*Nn[3]))
        up = sp.expand(151**2*(Fq*Jd)**2 - Rt(81, 100)*quad([Jn*Dm, Nn[2]*Jd, Nn[3]*Jd]))
        th2 = restrict(H(2), mask)
        capsR = {a: Rt(53, 117), f: 1, g_: Rt(4, 3), h: Rt(2, 5)}
        for big in vs:
            others = [v for v in vs if v != big]
            ratios = [x1, x2, x3][:len(others)]
            sub = {big: r}
            for o, xr in zip(others, ratios):
                sub[o] = r*xr
            V = (r,) + tuple(ratios)
            bx = [(0, capsR[big])] + [(0, 1)]*len(others)
            pF = sp.expand(sp.cancel(Fq.subs(sub, simultaneous=True)/r))
            prove(pF, V, bx, name="R %d chart %s: F >= 0" % (mask, big))
            pl = sp.expand(sp.cancel(low.subs(sub, simultaneous=True)/r**2))
            # alternatives: theta2 < -7/3 ; an odd above its cap
            alts = [sp.expand(-Rt(7, 3) - th2.subs(sub, simultaneous=True))]
            for o, xr in zip(others, ratios):
                alts.append(sp.expand(r*xr - capsR[o]))
            # v0 above the bound of part (d): N0/D > Jn/Jd  <=>  N0*Jd - Jn*D > 0 ; divide by r
            gap = sp.expand(sp.cancel((N0*Jd - Jn*Dm).subs(sub, simultaneous=True)/r))
            if mask == 15:
                prove_alt(pl, alts + [gap], V, bx, name="R 15 chart %s: Phi >= (9/10)u" % big)
            else:
                pu = sp.expand(sp.cancel(up.subs(sub, simultaneous=True)/r**2))
                prove_alt(pl, alts + [gap], V, bx, name="R 14 chart %s: lower endpoint" % big)
                prove_alt(pu, alts + [gap], V, bx, name="R 14 chart %s: upper endpoint" % big)
