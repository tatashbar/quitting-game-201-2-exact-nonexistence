# Section 6: (1) signs of the residual at the end points of the bracket (exact rationals);
# (2) all strict inequalities used in the proofs, on the whole bracket (rational interval arithmetic);
# (3) the cycle at rational parameters checked against the one-date game computed from the payoff table.
# usage: python3 check_seed_interval.py payoffs_201_2.json
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import game201 as g
from seed_family import *

g.load(sys.argv[1])
ok = True


def chk(name, cond):
    global ok
    ok = ok and bool(cond)
    print(("OK   " if cond else "FAIL ") + name)


def dec(x, n=40):
    x = Fr(x); sgn = "-" if x < 0 else ""; x = abs(x)
    ip = x.numerator // x.denominator
    fp = x - ip
    return sgn + str(ip) + "." + str((fp.numerator * 10**n) // fp.denominator).zfill(n)


def sci(x, n=12):
    x = Fr(x)
    if x == 0:
        return "0"
    e = 0; y = abs(x)
    while y >= 10: y /= 10; e += 1
    while y < 1: y *= 10; e -= 1
    return ("-" if x < 0 else "") + dec(y, n) + "e%d" % e


# (1)
sm, sp_ = seed(DM), seed(DP)
print("R(d-) =", sci(sm["R"]), "  R(d+) =", sci(sp_["R"]))
chk("R(d-) > 0 > R(d+)", sm["R"] > 0 > sp_["R"])
print("d- =", dec(DM, 45)); print("d+ =", dec(DP, 45)); print("d+ - d- =", sci(DP - DM))
chk("0 < d- < d+ < 3/1000", 0 < DM < DP < Fr(3, 1000))

# (2)
I = Iv(DM, DP)
s = seed(I)
for k in ("q", "o0", "o1", "o3", "z", "c0", "t", "w", "F0", "S", "A", "v", "x2", "H2", "c2", "F2", "B2", "R", "th0", "th2", "th3"):
    print("  %-4s in %r" % (k, s[k]))
pos = lambda x: x.lo > 0
chk("E > 0", pos(s["E"]))
chk("0 < q < 1/100", pos(s["q"]) and s["q"].hi < Fr(1, 100))
chk("odds at the {0,1,3} date positive and below 1/100", all(pos(s[k]) and s[k].hi < Fr(1, 100) for k in ("o0", "o1", "o3")))
chk("0 < t < 1/100 and 0 < w < 1/100", pos(s["t"]) and pos(s["w"]) and s["t"].hi < Fr(1, 100) and s["w"].hi < Fr(1, 100))
chk("player 2 at the {0,1,3} date: x2 - H2 > 9/100", (s["x2"] - s["H2"]).lo > Fr(9, 100))
chk("F0 > 0 and F2 > 0", pos(s["F0"]) and pos(s["F2"]))
chk("A > 0, B2 > 0, A < 1/3", pos(s["A"]) and pos(s["B2"]) and s["A"].hi < Fr(1, 3))
g0 = s["A"] - 7*s["w"]/6 - 47*s["t"]*s["w"]/130
g2 = s["B2"] - 97*s["t"]*s["w"]/390
print("  A - 7w/6 - 47tw/130 in", g0, "   B2 - 97tw/390 in", g2)
chk("A - 7w/6 - 47tw/130 > 3/2000", g0.lo > Fr(3, 2000))
chk("B2 - 97tw/390 > 3/40", g2.lo > Fr(3, 40))
chk("v > 0, z > 0", pos(s["v"]) and pos(s["z"]))
chk("3z - v > 0", pos(3*s["z"] - s["v"]))
chk("3 - 3v - 4z > 0", pos(3 - 3*s["v"] - 4*s["z"]))
chk("0 < theta_j < 1/20", all(pos(s[k]) and s[k].hi < Fr(1, 20) for k in ("th0", "th2", "th3")))
tsum = s["th0"]/(1 - s["th0"]) + s["th2"]/(1 - s["th2"]) + s["th3"]/(1 - s["th3"])
print("  sum theta_j/(1-theta_j) in", tsum)
chk("sum theta_j/(1-theta_j) < 1/11", tsum.hi < Fr(1, 11))
# opponents' absorption at the {0,1,3} date
p = [s["o0"]/(1 + s["o0"]), s["o1"]/(1 + s["o1"]), Iv(0), s["o3"]/(1 + s["o3"])]
for i in range(4):
    prod = Iv(1)
    for j in range(4):
        if j != i:
            prod = prod*(1 - p[j])
    x = 1 - prod
    print("  1 - prod_{j != %d}(1-p_j) at the {0,1,3} date in" % i, x)
    chk("  > 1/300", x.lo > Fr(1, 300))
print("  R on the bracket in [%s, %s]" % (sci(s["R"].lo), sci(s["R"].hi)))
chk("|R| < 10^-24 on the bracket", s["R"].lo > -Fr(1, 10**24) and s["R"].hi < Fr(1, 10**24))
# all values in [-4,4]: follows from the convex-combination argument; check the explicit vectors anyway
for nm, vec in (("Z", [Iv(0), Iv(0), s["v"], s["z"]]), ("X", [Iv(0), -2*s["q"], s["x2"], 2*s["q"]]),
                ("C", [s["c0"], -s["t"], s["c2"], s["w"]]), ("B", [s["A"], Iv(0), s["B2"], Iv(0)])):
    chk("%s in [-4,4]^4 (indeed in [-1/10, 1/10]^4)" % nm, all(x.lo > -Fr(1, 10) and x.hi < Fr(1, 10) for x in vec))

# (3) the cycle against the table, at rational parameters
dsimple = simplest_between(DM, DP)
print("simplest fraction in the bracket:", dsimple, " R =", sci(seed(dsimple)["R"]))
for dl in (DM, DP, dsimple, (DM + DP)/2):
    for (N, h) in ((1, Fr(1, 2)), (3, Fr(1, 50)), (8, Fr(1, 100))):
        pf = profile(dl, N, h)
        P, W = pf["P"], pf["W"]
        L = len(P)
        good = True
        maxgain_arc = Fr(0)
        for k in range(L):
            nxt = W[(k + 1) % L]
            e, sv = g.honest(P[k])
            cur = [e[i] + sv*nxt[i] for i in range(4)]
            if k == 0:
                # the current value of the first date with continuation W_1 is C_N
                good = good and cur == Cn(pf["sd"], N)
            else:
                good = good and cur == W[k]
            for i in range(4):
                Qv = g.quit_value(i, P[k]); Cv = g.cont_reward(i, P[k]) + g.lam(i, P[k])*nxt[i]
                if P[k][i] > 0:
                    good = good and Qv == Cv
                elif pf["lab"][k][0] == "s":
                    good = good and W[k][i] >= 0 and Qv <= 4*h and Cv == W[k][i]
                    maxgain_arc = max(maxgain_arc, Qv - W[k][i])
                else:
                    good = good and Qv <= Cv
        # seam discrepancy
        D = [Cn(pf["sd"], N)[i] - W[0][i] for i in range(4)]
        Bv = [pf["sd"]["A"], 0, pf["sd"]["B2"], 0]
        dN = max(abs(Cn(pf["sd"], N)[i] - Bv[i]) for i in range(4))
        good = good and dN <= Fr(1, 15)*Fr(2, 5)**N
        good = good and [D[i] - (Cn(pf["sd"], N)[i] - Bv[i]) for i in range(4)] == [0, 0, pf["sd"]["R"], 0]
        chk("cycle from the table, delta=%s.., N=%d, h=%s, period %d, steps %s" % (dec(dl, 12), N, h, L, pf["ms"]), good)
# cluster slacks at many n, and the inequality chain used in the text
sd = seed(dsimple)
good = True
for n in range(0, 200):
    c = Cn(sd, n); tn, wn = tn_wn(sd["t"], sd["w"], n)
    om = [0, wn/3, 0, tn/5]
    good = good and c[0] - g.H(0, om) > Fr(3, 2000) and c[2] - g.H(2, om) > Fr(3, 40)
    good = good and g.H(1, om) == c[1] and g.H(3, om) == c[3]
    good = good and tn <= sd["t"]*Fr(2, 5)**n and wn <= sd["w"]*Fr(1, 3)**n
    Bv = [sd["A"], 0, sd["B2"], 0]
    good = good and max(abs(c[i] - Bv[i]) for i in range(4)) <= 8*(sd["t"]/3*Fr(2, 5)**n + sd["w"]/2*Fr(1, 3)**n)
chk("200 dates of the {1,3} run: equalities, slacks, decay, distance to B", good)
print("ALL OK" if ok else "SOME FAILED")
