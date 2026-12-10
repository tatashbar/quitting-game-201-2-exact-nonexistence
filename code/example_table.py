# Section 6: rows of the table of the worked instance.  usage: python3 example_table.py payoffs_201_2.json
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import game201 as g
from seed_family import *
g.load(sys.argv[1])
def rnd(x, n):
    x = Fr(x)*10**n
    k = (2*x.numerator + x.denominator)//(2*x.denominator)
    s = str(abs(k)).zfill(n+1)
    return ("-" if k < 0 else "") + s[:-n] + "." + s[-n:]
dl = simplest_between(DM, DP)
pf = profile(dl, 8, Fr(1, 100))
P = pf["P"]; L = len(P)
V, Wb, reg, info = regret_all_phases(P)
names = {"13": "$\\{1,3\\}$", "013": "$\\{0,1,3\\}$", "0a": "$\\{0\\}$", "0b": "$\\{0\\}$", "s0": "$\\{0\\}$", "s2": "$\\{2\\}$", "s3": "$\\{3\\}$"}
for s in range(L):
    lab = pf["lab"][s].split(":")[0]
    cells = [("$%s$" % rnd(1000*x, 4)) if x else "$0$" for x in P[s]]
    print("$%d$ & %s & %s & %s \\\\" % (s + 1, names[lab], " & ".join(cells), " & ".join("$%s$" % rnd(1000*reg[i][s], 4) for i in range(4))))
print("honest values date 1:", [rnd(V[i][0], 8) for i in range(4)])
print("trial:", [rnd(x, 8) for x in pf["W"][0]])
mx = max((reg[i][s], i, s) for i in range(4) for s in range(L))
print("max", rnd(mx[0], 12), mx[1], mx[2] + 1, " bound", rnd(4*Fr(1,100) + 20*Fr(2,5)**8, 8))
print("Lam honest", rnd(info[0]["Lamb"], 5), [rnd(info[i]["Lam"], 5) for i in range(4)])
sd = pf["sd"]
print("z_j", [rnd(sd[k], 7) for k in ("th0", "th2", "th3")], "m", pf["ms"])
for k in ("q","o0","o1","o3","z","c0","t","w","A","v","x2","c2","B2","F0","F2","S"):
    print(k, rnd(sd[k], 10))
Dv = [Cn(sd, 8)[i] - pf["W"][0][i] for i in range(4)]
print("Delta*1e6", [rnd(x*10**6, 4) for x in Dv])
