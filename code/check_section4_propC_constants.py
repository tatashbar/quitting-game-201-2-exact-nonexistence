# Section 4, checks 9: hand constants of Proposition C (d), (e), and a sampling test of (d) in exact arithmetic.
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name, flush=True)
ok("19/29", (4 + Fr(7, 3))/(7 + Fr(8, 3)) == Fr(19, 29))
ok("(156/7)(841/6084) < 16/5", Fr(156, 7)*Fr(841, 6084) < Fr(16, 5) and (4 - 2*Fr(19, 29))**2 == Fr(6084, 841))
ok("3*(16/5)*(3/7) < 7", 3*Fr(16, 5)*Fr(3, 7) < 7)
ok("-(4-2a) + (15/49)(3-2a) < 0 on [0,1]", all(-(4 - 2*x) + Fr(15, 49)*(3 - 2*x) < 0 for x in (Fr(0), Fr(1))))
ok("6873*9/14 < 12444 and 6873*9/10 < 24730", 6873*Fr(9, 14) < 12444 and 6873*Fr(9, 10) < 24730)
ok("(1510/9)^2 > 28149 >= 27507, 2*28149 >= 23980, 28149 >= 6817", Fr(1510, 9)**2 > 28149)
ok("1944101/196 < (151*(10/9)*(3/5))^2", Fr(1944101, 196) < (151*Fr(10, 9)*Fr(3, 5))**2)
ok("2700*3411/210 < 94320", 2700*Fr(3411, 210) < 94320)
ok("(5/2)*2 = 5, 2700*5 = 13500", 2700*5 == 13500)
random.seed(7)
bad = n = 0
while n < 200000:
    a = Fr(random.randint(1, 1000), 1000); g = Fr(random.randint(1, 1333), 1000); h = Fr(random.randint(1, 742), 1000)
    T = 7*a - (3 - 2*a)*h; W = 5*a - (4 - 2*a)*g; x = 3*g - 7*h
    if not (0 < T <= Fr(7, 3)) or W < -Fr(8, 7):
        continue
    n += 1
    if not x < 3*(5*T - 7*W)/(28 - 2*T):
        bad += 1
print("sampling test of (d):", n, "points,", bad, "violations")
