# Section 4, checks 7b: the clock at dates with support {0,2,3}, with the hypothesis 0 <= T' built in by h = 7 a y/(3-2a), 0<=y<=1.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove_alt
Rt = sp.Rational
f, g_, h = s, b, c
th = [restrict(H(i), 13) for i in (0, 2, 3)]
cur = [restrict(A(i), 13)/sp.prod([1 + z[j] for j in (0, 2, 3) if j != i]) for i in (0, 2, 3)]
Psi = lambda v: -v[0] - Rt(6, 5)*v[1] - Rt(13, 6)*v[2]
D13 = (1 + a)*(1 + g_)*(1 + h)
Pp = sp.expand(sp.simplify(30*D13*(Psi(th) - Psi(cur))))
y, r, x = sp.symbols("y r x", nonnegative=True)
target = Pp - (a + g_ + h)/8
tq = sp.expand(sp.simplify(target.subs(h, 7*a*y/(3 - 2*a))*(3 - 2*a)**2))
for big, small, capb, caps_ in ((a, g_, 1, Rt(4, 3)), (g_, a, Rt(4, 3), 1)):
    sub = {big: r, small: r*x}
    p = sp.expand(sp.cancel(tq.subs(sub, simultaneous=True)/r))
    aa = sub[a]
    alts = [sp.expand(7*aa*(1 - y) - Rt(7, 3)),              # T' > 7/3
            sp.expand(7*aa*y - Rt(4, 3)*(3 - 2*aa)),         # h > 4/3
            sp.expand(r*x - caps_)]                          # the smaller odd above its cap
    prove_alt(p, alts, (r, x, y), [(0, capb), (0, 1), (0, 1)], name="clock, chart largest=%s" % big)
print("240*98/9 =", 240*Rt(98, 9), "<= 2700")
