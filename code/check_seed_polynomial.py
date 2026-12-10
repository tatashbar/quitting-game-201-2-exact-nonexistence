# Section 6: the polynomial whose root is d_*.  usage: python3 check_seed_polynomial.py
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from seed_family import *
x = sp.symbols("d")
sdx = seed(x)
Rx = sp.cancel(sp.together(sdx["R"]))
num, den = sp.fraction(Rx)
fac = sp.factor_list(num)
print("constant", fac[0])
for f, m in fac[1]:
    P = sp.Poly(f, x)
    print("degree", P.degree(), "mult", m)
    print(P.all_coeffs())
facd = sp.factor_list(den)
print("den constant", facd[0], [(sp.Poly(f, x).degree(), m) for f, m in facd[1]])
big = [sp.Poly(f, x) for f, m in fac[1] if sp.Poly(f, x).degree() > 1][0]
lo = sp.Rational(DM.numerator, DM.denominator); hi = sp.Rational(DP.numerator, DP.denominator)
print("signs of P at d-, d+:", sp.sign(big.eval(lo)), sp.sign(big.eval(hi)))
print("number of real roots of P:", big.count_roots(), " in (0,1/100):", big.count_roots(0, sp.Rational(1,100)))
print("irreducible:", big.is_irreducible)
