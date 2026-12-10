# check_appendixA_A2_box.py -- checks of Section A.2. Exact arithmetic (fractions).
# Lemma f2:lem:box: the numbers behind the lower bounds (-6/5, -2, -7/3, -8/7) and the upper bounds (4, 4, 3, 1).
# Lemma f2:lem:hazard needs no number beyond |r_i(S)| <= 4 and r_i({i}) = 0.
import itertools, sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_polys

R = appendix_polys.R
assert appendix_polys.check_json()
assert all(abs(x) <= 4 for v in R.values() for x in v)
assert all(R[frozenset([i])][i] == 0 for i in range(4))

def opp_sets(i):
    oth = [j for j in range(4) if j != i]
    out = []
    for k in range(1, 4):
        for comb in itertools.combinations(oth, k):
            out.append(frozenset(comb))
    # the order used in the text: by the sum of 2^j (the order of Table tab:game)
    return sorted(out, key=lambda S: sum(2**j for j in S))

def name(S):
    return "{" + ",".join(str(j) for j in sorted(S)) + "}"

q = {0: Fr(3, 5), 1: Fr(0), 2: Fr(2, 3), 3: Fr(2, 7)}
floor = {0: Fr(-6, 5), 1: Fr(-2), 2: Fr(-7, 3), 3: Fr(-8, 7)}
for i in range(4):
    avgs = []
    for W in opp_sets(i):
        g = q[i] * R[W | {i}][i] + (1 - q[i]) * R[W][i]
        avgs.append((name(W), g))
    m = min(g for _, g in avgs)
    assert m == floor[i] and m < 0
    print("player %d, q = %s:" % (i, q[i]), ", ".join("%s: %s" % x for x in avgs), " min =", m)
# never quitting pays -1 >= -2 for player 1
assert -1 >= floor[1]

# the constants q are the best constants (not used in the text; for information only)
for i in range(4):
    # the floor as a function of q is the minimum of seven affine functions: check that no rational q with a
    # denominator up to 60 gives more
    best = max((min(Fr(n, d) * R[W | {i}][i] + (1 - Fr(n, d)) * R[W][i] for W in opp_sets(i)), Fr(n, d))
               for d in range(1, 61) for n in range(0, d + 1))
    print("player %d: best constant on denominators <= 60: floor %s at q = %s" % (i, best[0], best[1]))
    if i != 1:
        assert best[0] == floor[i]

# rewards collected while continuing
cmax = {}
for i in range(4):
    vals = [(name(W), R[W][i]) for W in opp_sets(i)]
    cmax[i] = max(v for _, v in vals)
    print("player %d continues, opponents W quit: " % i, ", ".join("%s: %s" % x for x in vals), " max =", cmax[i])
assert cmax[2] == 3 and cmax[3] == 1 and cmax[0] == 4 and cmax[1] == 4
print("ALL CHECKS PASSED")
