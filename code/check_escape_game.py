"""Check of the escape condition (3) of Simon (2007) for game 201/2.

Claim E: for every continuation vector x with 1 < x_i <= 5 (all i), the one-shot
game Gamma_x (payoff x if all continue, raw coalition payoffs otherwise) has no
Nash equilibrium other than 'all continue'.
Each support type (p_i = 0, 0<p_i<1, p_i = 1 per player; not all zero) is one
z3 query over reals (p, x).  Payoffs are read from the payoff file.
Usage: python3 check_escape_game.py payoffs_201_2.json
"""
import json, sys, itertools, time
import z3

path = sys.argv[1]
data = json.load(open(path))
R = [None] + data["masks1_to_15_original"]   # R[mask][player], raw payoffs; never = 0
n = 4
assert all(v == 0 for v in data["mask0_never_original"])
assert all(R[1 << i][i] == 1 for i in range(n))
U = [max([0] + [R[m][i] for m in range(1, 16)]) for i in range(n)]
print("U =", U)

def prob_exact(p, others, A):
    """probability that exactly the set A (subset of others) quits"""
    t = z3.RealVal(1)
    for k in others:
        t = t * (p[k] if (A >> k) & 1 else (1 - p[k]))
    return t

counts = {}
t0 = time.time()
for types in itertools.product((0, 1, 2), repeat=n):   # 0: p=0, 1: interior, 2: p=1
    if all(t == 0 for t in types):
        continue
    s = z3.SolverFor("QF_NRA")
    s.set("timeout", 600000)
    p = [z3.Real("p%d" % i) for i in range(n)]
    x = [z3.Real("x%d" % i) for i in range(n)]
    for i in range(n):
        s.add(x[i] > 1, x[i] <= U[i])
        if types[i] == 0:
            s.add(p[i] == 0)
        elif types[i] == 1:
            s.add(p[i] > 0, p[i] < 1)
        else:
            s.add(p[i] == 1)
    for i in range(n):
        others = [k for k in range(n) if k != i]
        quit_pay = z3.RealVal(0)
        cont_pay = z3.RealVal(0)
        for bits in itertools.product((0, 1), repeat=n - 1):
            A = sum(b << k for b, k in zip(bits, others))
            pr = prob_exact(p, others, A)
            quit_pay = quit_pay + pr * R[A | (1 << i)][i]
            cont_pay = cont_pay + pr * (x[i] if A == 0 else R[A][i])
        if types[i] >= 1:
            s.add(quit_pay >= cont_pay)
        if types[i] <= 1:
            s.add(cont_pay >= quit_pay)
    r = s.check()
    counts[str(r)] = counts.get(str(r), 0) + 1
    if str(r) != "unsat":
        print(types, r, s.model() if str(r) == "sat" else "")
print(counts)
