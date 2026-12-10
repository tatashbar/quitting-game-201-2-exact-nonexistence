# Checks of Section A.10 (from the limit to an equilibrium; end of the proof): exact checks of the identities and
# inequalities printed there.  Fractions only; the random data are rational and every comparison is exact.
# Random tests are tests of identities that are proved in the text; they are evidence, not proofs.
# Run:  python3 -I check_appendixA_A10_limit.py
import sys, os, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from appendix_polys import R, step, Qnum, subsets, check_json

NPASS = 0
NFAIL = 0
def ok(name, cond):
    global NPASS, NFAIL
    if cond:
        NPASS += 1
        print("PASS ", name)
    else:
        NFAIL += 1
        print("FAIL ", name)

print("table agrees with the JSON file of the appendix:", check_json())
random.seed(20261210)
J = [0, 1, 2, 3]
CAP = [Fr(1, 2), Fr(1, 2), Fr(4, 7), Fr(4, 7)]
RHO = Fr(9, 196)

def rnd(lo, hi, den=97):
    k = random.randint(0, den)
    return lo + (hi - lo) * Fr(k, den)

def rand_p(zero_prob=0.3):
    return [Fr(0) if random.random() < zero_prob else rnd(Fr(0), CAP[i]) for i in J]

def hazard(p):
    s = Fr(1)
    for x in p:
        s *= (1 - x)
    return 1 - s

# opponents' objects at one date, for player i:  w = Pr(no opponent quits), beta = sum over nonempty sets S
# of opponents of Pr(exactly S) r_i(S), Q = payoff from quitting
def w_beta(i, p):
    oth = [j for j in J if j != i]
    w = Fr(1)
    for j in oth:
        w *= (1 - p[j])
    beta = Fr(0)
    for S in subsets(oth):
        if not S:
            continue
        pr = Fr(1)
        for j in oth:
            pr *= p[j] if j in S else (1 - p[j])
        beta += pr * R[frozenset(S)][i]
    return w, beta

# ---------------------------------------------------------------------------------------------------------
print("\n1. constants")
ok("1 - rho = 187/196", 1 - RHO == Fr(187, 196))
ok("rho = (1/2)^2 (3/7)^2", RHO == Fr(1, 2) ** 2 * Fr(3, 7) ** 2)
# Lemma chain (i): b > 1 - rho/2 and 1 - b >= rho (1 - a) give a > 1/2:  1 - a <= (1-b)/rho < 1/2
ok("anchor: (rho/2)/rho = 1/2", (RHO / 2) / RHO == Fr(1, 2))
ok("anchor interval inside (0,1)", 0 < 1 - RHO / 2 < 1 - RHO / 4 < 1)

# ---------------------------------------------------------------------------------------------------------
print("\n2. one date: Y = F + (1-h) X  equals  p_i Q_i + (1-p_i) N_i,  N_i = beta + w X_i; bounds (bq)")
good = True
goodb = True
for trial in range(300):
    p = rand_p()
    X = [rnd(Fr(-4), Fr(4)) for _ in J]
    Y = step(p, X)                      # F(p) + (1-h) X, from the table
    for i in J:
        w, beta = w_beta(i, p)
        N = beta + w * X[i]
        Q = Qnum(i, p)
        if p[i] * Q + (1 - p[i]) * N != Y[i]:
            good = False
        if not (abs(beta) <= 4 * (1 - w) and abs(Q) <= 4 * (1 - w)):
            goodb = False
ok("total expectation at one date (300 random dates, 4 players)", good)
ok("|beta| <= 4(1-w) and |Q_i| <= 4(1-w)", goodb)

# ---------------------------------------------------------------------------------------------------------
print("\n3. survival along a chain: prod (1-h) = (1-theta_t)/(1-theta_1) when theta_{t+1}-theta_t = (1-theta_t) h")
good = True
for trial in range(50):
    th = [rnd(Fr(0), Fr(1, 2))]
    hs = []
    for t in range(30):
        h = rnd(Fr(1, 100), Fr(187, 196))
        hs.append(h)
        th.append(th[-1] + (1 - th[-1]) * h)
    prod = Fr(1)
    for t in range(30):
        prod *= (1 - hs[t])
        if prod != (1 - th[t + 1]) / (1 - th[0]):
            good = False
        if not (1 - th[t + 1] >= RHO * (1 - th[t])):
            good = False
ok("telescoping survival and 1-b >= rho (1-a)", good)

# ---------------------------------------------------------------------------------------------------------
print("\n4. payoff of the plan 'quit at date u' and of 'never quit' against independent opponents: formula (pure)")
# horizon T: the opponents follow pi(1..T) and never quit after T.  Brute force over the opponents' quit dates.
def opp_law(pi_j, T):
    # law of the quit date of one opponent on {1,...,T} and None (never)
    law = {}
    surv = Fr(1)
    for t in range(1, T + 1):
        law[t] = surv * pi_j[t - 1]
        surv *= (1 - pi_j[t - 1])
    law[None] = surv
    return law

def brute(i, pis, T, u):
    # expected payoff of player i who quits at date u (u = None: never); pis[t-1] = probability vector of date t
    oth = [j for j in J if j != i]
    laws = [opp_law([pis[t][j] for t in range(T)], T) for j in oth]
    tot = Fr(0)
    for dates in itertools.product(*[list(l.keys()) for l in laws]):
        pr = Fr(1)
        for l, d in zip(laws, dates):
            pr *= l[d]
        if pr == 0:
            continue
        fin = [d for d in dates if d is not None]
        m = min(fin) if fin else None
        if u is not None and (m is None or u <= m):
            S = {i} | ({oth[k] for k, d in enumerate(dates) if d == u})
            rew = R[frozenset(S)][i]
        elif m is not None:
            S = {oth[k] for k, d in enumerate(dates) if d == m}
            rew = R[frozenset(S)][i]
        else:
            rew = -1
        tot += pr * rew
    return tot

def formula(i, pis, T, u):
    P = Fr(1)
    acc = Fr(0)
    last = T if u is None else u - 1
    for r in range(1, last + 1):
        w, beta = w_beta(i, pis[r - 1])
        acc += P * beta
        P *= w
    if u is None:
        return acc - P            # P = P_{T+1} = P_infinity for this truncated opponent law
    return acc + P * Qnum(i, pis[u - 1])

good = True
goodmix = True
T = 4
for trial in range(12):
    pis = [rand_p() for _ in range(T)]
    for i in J:
        vals = {}
        for u in list(range(1, T + 1)) + [None]:
            bf = brute(i, pis, T, u)
            fo = formula(i, pis, T, u)
            vals[u] = bf
            if bf != fo:
                good = False
        # a mixed plan mu on {1..T, never}: payoff is the mixture (payoff is affine in the law)
        wts = [Fr(random.randint(0, 5)) for _ in range(T + 1)]
        if sum(wts) == 0:
            wts[0] = Fr(1)
        tot = sum(wts)
        mu = {u: wts[k] / tot for k, u in enumerate(list(range(1, T + 1)) + [None])}
        mix = sum(mu[u] * vals[u] for u in mu)
        mix2 = sum(mu[u] * formula(i, pis, T, u) for u in mu)
        if mix != mix2:
            goodmix = False
ok("g_u = sum_{r<u} P_r beta_r + P_u Q_i(u), g_inf = sum P_r beta_r - P_inf (12 x 4 x 5 cases, brute force)", good)
ok("mixtures of plans", goodmix)

# ---------------------------------------------------------------------------------------------------------
print("\n5. unrolling: Y(t) = beta_t + w_t Y(t+1) gives Y(1) = sum_{r<u} P_r beta_r + P_u Y(u)")
good = True
for trial in range(50):
    n = 25
    pis = [rand_p() for _ in range(n)]
    for i in J:
        Yn = rnd(Fr(-4), Fr(4))
        Ys = [None] * (n + 2)
        Ys[n + 1] = Yn
        wb = [w_beta(i, pis[t]) for t in range(n)]
        for t in range(n, 0, -1):
            w, beta = wb[t - 1]
            Ys[t] = beta + w * Ys[t + 1]
        P = Fr(1)
        acc = Fr(0)
        for u in range(1, n + 2):
            if Ys[1] != acc + P * Ys[u]:
                good = False
            if u <= n:
                w, beta = wb[u - 1]
                acc += P * beta
                P *= w
ok("unrolled recursion (50 sequences of 25 dates, 4 players)", good)

# ---------------------------------------------------------------------------------------------------------
print("\n6. shortest consecutive intervals of hazard >= C: (blockhaz), sum p1p2 >= M_{1,2}(I), inequality (quant)")
g1 = g2 = g3 = True
for trial in range(40):
    n = 400
    ps = [rand_p(zero_prob=0.5) for _ in range(n)]
    hs = [hazard(p) for p in ps]
    if any(h > Fr(187, 196) for h in hs):
        g1 = False
    C = rnd(Fr(1, 10), Fr(6))
    # greedy intervals
    ints = []
    u = 0
    while True:
        tot = Fr(0)
        v = u
        while v < n and tot + hs[v] < C:
            tot += hs[v]
            v += 1
        if v >= n:
            break
        ints.append((u, v))               # dates u..v (0-based), hazard tot + hs[v] >= C
        hz = tot + hs[v]
        if not (C <= hz < C + hs[v] and hz <= C + Fr(187, 196) and hz < C + 1):
            g1 = False
        # M_{1,2}(I) <= sum over I of p1 p2
        S = Fr(1)
        M = Fr(0)
        raw = Fr(0)
        for t in range(u, v + 1):
            M += S * ps[t][1] * ps[t][2]
            raw += ps[t][1] * ps[t][2]
            S *= (1 - hs[t])
        if not (M <= raw and 0 < S):
            g2 = False
        u = v + 1
    # counting: for every T, k = number of intervals inside {0..T-1}; sum_{t<T} h < k (C + 187/196) + C
    ends = [v for (_, v) in ints]
    cum = Fr(0)
    k = 0
    for Tm in range(1, n + 1):
        cum += hs[Tm - 1]
        while k < len(ends) and ends[k] <= Tm - 1:
            k += 1
        if not (cum < k * (C + Fr(187, 196)) + C):
            g3 = False
        if not (k > (cum - C) / (C + Fr(187, 196))):
            g3 = False
ok("every h <= 187/196 under the caps; C <= hazard of I_j < C + h(v_j) <= C + 187/196 < C + 1", g1)
ok("sum over I of p1 p2 >= M_{1,2}(I)  (0 < S_I <= 1)", g2)
ok("number k of complete intervals up to T exceeds (sum h - C)/(C + 187/196), every T", g3)

# ---------------------------------------------------------------------------------------------------------
print("\n7. supports named in the last remark (Theorem 2 (a) of the paper): no one contains both 1 and 2")
sup = [{1, 3}, {0, 1, 3}, {0}, {2}, {3}]
ok("players 1 and 2 never together", all(not ({1, 2} <= S) for S in sup))

print("\n%d checks pass, %d fail" % (NPASS, NFAIL))
