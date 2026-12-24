#!/usr/bin/env python3
"""Second program for the paper "Capped delegation of votes is better for the majority than free delegation".

Usage: python3 second_check.py        (Python 3.8 or later, no other packages, less than a minute)

It shares no code with verify.py and works in another way. The names of the voters are forgotten: a state is only the list
of the numbers of votes, and the k voters of the larger side are a random choice of k among all voters. Everything is
exact, except the five rounded probabilities at the end. The program tests
  1. Theorem 1.2 and the influence of the size of the cap for up to 11 voters and 16 delegated votes,
  2. Lemma 5.1: the chances of the states as integrals over independent Poisson processes,
  3. formula (5.1), summed up as in Section 6, against the difference of the two chances,
  4. Lemmas 3.1 and 3.2 with random sequences,
  5. Lemmas 6.1 and 6.2 and Proposition 7.1 with random rational times s and r,
  6. the numbers in Section 8 for a Poisson number of voters with mean 1.
The last line is CONFIRMED if everything is as stated in the paper. Otherwise the program stops with an error."""
import random
from fractions import Fraction as Q
from math import comb, exp, factorial

random.seed(20261224)
ZERO, ONE = Q(0), Q(1)


# ---- 1. lists of votes without names ---------------------------------------------------------------------------------
def lists_after(i, cap, m_max):
    """for m = 0, ..., m_max the law of the increasing list of the votes of i voters after m delegated votes"""
    law = {(1,) * i: ONE}
    yield law
    for _ in range(m_max):
        following = {}
        for votes, q in law.items():
            room = [v for v in votes if v < cap]
            if not room:
                following[votes] = following.get(votes, ZERO) + q
            for v in set(room):
                w = list(votes)
                w.remove(v)
                w = tuple(sorted(w + [v + 1]))
                following[w] = following.get(w, ZERO) + q * Q(room.count(v), len(room))
        law = following
        yield law


remembered = {}


def small_side(votes):
    """entry l: chance that l randomly chosen voters have more votes than the others together, a tie counts one half"""
    if votes not in remembered:
        i, total = len(votes), sum(votes)
        ways = [{} for _ in range(i + 1)]                 # ways[n][s]: number of sets of n voters with s votes
        ways[0][0] = 1
        for v in votes:
            for n in range(i - 1, -1, -1):
                for s, number in ways[n].items():
                    ways[n + 1][s + v] = ways[n + 1].get(s + v, 0) + number
        remembered[votes] = [Q(sum(number * ((2 * s > total) + (2 * s >= total)) for s, number in ways[n].items()), 2 * comb(i, n))
                             for n in range(i + 1)]
    return remembered[votes]


def small_side_free(k, l, m):
    """the same for free delegation, from the binomial distribution"""
    i = k + l
    return sum((comb(m, h) * Q(l, i) ** h * Q(k, i) ** (m - h) * Q((l + h > k + m - h) + (l + h >= k + m - h), 2) for h in range(m + 1)), ZERO)


def capped_table(i, cap, m_max):
    """table[m][l]"""
    table = []
    for law in lists_after(i, cap, m_max):
        row = [ZERO] * (i + 1)
        for votes, q in law.items():
            for l, x in enumerate(small_side(votes)):
                row[l] += q * x
        table.append(row)
    return table


pairs = different = 0
for i, m_max in [(i, 16 if i <= 9 else 12) for i in range(1, 12)]:
    before = None
    for cap in range(1, m_max + 2):
        table = capped_table(i, cap, m_max)
        for l in range(0, (i + 1) // 2):
            k = i - l
            for m in range(1, m_max + 1):
                gain = small_side_free(k, l, m) - table[m][l]
                condition = l > 0 and m >= cap and m >= k - l and m + k - l >= 2 * cap - 2
                assert gain > 0 if condition else gain == 0, ("Theorem 1.2", k, l, m, cap)
                assert before is None or before[m][l] <= table[m][l], ("cap", k, l, m, cap)
                pairs += 1
                different += condition
        before = table
    remembered.clear()
print("Theorem 1.2: %d cases with up to 11 voters, strict in %d; the chance of the smaller side never falls when the cap grows" % (pairs, different))


# ---- 2. and 3. integrals over the Poisson processes ------------------------------------------------------------------
def power_of_exponential(length, n, top):
    """coefficients of (1 + x + x^2/2! + ... + x^(length-1)/(length-1)!)^n up to x^top"""
    out = [ONE] + [ZERO] * top
    for _ in range(n):
        out = [sum((out[a - j] / factorial(j) for j in range(min(a, length - 1) + 1)), ZERO) for a in range(top + 1)]
    return out


def time_integral(i, f, n, c):
    """integral over s > 0 of s^n e^(-(i-f)s) P(Poisson(s) >= c-1)^f"""
    out = ZERO
    for u in range(f + 1):                                # u of the f factors contribute the part with e^(-s)
        for a, x in enumerate(power_of_exponential(c - 1, u, u * (c - 2))):
            out += (-1) ** u * comb(f, u) * x * Q(factorial(n + a), (i - f + u) ** (n + a + 1))
    return out


states = 0
for i, c, m_max in ((2, 2, 1), (3, 2, 2), (3, 3, 5), (4, 3, 6), (4, 4, 7), (5, 2, 4), (5, 3, 6), (6, 4, 6)):
    for m, law in enumerate(lists_after(i, c, m_max)):
        assert m < i * (c - 1)
        for votes, q in law.items():
            f = votes.count(c)
            names = factorial(i)
            x = ONE
            for v in set(votes):
                names //= factorial(votes.count(v))       # number of ways to give the names back
            for v in votes:
                x *= ONE if v == c else Q(1, factorial(v - 1))
            assert q == names * (i - f) * x * time_integral(i, f, sum(v - 1 for v in votes if v < c), c), ("Lemma 5.1", votes, c)
            states += 1
print("Lemma 5.1: %d states" % states)


def closeness(d):
    return ONE if d == 0 else Q(1, 2) if abs(d) == 1 else ZERO


def right_side(k, l, m, c):
    """the double integral in (5.1), with the sum over the full voters as in (6.2)"""
    i = k + l
    out = ZERO
    for f in range(1, min(i - 1, (m - 1) // (c - 1)) + 1):
        rest = m - 1 - f * (c - 1)
        inner = {}                                        # number n of votes from the first processes -> sum over the rest
        for y in range(max(0, f - k), min(f, l) + 1):
            t = power_of_exponential(c - 1, l - y, rest)
            s = power_of_exponential(c - 1, k - f + y, rest)
            for a in range(rest + 1):
                for b in range(rest - a + 1):
                    if not t[a] or not s[b]:
                        continue
                    free = rest - a - b
                    for z in range(free + 1):             # z free votes for the smaller side
                        d = (c * (f - y) + k - f + y + b + free - z) - (c * y + l - y + a + z)
                        g = closeness(d)
                        if g:
                            inner[a + b] = inner.get(a + b, ZERO) + comb(l, y) * comb(k, f - y) * (i * y - l * f) * g * t[a] * s[b] \
                                * Q(l ** z * k ** (free - z), factorial(z) * factorial(free - z)) * Q(factorial(free), i ** (free + 1))
        for n, x in inner.items():
            out += x * time_integral(i, f, n, c)
    return out


equal = 0
for k, l, c, m in ((2, 1, 3, 3), (2, 1, 4, 5), (3, 1, 2, 3), (3, 1, 3, 6), (3, 2, 2, 4), (3, 2, 3, 7), (4, 2, 3, 6), (4, 3, 2, 5), (4, 3, 4, 9), (5, 2, 3, 8), (5, 4, 3, 7)):
    left = small_side_free(k, l, m) - capped_table(k + l, c, m)[m][l]
    assert left == right_side(k, l, m, c) and left >= 0, ("formula (5.1)", k, l, c, m)
    equal += left > 0
print("formula (5.1): both sides agree in 11 cases, in %d of them they are positive" % equal)


# ---- 4. and 5. the inequalities --------------------------------------------------------------------------------------
def product(x, y, top):
    out = [ZERO] * (top + 1)
    for a, p in enumerate(x[:top + 1]):
        if p:
            for b, q in enumerate(y[:top + 1 - a]):
                out[a + b] += p * q
    return out


def smaller(x, y):
    """X before Y in the likelihood ratio order, for lists of weights of equal length"""
    return all(x[a] * y[b] <= x[b] * y[a] for a in range(len(x)) for b in range(a + 1))


def concave(x):
    return smaller(x + [ZERO], [ZERO] + x)


def random_concave(n):
    ratios = sorted((Q(random.randint(1, 12), random.randint(1, 12)) for _ in range(n)), reverse=True)
    out = [ONE]
    for x in ratios:
        out.append(out[-1] * x)
    return [ZERO] * random.randint(0, 3) + out


def pad(x, n):
    return x + [ZERO] * (n - len(x))


def near(x, y, n):
    """sum over a + b = n of closeness(a - b) x[a] y[b]"""
    get = lambda z, a: z[a] if 0 <= a < len(z) else ZERO
    return sum((closeness(2 * a - n) * get(x, a) * get(y, n - a) for a in range(n + 1)), ZERO)


trials = 0
while trials < 300:
    c1, c2 = random_concave(random.randint(0, 5)), random_concave(random.randint(0, 5))
    x = [Q(random.randint(0, 6)) for _ in range(6)]
    growth = sorted(Q(random.randint(0, 9), random.randint(1, 5)) for _ in range(6))
    y = [a * b for a, b in zip(x, growth)]                # the quotient y/x does not decrease, so x comes before y
    if not any(x) or not any(y):
        continue
    trials += 1
    assert concave(c1) and concave(c2) and concave(product(c1, c2, 20)), "Lemma 3.1 (b)"
    assert smaller(x, y) and smaller(product(c1, x, 20), product(c1, y, 20)), "Lemma 3.1 (a)"
    w = [Q(random.randint(0, 5)) for _ in range(5)] + [ONE]
    assert smaller(pad(c1, 21), product(c1, w, 20)), "Lemma 3.1 (c)"
    u = [Q(random.randint(0, 4)) for _ in range(4)]
    big = [ZERO] * random.randint(4, 7) + [ONE]
    for n in range(24):
        assert near(product(x, u, 24), product(y, big, 24), n) <= near(product(x, big, 24), product(y, u, 24), n), "Lemma 3.2"
print("Lemmas 3.1 and 3.2: %d random examples" % trials)

for k in range(1, 9):
    for l in range(1, k):
        for f in range(1, k + l):
            choose = lambda n, j: comb(n, j) if 0 <= j <= n else 0
            term = [choose(l, y) * choose(k, f - y) * ((k + l) * y - l * f) for y in range(-1, f + 3)]      # term[y + 1]
            weight = [k * l * choose(l - 1, y - 1) * choose(k - 1, f - y) for y in range(-1, f + 4)]
            assert all(term[n] == weight[n] - weight[n + 1] for n in range(len(term))) and sum(term) == 0, "Lemma 6.2"
            assert all(sum(term[a + 1:f - a + 2]) >= 0 for a in range(1, f // 2 + 1)), "Lemma 6.2 (c)"

compared = sums = 0
for _ in range(450):
    l = random.randint(1, 5)
    k = l + random.randint(1, 4)
    i, c = k + l, random.randint(2, 7)
    m = random.randint(1, min(17, i * (c - 1) - 1))
    s, r = Q(random.randint(1, 60), 12), Q(random.randint(1, 60), 25)
    n = i + m - 1
    one = [ZERO] + [s ** j / factorial(j) for j in range(c - 1)]                    # votes of a voter who is not full
    several = [[ONE]]
    for _ in range(i):
        several.append(product(several[-1], one, n + 1))
    free_t = [(l * r) ** j / factorial(j) for j in range(n + 2)]                    # common factors e^(..) are left out
    free_s = [(k * r) ** j / factorial(j) for j in range(n + 2)]
    for f in range(1, i):
        gamma = {}
        for y in range(max(0, f - k), min(f, l) + 1):
            t_law = product([ZERO] * (c * y) + several[l - y], free_t, n + 1)
            s_law = product([ZERO] * (c * (f - y)) + several[k - f + y], free_s, n + 1)
            gamma[y] = near(t_law, s_law, n)
        for y in gamma:
            for z in range(y + 1, f - y + 1):
                if z in gamma:
                    assert gamma[y] <= gamma[z], ("Lemma 6.1", k, l, c, m, s, r, f, y, z)
                    compared += 1
        whole = sum((comb(l, y) * comb(k, f - y) * (i * y - l * f) * x for y, x in gamma.items()), ZERO)
        assert whole >= 0, ("Proposition 7.1", k, l, c, m, s, r, f)
        if f == 1:
            assert (whole > 0) == (m >= c and m >= k - l and m + k - l >= 2 * c - 2), ("one full voter", k, l, c, m)
        sums += 1
print("Lemma 6.1: %d comparisons; Proposition 7.1: %d sums" % (compared, sums))

# ---- 6. Poisson number of voters with mean 1, p = 0.6 ----------------------------------------------------------------
values = []
for m in range(5):
    x = Q(1, 2)
    for i in range(1, 26):
        for l in range(i + 1):
            x += Q(comb(i, l) * 2 ** l * 3 ** (i - l), 5 ** i * factorial(i)) * (1 - small_side_free(i - l, l, m))
    values.append("%.6f" % (float(x) * exp(-1.0)))
assert values == ["0.567195", "0.565652", "0.566060", "0.565760", "0.566062"], values
print("Section 8: mean 1, p = 0.6, m = 0, ..., 4:", " ".join(values))
print("CONFIRMED")
