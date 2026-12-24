#!/usr/bin/env python3
"""Checks for the paper "Capped delegation of votes is better for the majority than free delegation".

Usage: python3 verify.py        (Python 3.8 or later, no other packages, less than a minute)

The program knows only the rules. Every voter begins with one vote. A delegated vote goes to a voter who is drawn at
random, and with a cap c a voter who has c votes already is passed over and somebody else is drawn. When all voters have c
votes, the remaining votes are lost. The side with more votes wins, a tie counts one half.

It follows the rules through all possible courses, with exact fractions, and tests
  1. Table 1 of the paper (two voters against one),
  2. Theorem 1.2: k voters against l < k voters win at least as often with a cap as without, and exactly when more often,
  3. Corollary 1.3 for several distributions of the number of voters,
  4. Section 2: the two simplified rules, and the numbers of Table 2 (these are rounded, all others are exact),
  5. that a larger cap never helps the larger side, as far as the program looks.
The last line is CONFIRMED if everything is as stated in the paper. Otherwise the program stops with an error."""
from fractions import Fraction
from math import comb, exp

VOTERS, VOTES = 8, 10          # all k + l up to VOTERS, all numbers m of delegated votes up to VOTES
HALF = Fraction(1, 2)


def score(a, b):
    """chance of the first side if the sides have a and b votes"""
    return Fraction(1) if a > b else HALF if a == b else Fraction(0)


def follow(k, l, cap, votes):
    """Chances of the k voters against the l voters after 0, 1, ..., votes delegated votes. cap = None means no cap.
    A state is a pair of sorted tuples: the votes of the k voters and the votes of the l voters."""
    states = {((1,) * k, (1,) * l): Fraction(1)}
    result = []
    for step in range(votes + 1):
        result.append(sum((q * score(sum(a), sum(b)) for (a, b), q in states.items()), Fraction(0)))
        if step == votes:
            return result
        new = {}
        for sides, q in states.items():
            open_voters = sum(1 for side in sides for v in side if cap is None or v < cap)
            if open_voters == 0:                        # everybody has reached the cap, the vote is lost
                new[sides] = new.get(sides, Fraction(0)) + q
                continue
            for which in (0, 1):
                side = sides[which]
                for v in sorted(set(side)):
                    if cap is not None and v >= cap:
                        continue
                    n = side.count(v)                   # n voters of this side have v votes, one of them gets the vote
                    last = side.index(v) + n - 1
                    changed = side[:last] + (v + 1,) + side[last + 1:]
                    target = (changed, sides[1]) if which == 0 else (sides[0], changed)
                    new[target] = new.get(target, Fraction(0)) + q * Fraction(n, open_voters)
        states = new


def binomial(k, l, m, result_of):
    """sum over h of the chance that h of m free votes go to the k voters, times result_of(h)"""
    i = k + l
    return sum((comb(m, h) * Fraction(k, i) ** h * Fraction(l, i) ** (m - h) * result_of(h) for h in range(m + 1)), Fraction(0))


def strict(k, l, m, c):
    """condition (1.3) of the paper"""
    return l >= 1 and m >= c and m >= k - l and m + k - l >= 2 * (c - 1)


# 1. Table 1
TABLE1 = {None: "5/6 8/9 23/27 8/9 212/243 656/729 1948/2187",
          2: "5/6 1 1 1 1 1 1",
          3: "5/6 8/9 47/54 1 1 1 1",
          4: "5/6 8/9 23/27 8/9 145/162 1 1",
          5: "5/6 8/9 23/27 8/9 212/243 656/729 3995/4374"}
for cap, row in TABLE1.items():
    assert follow(2, 1, cap, 7)[1:] == [Fraction(x) for x in row.split()], ("Table 1", cap)
print("Table 1: two voters against one, m = 1, ..., 7")
for cap, row in TABLE1.items():
    print("  %-8s" % ("free" if cap is None else "cap %d" % cap), row)

# 2. the theorem, and 5. the size of the cap
chance = {}                    # chance[k, l][c][m], c = None without a cap
cases = more = steps = 0
for i in range(1, VOTERS + 1):
    for l in range(0, (i + 1) // 2):
        k = i - l
        free = follow(k, l, None, VOTES)
        assert free == [binomial(k, l, m, lambda h: score(k + h, l + m - h)) for m in range(VOTES + 1)], "formula (1.2)"
        caps = {c: follow(k, l, c, VOTES) for c in range(1, VOTES + 2)}
        chance[k, l] = dict(caps)
        chance[k, l][None] = free
        for m in range(1, VOTES + 1):
            for c in range(1, VOTES + 2):
                cases += 1
                assert caps[c][m] >= free[m], ("Theorem 1.2 is false for k, l, m, c =", k, l, m, c)
                assert (caps[c][m] > free[m]) == strict(k, l, m, c), ("case of equality", k, l, m, c)
                more += caps[c][m] > free[m]
                if c <= VOTES:
                    steps += 1
                    assert caps[c + 1][m] <= caps[c][m], ("a larger cap helps the larger side", k, l, m, c)
for k, l in ((2, 2), (3, 3), (2, 1), (3, 1), (3, 2), (4, 1)):      # exchanging the names of the sides
    for c in (None, 1, 2, 3, 4):
        assert all(x + y == 1 for x, y in zip(follow(k, l, c, 7), follow(l, k, c, 7))), ("names", k, l, c)
print("Theorem 1.2: k > l, k + l <= %d, m <= %d, all caps: %d cases, in %d of them the cap makes a difference," % (VOTERS, VOTES, cases, more))
print("  always in favor of the larger side, and exactly under the condition of the theorem")
print("Section 8: from cap c to cap c + 1 the chance of the larger side never grows (%d comparisons)" % steps)


# 3. the corollary
def total(F, p, m, c):
    """probability that A wins, F[i] is the probability that there are i voters"""
    s = F[0] * HALF
    for i in range(1, len(F)):
        for k in range(i + 1):
            l = i - k
            x = chance[k, l][c][m] if k > l else 1 - chance[l, k][c][m] if k < l else HALF
            s += F[i] * comb(i, k) * p ** k * (1 - p) ** l * x
    return s


tests = 0
laws = [[Fraction(int(j == i)) for j in range(VOTERS + 1)] for i in range(VOTERS + 1)]
laws.append([Fraction(1, VOTERS + 1)] * (VOTERS + 1))
laws.append([Fraction(2 ** j, 2 ** (VOTERS + 1) - 1) for j in range(VOTERS + 1)])
for F in laws:
    for p in (HALF, Fraction(11, 20), Fraction(3, 5), Fraction(9, 10), Fraction(1)):
        for m in range(1, VOTES + 1):
            without = total(F, p, m, None)
            for c in range(1, m + 2):
                tests += 1
                d = total(F, p, m, c) - without
                assert d >= 0, ("Corollary 1.3", F, p, m, c)
                some = any(F[i] and strict(i - l, l, m, c) for i in range(1, VOTERS + 1) for l in range((i + 1) // 2))
                assert (d > 0) == (some and HALF < p < 1), ("strictness", F, p, m, c)
three = [Fraction(int(j == 3)) for j in range(VOTERS + 1)]
for p in (Fraction(3, 5), Fraction(3, 4)):       # always three voters: the names can be exchanged, so only 2 against 1 counts
    for m in range(1, 8):
        for c in range(1, 6):
            assert total(three, p, m, c) - total(three, p, m, None) == 3 * p * (1 - p) * (2 * p - 1) * (chance[2, 1][c][m] - chance[2, 1][None][m])
print("Corollary 1.3: %d cases with %d distributions of the number of voters" % (tests, len(laws)))


# 4. the simplified rules
def first(k, l, m, c, h):
    """votes above the limits ck and cl are lost"""
    return min(k + h, c * k), min(l + m - h, c * l)


def second(k, l, m, c, h):
    """votes of one side above its limit go to the other side, up to the limit of that side"""
    a, b = k + h, l + m - h
    if a > c * k and b > c * l:
        return c * k, c * l
    if a > c * k:
        return c * k, min(b + a - c * k, c * l)
    if b > c * l:
        return min(a + b - c * l, c * k), c * l
    return a, b


count = 0
for k in range(1, 9):
    for l in range(0, k):
        for m in range(1, 13):
            for c in range(1, 9):
                for h in range(m + 1):
                    count += 1
                    plain = score(k + h, l + m - h)
                    assert score(*first(k, l, m, c, h)) >= plain and score(*second(k, l, m, c, h)) >= plain, ("Proposition 2.1", k, l, m, c, h)
assert binomial(2, 1, 2, lambda h: score(*first(2, 1, 2, 2, h))) == Fraction(17, 18) and chance[2, 1][2][2] == 1
print("Proposition 2.1: both simplified rules, %d cases with a fixed number of votes for either side" % count)

# Table 2: Poisson number of voters with mean 20, p = 0.6, cap 2. With cap 2 the m votes go to m different voters, all sets
# of m voters being equally likely.
for k, l in ((3, 1), (3, 2), (4, 2), (5, 2), (4, 3)):
    for m in range(1, k + l):
        sets = sum((comb(k, h) * comb(l, m - h) * score(k + h, l + m - h) for h in range(m + 1)), Fraction(0))
        assert sets / comb(k + l, m) == chance[k, l][2][m], ("cap 2", k, l, m)
TABLE2 = {1: "0.814130 0.808443 0.808443 0.808443", 2: "0.814130 0.804256 0.804256 0.804939", 5: "0.814130 0.796578 0.796616 0.800739",
          10: "0.814130 0.791246 0.792627 0.802845", 300: "0.814130 0.808516 0.814130 0.814130"}
value = {1: 1.0, HALF: 0.5, 0: 0.0}
print("Table 2: m, no delegation, free delegation, first simplified rule with cap 2, the rule itself with cap 2")
for m, row in TABLE2.items():
    s = [exp(-20.0) / 2] * 4
    weight = exp(-20.0)
    for i in range(1, 121):
        weight *= 20.0 / i
        for k in range(i + 1):
            l = i - k
            w = weight * comb(i, k) * 0.6 ** k * 0.4 ** l
            if w < 1e-17:
                continue
            law = [comb(m, h) * (k / i) ** h * (l / i) ** (m - h) for h in range(m + 1)]
            s[0] += w * value[score(k, l)]
            s[1] += w * sum(q * value[score(k + h, l + m - h)] for h, q in enumerate(law))
            s[2] += w * sum(q * value[score(*first(k, l, m, 2, h))] for h, q in enumerate(law))
            if m >= i:
                s[3] += w * value[score(k, l)]
            else:
                s[3] += w * sum(comb(k, h) * comb(l, m - h) * value[score(k + h, l + m - h)] for h in range(m + 1)) / comb(i, m)
    text = " ".join("%.6f" % x for x in s)
    print("  %4d " % m, text)
    assert text == row, ("Table 2", m)
print("CONFIRMED")
