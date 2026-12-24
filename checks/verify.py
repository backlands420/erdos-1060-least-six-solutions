#!/usr/bin/env python3
# Independent fiber verification: factor n (Miller-Rabin + Pollard rho, exact big ints),
# enumerate divisors d of n with d*sigma(d) == n.
# usage: verify.py GROUPSFILE [extra n ...]
#   GROUPSFILE lines: n r k1 ... kr   (r = number of non-squarefree preimages found by census)
import sys, math, random
from collections import Counter

def is_prime(n):
    if n < 2: return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:  # deterministic for n < 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def rho(n):
    if n % 2 == 0: return 2
    while True:
        c = random.randrange(1, n); f = lambda x: (x * x + c) % n
        x = y = random.randrange(2, n); d = 1
        while d == 1:
            x = f(x); y = f(f(y)); d = math.gcd(abs(x - y), n)
        if d != n: return d

def factor(n, out=None):
    if out is None: out = Counter()
    for p in range(2, 1000):
        while n % p == 0: out[p] += 1; n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1: continue
        if is_prime(m): out[m] += 1; continue
        d = rho(m); stack += [d, m // d]
    return out

def fiber(n, prune=True):
    F = factor(n)
    assert math.prod(p ** e for p, e in F.items()) == n
    ps = sorted(F)
    res = []
    # DFS over prime exponents: (index, d, sigma(d))
    def rec(i, d, s):
        if prune:
            if d * s > n or n % (d * s): return  # d*sigma(d) multiplicative => partial value must divide n
        else:
            if d * d > n: return
        if i == len(ps):
            if d * s == n: res.append(d)
            return
        p = ps[i]; pe = 1; sp = 1
        for e in range(F[p] + 1):
            rec(i + 1, d * pe, s * sp)
            pe *= p; sp += pe
            if d * pe * d * pe > n: break  # d^2 <= d*sigma(d) = n needed (prefix bound valid as d only grows)
    rec(0, 1, 1)
    return sorted(res), F

def sigma(k):
    return math.prod((p ** (e + 1) - 1) // (p - 1) for p, e in factor(k).items())

def squarefree(k):
    return all(e == 1 for e in factor(k).values())

def main():
    hist = Counter(); bad = 0; big = []
    fn = sys.argv[1]
    for line in open(fn):
        a = list(map(int, line.split()))
        n, r, ks = a[0], a[1], a[2:]
        fb, F = fiber(n)
        for k in ks:
            assert k * sigma(k) == n, (n, k)
        ns = [d for d in fb if not squarefree(d)]
        sq = [d for d in fb if squarefree(d)]
        if sorted(ks) != ns:
            bad += 1; print("MISMATCH", n, sorted(ks), ns)
        if len(sq) > 1: print("SQUAREFREE COLLISION", n, sq)
        hist[len(fb)] += 1
        if len(fb) >= 6: big.append((n, fb))
    print("groups:", sum(hist.values()), "census/fiber mismatches:", bad)
    print("histogram of f over these n:", dict(sorted(hist.items())))
    extra = [int(x) for x in sys.argv[2:]]
    for n, fb in big:
        print("f>=6 (pruned):", n, len(fb), fb)
    for n in sorted(set([n for n, _ in big] + extra)):
        fb, F = fiber(n, prune=False)  # unpruned: all divisors d with d^2 <= n
        print("FULL n=%d f=%d fiber=%s factorization=%s" % (n, len(fb), fb, "*".join("%d^%d" % (p, e) for p, e in sorted(F.items()))))

if __name__ == "__main__":
    main()
