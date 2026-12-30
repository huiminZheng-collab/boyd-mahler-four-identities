"""Finite checks for the four two-adic calculations. Standard library only.

Enumerate exponents on the Tate quotient, without an order-comparison
shortcut. In the order-four test we need only end primes, middle inertia,
and one Frobenius at 5. This does not assume a sufficient lifting test.
"""
from itertools import product
from math import prod, isqrt


def divisors(primes):
    return [prod(p for p, b in zip(primes, row) if b)
            for row in product([0, 1], repeat=len(primes))]


def valuations(n):
    answer = {}
    for p in range(2, n+1):
        if n == 1:
            break
        while n % p == 0:
            n //= p
            answer[p] = answer.get(p, 0)+1
    return answer


def residue_bit(a, p):
    assert a % p
    return int(a % p not in {x*x % p for x in range(p)})


def end_square(a, p):
    return a % p and not residue_bit(a, p)


def lift_possible(p, n, eps, inertia, exponent):
    # Solve n*y = inertia/2, (eps/p - 1)*y = exponent/2 in Q2/Z2.
    # 2*n*y=0, so it suffices to enumerate its 2-primary kernel.
    length = (2*n) & (-2*n)
    return any((2*n*y-inertia*length) % (2*length) == 0 and
               (2*(eps-p)*y-p*exponent*length) % (2*length) == 0
               for y in range(length))


def mod_two(k):
    ends, mid = valuations(k*k-16), valuations(k)
    survivors = []
    for e in divisors(mid):
        for d in divisors([-1, *ends, *mid]):
            if d % 8 not in [1, 7] or e % 4 != 1:
                continue
            if any((e % p == 0) != (d % p == 0) for p in mid):
                continue
            if not all(lift_possible(p, 2*f, (-1)**((p-1)//2),
                                     int(d % p == 0), residue_bit(e, p))
                       for p, f in ends.items()):
                continue
            if not all(lift_possible(p, 4*f, 1, int(d % p == 0),
                                     residue_bit(d//e, p))
                       for p, f in mid.items()):
                continue
            survivors.append((d, e))
    return sorted(survivors)


def mod_four(k, m):
    assert k in (27, 35) and m == k-4
    roots = [u for u in range(8) if (u*u+m) % 16 == 0]
    assert len(roots) == 2 and sum(roots) == 8
    sides, mid = valuations(k+4), valuations(k)
    assert (m+1) % 8 == 0
    assert all(f == 1 and (p-(-1)**((p-1)//2)) % 4 == 0
               for p, f in sides.items())
    e_ok = [e for e in divisors(mid)
            if end_square(e,m) and all(end_square(e*m,p) for p in sides)]
    assert e_ok == [3 if k == 27 else 7]
    e = e_ok[0]
    candidates = sorted(e*t for t in divisors([-1, m, *sides])
                        if e*t*roots[0]*5 % 8 in (1, 7))
    print(k, "half of", m, "roots mod 8", roots, "e", e, "d", candidates)
    if k == 27:
        assert not candidates
    else:
        assert candidates == sorted(s*t for s in [-1, 1]
                                    for t in [21, 91, 651, 2821])
        assert m % 5 == 1 and residue_bit(e, 5) == 1
        assert all(residue_bit(d, 5) == 0 for d in candidates)
        assert not lift_possible(5, 4, 1, 0, 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    for k, bs in [(23,[1,57]), (27,[1,23,31,713]),
                  (35,[1,31,39,1209]), (41,[1,185])]:
        assert all(isqrt(k+j)**2 != k+j for j in (-4,4))
        sig = mod_two(k)
        print(k,"lift to order two",sig)
        assert sig == sorted((s*d, 1) for s in [-1,1] for d in bs)
        if len(bs) == 4:
            mod_four(k, k-4)
    print("PASS. Necessary local restrictions and both obstructions.")
