"""Small exact checks for local.md (1) and proof.md Sections 4-6."""
from collections import Counter
from itertools import product
from fractions import Fraction


def apply_to(poly, op):
    result = Counter()
    for m, coefficient in poly.items():
        for out, c in op(m):
            result[out] += coefficient * c
    return {m: c for m, c in result.items() if c}


def create(i):
    def operation(m):
        yield tuple(x + int(k == i) for k, x in enumerate(m)), 1
    return operation


def remove(i):
    def operation(m):
        if m[i]:
            yield tuple(x - int(k == i) for k, x in enumerate(m)), m[i]
    return operation


def interaction(poly):
    return {m: c*sum(x*(x-1)//2 for x in m) for m, c in poly.items()}


def chain(poly, *operators):
    for op in reversed(operators):
        poly = apply_to(poly, op)
    return poly


def check_creation():
    # Unnormalized bosonic monomials. Each pair is checked separately,
    # before any weighted sum, so this also tests non-diagonal kernels.
    checked = 0
    for m in product(range(5), repeat=3):
        if sum(m) > 4:
            continue
        p = {m: 1}
        for x, y in product(range(3), repeat=2):
            c, a, b = create(x), remove(x), remove(y)
            lhs = Counter(chain(interaction(chain(p, c)), b))
            lhs.subtract(chain(interaction(p), b, c))
            rhs = Counter(chain(p, c, c, a, b))
            if x == y:
                rhs.update({m: 2*m[x]})
            assert {k: v for k, v in lhs.items() if v} == dict(+rhs)
            checked += 1
    print("Creation commutator on occupation vectors:", checked)


def rotate(state, labels, step):
    result = list(state)
    for k, label in enumerate(labels):
        result[label] = state[labels[(k + step) % len(labels)]]
    return result


def check_paths():
    # Labels in outer cells a, c, d, b, with two labels per cell.
    paths = [(0, 3), (0, 1, 3), (0, 2, 3), (0, 1, 2, 3), (0, 2, 1, 3)]
    def tuples(path):
        return list(product(*[(2*i, 2*i+1) for i in path]))
    checked = 0
    for path, other in product(paths, repeat=2):
        price = 7
        total = Fraction()
        for i, ip in product(tuples(path), tuples(other)):
            if i[0] != ip[0] or i[-1] != 6:
                continue
            h = set(i).intersection(ip)
            d = h | {i[i.index(x)-1] for x in h}
            j = set(i)-d
            ell = set(ip)-h
            assert len(d) <= 2*len(h) and 6 in d
            assert len(d)+len(j)+len(ell) == len(set(i).union(ip))
            for s in (list(range(8)), [0, 0, 1, 2, 1, 2, 2, 0]):
                o = rotate(s, ip, -1)
                hat = rotate(o, i, 1)
                rev = rotate(s, i, 1)
                assert all(o[x] == s[x] and hat[x] == rev[x] for x in j)
                assert all(s[x] == rev[x] for x in ell)
                assert rotate(hat, i, -1) == o
            total += Fraction(price**len(h), 2**(len(i)+len(ip)))
            checked += 1
        factor = 1 + Fraction(price-1, 2)
        assert total == Fraction(price, 2) * factor**(len(set(path)&set(other))-1)/2
    print("Endpoint assignments and shared-label cases:", checked)
    print("Cellwise sums with fixed last label:", len(paths)**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_creation()
    check_paths()
