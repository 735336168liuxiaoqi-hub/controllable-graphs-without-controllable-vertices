"""Verify the order-10, -20 and -36 examples in Section 5 (Python standard library).

Polynomial coefficients are in ascending order. All calculations are exact.
Graph labels are zero-based internally; the order-10 JSON uses the paper's
one-based edge list. Run this file without Python's -O option.
"""

import json
from fractions import Fraction
from pathlib import Path


DATA = Path(__file__).resolve().parent / "examples"
WALK_PRIME = 1000003


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


# Polynomial arithmetic over the rationals and prime fields.
def trim(f):
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def add(f, g, modulus=None):
    h = [0] * max(len(f), len(g))
    for i, value in enumerate(f):
        h[i] += value
    for i, value in enumerate(g):
        h[i] += value
    if modulus is not None:
        h = [value % modulus for value in h]
    return trim(h)


def sub(f, g, modulus=None):
    return add(f, [-value for value in g], modulus)


def mul(f, g, modulus=None):
    h = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i + j] += a * b
    if modulus is not None:
        h = [value % modulus for value in h]
    return trim(h)


def divmod_q(f, g):
    f = [Fraction(value) for value in f]
    g = [Fraction(value) for value in g]
    quotient = [Fraction(0)] * max(1, len(f) - len(g) + 1)
    while len(f) >= len(g) and f != [0]:
        coefficient = f[-1] / g[-1]
        shift = len(f) - len(g)
        quotient[shift] = coefficient
        for j, value in enumerate(g):
            f[shift + j] -= coefficient * value
        trim(f)
    return trim(quotient), trim(f)


def gcd_q(f, g):
    f = [Fraction(value) for value in f]
    g = [Fraction(value) for value in g]
    while g != [0]:
        _, remainder = divmod_q(f, g)
        f, g = g, remainder
    if f == [0]:
        return f
    leading = f[-1]
    return trim([value / leading for value in f])


def divmod_mod(f, g, prime):
    f = trim([value % prime for value in f])
    g = trim([value % prime for value in g])
    quotient = [0] * max(1, len(f) - len(g) + 1)
    inverse = pow(g[-1], -1, prime)
    while len(f) >= len(g) and f != [0]:
        coefficient = f[-1] * inverse % prime
        shift = len(f) - len(g)
        quotient[shift] = coefficient
        for j, value in enumerate(g):
            f[shift + j] = (f[shift + j] - coefficient * value) % prime
        trim(f)
    return trim(quotient), trim(f)


def gcd_mod(f, g, prime):
    f = trim([value % prime for value in f])
    g = trim([value % prime for value in g])
    while g != [0]:
        _, remainder = divmod_mod(f, g, prime)
        f, g = g, remainder
    inverse = pow(f[-1], -1, prime)
    return [(value * inverse) % prime for value in f]


def mod_poly(f, modulus_poly, prime):
    return divmod_mod(f, modulus_poly, prime)[1]


def pow_mod_poly(base, exponent, modulus_poly, prime):
    result = [1]
    base = mod_poly(base, modulus_poly, prime)
    while exponent:
        if exponent & 1:
            result = mod_poly(mul(result, base, prime), modulus_poly, prime)
        base = mod_poly(mul(base, base, prime), modulus_poly, prime)
        exponent >>= 1
    return result


def prime_divisors(n):
    divisors = []
    candidate = 2
    while candidate * candidate <= n:
        if n % candidate == 0:
            divisors.append(candidate)
            while n % candidate == 0:
                n //= candidate
        candidate += 1
    if n > 1:
        divisors.append(n)
    return divisors


def irreducible_mod_prime(f, prime):
    """Apply Rabin's irreducibility test to f reduced over the prime field."""
    # A modular certificate over Q must preserve the original degree.
    f = trim(list(f))
    if not f or f[-1] % prime == 0:
        return False
    f = trim([value % prime for value in f])
    degree = len(f) - 1
    if degree <= 0 or f[-1] == 0:
        return False
    inverse = pow(f[-1], -1, prime)
    f = [(value * inverse) % prime for value in f]
    x = [0, 1]
    for divisor in prime_divisors(degree):
        power = pow(prime, degree // divisor)
        test = sub(pow_mod_poly(x, power, f, prime), x, prime)
        if len(gcd_mod(f, test, prime)) > 1:
            return False
    final = sub(pow_mod_poly(x, pow(prime, degree), f, prime), x, prime)
    return mod_poly(final, f, prime) == [0]


# Graph and matrix operations.
def characteristic_polynomial(graph, vertices=None):
    """Faddeev-LeVerrier recurrence for an induced adjacency matrix."""
    vertices = list(range(len(graph))) if vertices is None else list(vertices)
    position = {vertex: i for i, vertex in enumerate(vertices)}
    neighbors = [
        [position[w] for w in graph[v] if w in position] for v in vertices
    ]
    order = len(vertices)
    auxiliary = [[int(i == j) for j in range(order)] for i in range(order)]
    coefficients = [1]
    for k in range(1, order + 1):
        product = []
        for adjacent in neighbors:
            row = [0] * order
            for j in adjacent:
                row = [a + b for a, b in zip(row, auxiliary[j])]
            product.append(row)
        trace = sum(product[i][i] for i in range(order))
        assert trace % k == 0
        coefficient = -trace // k
        coefficients.append(coefficient)
        for i in range(order):
            product[i][i] += coefficient
        auxiliary = product
    return list(reversed(coefficients))


def determinant_bareiss(matrix):
    """Exact integer determinant by fraction-free elimination."""
    matrix = [row[:] for row in matrix]
    order = len(matrix)
    if order == 0:
        return 1
    sign = 1
    previous = 1
    for k in range(order - 1):
        pivot = next((i for i in range(k, order) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign *= -1
        value = matrix[k][k]
        for i in range(k + 1, order):
            for j in range(k + 1, order):
                numerator = matrix[i][j] * value - matrix[i][k] * matrix[k][j]
                assert numerator % previous == 0
                matrix[i][j] = numerator // previous
        previous = value
    return sign * matrix[-1][-1]


def walk_matrix(adj, seed):
    order = len(adj)
    columns = []
    vector = list(seed)
    for _ in range(order):
        columns.append(vector)
        vector = [sum(vector[v] for v in adj[u]) for u in range(order)]
    return [[columns[j][i] for j in range(order)] for i in range(order)]


def connected(adj):
    seen = {0}
    stack = [0]
    while stack:
        vertex = stack.pop()
        for neighbour in adj[vertex]:
            if neighbour not in seen:
                seen.add(neighbour)
                stack.append(neighbour)
    return len(seen) == len(adj)


def graph6(adj):
    """Encode a simple graph of order at most 62, in the order supplied."""
    n = len(adj)
    assert 1 <= n <= 62
    column_bits = []
    for v in range(n):
        assert v not in adj[v]
        for u in range(v):
            assert (u in adj[v]) == (v in adj[u])
            column_bits.append(int(u in adj[v]))
    column_bits.extend([0] * (-len(column_bits) % 6))
    encoded = [chr(n + 63)]
    for start in range(0, len(column_bits), 6):
        value = 0
        for bit in column_bits[start:start + 6]:
            value = 2 * value + bit
        encoded.append(chr(value + 63))
    return "".join(encoded)


def relabel(graph, old_vertices):
    """Order the vertices as listed in old_vertices for the graph6 record."""
    assert sorted(old_vertices) == list(range(len(graph)))
    new_index = {old: new for new, old in enumerate(old_vertices)}
    return [{new_index[w] for w in graph[v]} for v in old_vertices]


def add_edge(graph, v, w):
    assert v != w and w not in graph[v]
    graph[v].add(w)
    graph[w].add(v)


def local_gcds(graph, polynomial):
    """Return gcd(phi_G, phi_{G-v}) for every vertex in order."""
    result = []
    for v in range(len(graph)):
        remaining = [w for w in range(len(graph)) if w != v]
        result.append(gcd_q(polynomial, characteristic_polynomial(graph, remaining)))
    return result


def check_quartic_graph(graph, data, primes, constants):
    """Check irreducibility, global controllability and every vertex deletion."""
    factors = data["polynomials"]
    reductions = data["modular_factorizations"]
    assert set(factors) == set(reductions) == set(primes)
    assert [factors["h1"][0], factors["h2"][0]] == data["residual_constant_terms"] == constants
    assert constants[0] != constants[1]
    half = len(graph) // 2
    assert len(factors["h1"]) == len(factors["h2"]) == half - 1
    assert len(factors["F"]) == 5
    for name, prime in primes.items():
        coefficients = factors[name]
        assert coefficients[-1] == 1
        reduction = [c % prime for c in coefficients]
        assert reductions[name] == [
            {"prime": prime, "factors": [{"coefficients": reduction, "multiplicity": 1}]}
        ]
        assert irreducible_mod_prime(coefficients, prime), (name, prime)

    polynomial = mul(mul(factors["h1"], factors["h2"]), factors["F"])
    assert connected(graph) and characteristic_polynomial(graph) == polynomial
    expected_gcds = [factors["h2"]] * half + [factors["h1"]] * half
    assert local_gcds(graph, polynomial) == expected_gcds
    walk_det = determinant_bareiss(walk_matrix(graph, [1] * len(graph)))
    assert data["walk_modulus"] == WALK_PRIME
    assert walk_det % WALK_PRIME == data["walk_determinant_mod"] != 0


# Section 5.1: ten vertices.
def ten_vertex_graph():
    data = read_json("order10_graph.json")
    n = data["order"]
    assert n == 10 and data["first_vertex"] == 1
    adj = [set() for _ in range(n)]
    for i, j in data["edges"]:
        assert 1 <= i < j <= n and j - 1 not in adj[i - 1]
        adj[i - 1].add(j - 1)
        adj[j - 1].add(i - 1)
    factor = data["perron_factor_coefficients_ascending"]
    polynomial = characteristic_polynomial(adj)
    assert connected(adj) and irreducible_mod_prime(factor, 71)
    assert polynomial == mul(mul([0, 1], [2, 1]), factor)
    assert determinant_bareiss(walk_matrix(adj, [1] * n)) == data["walk_determinant"] == 54784
    # Coordinates are listed in manuscript vertex order, from 1 to 10.
    u = (1, 0, 0, -1, 1, 0, 0, 0, 0, 0)
    w = (0, -1, 0, 0, 0, 0, 1, 1, -1, 1)
    assert all(a == 0 or b == 0 for a, b in zip(u, w))
    for eigenvalue, vector in ((0, u), (-2, w)):
        image = [sum(vector[j] for j in neighbors) for neighbors in adj]
        assert image == [eigenvalue * entry for entry in vector]
    gcd_groups = {}
    for label, gcd in enumerate(local_gcds(adj, polynomial), 1):
        gcd_groups.setdefault(tuple(gcd), []).append(label)
    assert gcd_groups == {(2, 1): [1, 4, 5], (0, 1): [2, 7, 8, 9, 10], (0, 2, 1): [3, 6]}
    return adj


# Section 5.2: twenty vertices.
def twenty_vertex_graph():
    data = read_json("quartic20_certificate.json")
    sides = data["sides"]
    factors = data["polynomials"]
    assert data["order"] == 20 and len(sides) == 2
    graph = [set() for _ in range(20)]
    attachment_sets = []
    paper_order = []
    for i, side in enumerate(sides):
        offset = 10 * i
        marked = set(side["S"])
        outside = set(range(10)) - marked
        assert side["order"] == 10 and len(marked) == 9 and len(outside) == 1
        local = [set() for _ in range(10)]
        for v, w in side["edges"]:
            assert 0 <= v < 10 and 0 <= w < 10
            add_edge(local, v, w)
            add_edge(graph, offset + v, offset + w)
        assert connected(local)
        u = [int(v in marked) for v in range(10)]
        counts = [sum(u[w] for w in local[v]) for v in range(10)]
        assert [counts[v] for v in outside] == [2 if i == 0 else 1]
        assert {counts[v] for v in marked} == ({2, 4} if i == 0 else {3, 4, 5, 6})
        p = side["p"]
        assert p == ([0, -4, 1] if i == 0 else [-3, -4, 1])
        for v in range(10):
            assert sum(counts[w] for w in local[v]) == 4 * counts[v] - p[0] * u[v]
        assert side["eta"] == [sum(counts[v] for v in marked) - 4 * len(marked), len(marked)]
        assert characteristic_polynomial(local) == mul(p, factors[f"h{i + 1}"])
        attachment_sets.append({offset + v for v in marked})
        paper_order.extend(offset + v for v in sorted(outside) + sorted(marked))

    for v in attachment_sets[0]:
        for w in attachment_sets[1]:
            add_edge(graph, v, w)
    # An edge whose endpoints share a neighbor is in a triangle.
    assert any(graph[v] & graph[w] for v in range(20) for w in graph[v])
    left, right = sides
    assert factors["F"] == sub(mul(left["p"], right["p"]), mul(left["eta"], right["eta"]))
    check_quartic_graph(graph, data, {"h1": 3, "h2": 3, "F": 11}, [1, -1])
    return relabel(graph, paper_order)


# Section 5.3: thirty-six vertices.
def thirty_six_vertex_graph():
    data = read_json("quartic36_certificate.json")
    assert data["order"] == 36 and len(data["rows"]) == 2 and data["beta"] == [12, 15]
    graph = [set() for _ in range(36)]
    for i, (strings, beta) in enumerate(zip(data["rows"], data["beta"])):
        offset = 18 * i
        assert len(strings) == 9 and all(len(s) == 9 and set(s) <= {"0", "1"} for s in strings)
        rows = [list(map(int, s)) for s in strings]
        column_sums = [sum(col) for col in zip(*rows)]
        assert sorted(column_sums) == ([3] * 8 + [6] if i == 0 else [3] * 7 + [6] * 2)
        for v, row in enumerate(rows):
            assert sum(a * c for a, c in zip(row, column_sums)) == beta
            for w, entry in enumerate(row):
                if entry:
                    add_edge(graph, offset + v, offset + 9 + w)
        side_vertices = range(offset, offset + 18)
        side_polynomial = mul([-beta, 0, 1], data["polynomials"][f"h{i + 1}"])
        assert characteristic_polynomial(graph, side_vertices) == side_polynomial

    for v in range(9):
        for w in range(18, 27):
            add_edge(graph, v, w)
    first_class = list(range(9)) + list(range(27, 36))
    second_class = list(range(9, 27))
    assert all(w in second_class for v in first_class for w in graph[v])
    assert all(w in first_class for v in second_class for w in graph[v])
    assert data["polynomials"]["F"] == sub(mul([-12, 0, 1], [-15, 0, 1]), [0, 0, 81])
    check_quartic_graph(graph, data, {"h1": 53, "h2": 23, "F": 23}, [12, 15])
    return relabel(graph, first_class + second_class)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O because the checks use assertions.")
    records = (DATA / "witnesses.g6").read_text(encoding="ascii").splitlines()
    assert len(records) == 3
    # The order-20 relabeling is odd: -15629 modulo WALK_PRIME is 984374.
    # The residues below are for the vertex order in the graph6 records.
    for record, verify, order, walk_residue in zip(
        records, (ten_vertex_graph, twenty_vertex_graph, thirty_six_vertex_graph),
        (10, 20, 36), (54784, 984374, 559319)
    ):
        graph = verify()
        assert len(graph) == order and graph6(graph) == record
        assert determinant_bareiss(walk_matrix(graph, [1] * order)) % WALK_PRIME == walk_residue
        print(f"Order {order}: graph6, global walk determinant and {order} vertex-deletion gcds verified.")
    print("PASS: all three graph6 records and witnesses of orders 10, 20, 36.")


if __name__ == "__main__":
    main()
