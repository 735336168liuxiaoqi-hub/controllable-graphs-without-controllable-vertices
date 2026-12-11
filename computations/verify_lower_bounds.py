"""Reproduce the three minimum-order exclusions in Section 5, using exact arithmetic.

Run from any directory with Python (without -O). All paths are relative to this
file. The input catalogues and reference results are read but never modified.
"""

import hashlib
import json
import math
from itertools import combinations_with_replacement
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from numba import njit

RECORDS = Path(__file__).resolve().parent / "lower_bounds"
DATA = RECORDS / "data"
X = sp.Symbol("x")
CATALOGUE_HASHES = {
    8: "0002354f1ab3344a2706626a037ad15367bf23a2163aa68f552c3a169ca9a036",
    9: "ad4fda3b6c7157e6711270cdc9cefdc06ac5154d7bd6ce295e1ac41808755c65",
}


def reference(name):
    return json.loads((RECORDS / name).read_text(encoding="utf-8"))


def catalogue(n):
    raw = (DATA / f"graph{n}c.g6").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CATALOGUE_HASHES[n]
    return raw.splitlines()


def packed_records(lines, n):
    width = 1 + (n * (n - 1) // 2 + 5) // 6
    assert all(len(line) == width and line[0] == n + 63 for line in lines)
    return np.frombuffer(b"".join(lines), dtype=np.uint8).reshape(-1, width)


def atlas_records(atlas, n, *, connected_only):
    return [
        nx.to_graph6_bytes(g, header=False).strip()
        for g in atlas
        if len(g) == n and (not connected_only or nx.is_connected(g))
    ]


# Section 5.1. Screen all connected graphs of orders 1 through 9.

PRIMES = (999983, 999883, 999773, 999683, 999599, 999499, 999389)


@njit
def nonsingular_mod(walk, prime):
    matrix = walk % prime
    n = len(matrix)
    for k in range(n):
        row = k
        while row < n and matrix[row, k] == 0:
            row += 1
        if row == n:
            return False
        if row != k:
            for j in range(k, n):
                matrix[k, j], matrix[row, j] = matrix[row, j], matrix[k, j]
        for i in range(k + 1, n):
            entry = matrix[i, k]
            if entry:
                for j in range(k + 1, n):
                    matrix[i, j] = (matrix[k, k] * matrix[i, j] - entry * matrix[k, j]) % prime
                matrix[i, k] = 0
    return True


@njit
def cyclic_modular(adjacency, vertex, primes):
    n = len(adjacency)
    walk = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        walk[i, 0] = int(vertex == -1 or vertex == i)
    for k in range(1, n):
        for i in range(n):
            for j in range(n):
                walk[i, k] += adjacency[i, j] * walk[j, k - 1]
    for i in range(n):
        for j in range(i):
            if np.array_equal(walk[i], walk[j]):
                return False
    for prime in primes:
        if nonsingular_mod(walk, prime):
            return True
    return False


@njit
def modular_census(records, n, primes):
    global_count = with_vertex = 0
    for record in records:
        adjacency = np.zeros((n, n), dtype=np.int64)
        bit = 0
        for j in range(1, n):
            for i in range(j):
                adjacency[i, j] = adjacency[j, i] = (
                    (int(record[1 + bit // 6]) - 63) >> (5 - bit % 6)
                ) & 1
                bit += 1
        if cyclic_modular(adjacency, -1, primes):
            global_count += 1
            for v in range(n):
                if cyclic_modular(adjacency, v, primes):
                    with_vertex += 1
                    break
    return global_count, with_vertex


def decode_neighbors(line):
    n = line[0] - 63
    if not 1 <= n <= 9 or len(line) != 1 + (n * (n - 1) // 2 + 5) // 6:
        raise ValueError("expected short graph6 record of order 1 through 9")
    a = [[] for _ in range(n)]
    bit = 0
    for j in range(1, n):
        for i in range(j):
            if ((line[1 + bit // 6] - 63) >> (5 - bit % 6)) & 1:
                a[i].append(j)
                a[j].append(i)
            bit += 1
    seen = {0}
    stack = [0]
    while stack:
        for j in a[stack.pop()]:
            if j not in seen:
                stack.append(j)
                seen.add(j)
    if len(seen) != n:
        raise ValueError("disconnected input")
    return a


def cyclic_bareiss(a, b):
    # Columns of the walk matrix, transposed; transposition preserves rank.
    n = len(a)
    w = [b]
    for _ in range(1, n):
        b = [sum(b[j] for j in adj) for adj in a]
        w.append(b)
    # Fraction-free elimination (Bareiss); each division is exact.
    previous = 1
    for k in range(n - 1):
        r = next((i for i in range(k, n) if w[i][k]), None)
        if r is None:
            return False
        w[k], w[r] = w[r], w[k]
        row = w[k]
        pivot = row[k]
        for i in range(k + 1, n):
            q = w[i]
            first = q[k]
            for j in range(k + 1, n):
                q[j] = (pivot * q[j] - first * row[j]) // previous
        previous = pivot
    return bool(w[-1][-1])


def bareiss_census(path):
    total = global_count = success = 0
    order = None
    for line in path.read_bytes().splitlines():
        a = decode_neighbors(line)
        n = len(a)
        if order is not None and n != order:
            raise ValueError("mixed orders in one input")
        order = n
        total += 1
        if cyclic_bareiss(a, [1] * n):
            global_count += 1
            if any(cyclic_bareiss(a, [int(j == v) for j in range(n)]) for v in range(n)):
                success += 1
            else:
                raise AssertionError(f"Graph without a controllable vertex: {line!r}")
    return order, total, global_count, success


def exclude_below_10(atlas):
    # Hadamard's bound applies to the all-ones and coordinate walk matrices.
    # For n <= 9 their entries in column k are at most 8**k (k starts at 0).
    assert all(sp.isprime(p) for p in PRIMES) and len(set(PRIMES)) == len(PRIMES)
    assert math.prod(PRIMES) ** 2 > 9**9 * 8**72
    assert 8**8 < 2**63 and 2 * max(PRIMES) ** 2 < 2**63
    primes = np.array(PRIMES, dtype=np.int64)
    counts = (RECORDS / "minimum10_census.jsonl").read_text(encoding="utf-8").splitlines()
    assert len(counts) == 9
    total = total_global = 0
    for n, row in enumerate(map(json.loads, counts), 1):
        if n <= 7:
            lines = atlas_records(atlas, n, connected_only=True)
            bareiss_input = DATA / "atlas" / f"order{n}.g6"
        else:
            lines = catalogue(n)
            bareiss_input = DATA / f"graph{n}c.g6"
        global_count, with_vertex = modular_census(packed_records(lines, n), n, primes)
        actual = (n, len(lines), global_count, with_vertex)
        expected = (
            row["n"],
            row["connected"],
            row["globally_controllable"],
            row["with_wronskian_vertex"],
        )
        assert actual == expected == bareiss_census(bareiss_input), ("census mismatch", n)
        assert with_vertex == global_count and row["exceptions"] == 0
        print(
            f"  order {n}: {len(lines)} connected; {global_count} globally controllable, all with a controllable vertex.",
            flush=True,
        )
        total += len(lines)
        total_global += global_count
    assert (total, total_global) == (273193, 85403)


# Section 5.2. Exclude a permissible attachment (H,U) on fewer than 10 vertices.


@njit
def neighbor_masks(record, n):
    neighbors = np.zeros(n, dtype=np.int64)
    pos = 0
    for j in range(1, n):
        for i in range(j):
            if ((int(record[1 + pos // 6]) - 63) >> (5 - pos % 6)) & 1:
                neighbors[i] |= 1 << j
                neighbors[j] |= 1 << i
            pos += 1
    return neighbors


@njit
def sum_neighbors(mask, values):
    result = 0
    for j in range(len(values)):
        if mask & (1 << j):
            result += values[j]
    return result


@njit
def screen_attachments(records, n):
    """Count proper dominating sets satisfying the recurrence in Proposition 3.2.

    The bits of mask specify U, and counts is A(H) times the indicator of U.
    For sets also passing the nonconstancy test, return the graph index, mask
    and integer recurrence coefficients a and b.
    """
    pop = np.zeros(1 << n, dtype=np.int64)
    for mask in range(1, len(pop)):
        pop[mask] = pop[mask >> 1] + (mask & 1)
    candidates = []
    recurrence_count = 0
    for index, record in enumerate(records):
        neighbors = neighbor_masks(record, n)
        counts = np.empty(n, dtype=np.int64)
        for mask in range(1, (1 << n) - 1):
            if pop[mask] < 2:
                continue
            inside = outside = -1
            for v in range(n):
                counts[v] = pop[neighbors[v] & mask]
                if mask & (1 << v):
                    inside = v
                elif counts[v] == 0:
                    break
                else:
                    outside = v
            else:
                # At an outside vertex, (A*d)[v] = a*d[v] with d[v] > 0.
                # An inside vertex then determines b. Check every coordinate.
                numerator = sum_neighbors(neighbors[outside], counts)
                if numerator % counts[outside]:
                    continue
                a = numerator // counts[outside]
                b = sum_neighbors(neighbors[inside], counts) - a * counts[inside]
                nonconstant = False
                for v in range(n):
                    in_set = (mask >> v) & 1
                    if sum_neighbors(neighbors[v], counts) != a * counts[v] + b * in_set:
                        break
                    if counts[v] != counts[inside if in_set else outside]:
                        nonconstant = True
                else:
                    recurrence_count += 1
                    if nonconstant:
                        candidates.append((index, mask, a, b))
    return recurrence_count, candidates


def factor_residuals(lines, candidates):
    # Test every marked subset passing the two combinatorial conditions.
    # No additional spectral-support filter is needed for this lower bound.
    characteristics = {}
    residuals = {}
    irreducible = 0
    for index, mask, a, b in candidates:
        if index not in characteristics:
            graph = nx.from_graph6_bytes(lines[index])
            A = sp.Matrix(nx.to_numpy_array(graph, dtype=int))
            characteristics[index] = sp.Poly(A.charpoly(X).as_expr(), X)
        key = (index, a, b)
        if key not in residuals:
            quadratic = sp.Poly(X**2 - a * X - b, X)
            residuals[key] = characteristics[index].exquo(quadratic).is_irreducible
        if residuals[key]:
            irreducible += 1
    return irreducible


def atlas_factor_first(atlas):
    """Independently factor first, then test all marked subsets on orders 3--7."""
    for n in range(3, 8):
        masks = [m for m in range(1, (1 << n) - 1) if m.bit_count() >= 2]
        marked = np.array([[(m >> v) & 1 for m in masks] for v in range(n)], dtype=np.int64)
        for graph in atlas:
            if len(graph) != n:
                continue
            A = nx.to_numpy_array(graph, dtype=np.int64)
            polynomial = sp.Poly(sp.Matrix(A).charpoly(X).as_expr(), X)
            for h, _ in polynomial.factor_list()[1]:
                if h.degree() != n - 2:
                    continue
                # p(A)u=0 for the monic quadratic p=phi_H/h, and U dominates.
                _, linear, constant = polynomial.exquo(h).all_coeffs()
                degrees = A @ marked
                equation = A @ degrees + int(linear) * degrees + int(constant) * marked
                valid = np.all(equation == 0, axis=0) & np.all((marked == 1) | (degrees > 0), axis=0)
                for k in np.flatnonzero(valid):
                    d, inside = degrees[:, k], marked[:, k].astype(bool)
                    assert np.ptp(d[inside]) == 0 and np.ptp(d[~inside]) == 0


def exclude_below_20(atlas):
    expected_rows = {"3-7": (1249, 606, 225, 0), "8": (11117, 913, 248, 0), "9": (261080, 1524, 634, 0)}
    for label, orders in (("3-7", range(3, 8)), ("8", (8,)), ("9", (9,))):
        totals = np.zeros(4, dtype=np.int64)
        for n in orders:
            lines = atlas_records(atlas, n, connected_only=False) if n <= 7 else catalogue(n)
            recurrences, candidates = screen_attachments(packed_records(lines, n), n)
            irreducible = factor_residuals(lines, candidates)
            totals += [len(lines), recurrences, len(candidates), irreducible]
            if n >= 8:
                saved = reference(f"nonbipartite{n}_results.json")
                assert saved["sha256"] == CATALOGUE_HASHES[n]
                assert (len(lines), recurrences, len(candidates), irreducible) == (
                    saved["graphs"],
                    saved["rank_two_dominating"],
                    saved["nonuniform"],
                    saved["irreducible"],
                )
                saved_candidates = reference(f"nonbipartite{n}_prefilter.json")
                assert sorted(candidates) == sorted(tuple(c) for c in saved_candidates)
        assert tuple(totals) == expected_rows[label], (label, totals)
        print(
            f"  side orders {label}: {totals[0]} graphs; {totals[1]} recurrence, {totals[2]} nonconstant, {totals[3]} irreducible.",
            flush=True,
        )
    atlas_factor_first(atlas)


# Section 5.3. Exclude bipartite attachments with matrix order less than 9.


def admissible_rows(c, beta):
    """Every binary row r satisfying r*c=beta, in mask order."""
    n = len(c)
    rows = []
    for mask in range(1 << n):
        row = tuple((mask >> j) & 1 for j in range(n))
        if sum(a * b for a, b in zip(row, c)) == beta:
            rows.append(row)
    return rows


def enumerate_rows(c, rows):
    n, length = len(c), len(rows)
    suffix = [[0] * n for _ in range(length + 1)]
    for i in range(length - 1, -1, -1):
        suffix[i] = [a + b for a, b in zip(suffix[i + 1], rows[i])]
    feasible, nonsingular = [], []

    def visit(start, needed, selected):
        k = n - len(selected)
        available = length - start
        if available < k:
            return
        # Among available rows, at most suffix[start][j] have a 1 in column j.
        # At least k-(available-suffix[start][j]) selected rows must have a 1.
        if any(
            v < max(0, k - available + suffix[start][j]) or v > min(k, suffix[start][j])
            for j, v in enumerate(needed)
        ):
            return
        if k == 0:
            assert not any(needed)
            matrix = tuple(rows[i] for i in selected)
            feasible.append(matrix)
            if sp.Matrix(matrix).to_DM().det():
                nonsingular.append(matrix)
            return
        for i in range(start, length - k + 1):
            remaining = tuple(v - w for v, w in zip(needed, rows[i]))
            if all(0 <= v <= k - 1 for v in remaining):
                visit(i + 1, remaining, selected + (i,))

    visit(0, c, ())
    return feasible, nonsingular


def crosscheck_rows(c, rows):
    """Separate include/exclude recursion; no suffix column-count pruning."""
    rows = list(reversed(rows))
    n, length = len(c), len(rows)
    feasible = set()

    def visit(i, remaining, chosen):
        k = n - len(chosen)
        if length - i < k or any(v < 0 or v > k for v in remaining):
            return
        if not k:
            feasible.add(tuple(sorted(chosen)))
            return
        if i == length:
            return
        visit(i + 1, tuple(v - w for v, w in zip(remaining, rows[i])), chosen + (rows[i],))
        visit(i + 1, remaining, chosen)

    visit(0, c, ())
    return feasible


def verify_binary_candidate(matrix, c, beta):
    """Compute h_M by (4.4) and prove that it factors over the rationals."""
    M = sp.Matrix(matrix)
    n = M.rows
    ones = sp.ones(n, 1)
    degrees = sp.Matrix(c)
    assert M.T * ones == degrees and M * degrees == beta * ones
    gram = M * M.T
    y = sp.Symbol("y")
    numerator = sp.Poly(gram.charpoly(y).as_expr().subs(y, X**2), X)
    h = numerator.exquo(sp.Poly(X**2 - beta, X))
    assert h == sp.Poly((X**2 - 1) ** 5 * (X**4 - 8 * X**2 + 13), X)
    return {
        "order": n,
        "column_degrees": list(c),
        "beta": beta,
        "rows": ["".join(map(str, row)) for row in matrix],
        "determinant": int(M.to_DM().det()),
        "residual_coefficients_ascending": [int(a) for a in reversed(h.all_coeffs())],
        "residual_factorization": "(x^2-1)^5 (x^4-8x^2+13)",
    }


def exclude_below_36():
    saved = reference("binary_minimum_certificate.json")
    order8 = reference("binary_order8_certificate.json")
    counts_by_order = []
    candidates = []
    for n in range(2, 9):
        counts = dict(
            order=n,
            degree_patterns=0,
            full_span_patterns=0,
            distinct_row_realizations=0,
            nonsingular_realizations=0,
        )
        # Columns may be sorted; their sums lie between 1 and n-1.
        for c in combinations_with_replacement(range(1, n), n):
            total = sum(v * v for v in c)
            if c[0] == c[-1] or total % n:
                continue
            beta = total // n
            counts["degree_patterns"] += 1
            rows = admissible_rows(c, beta)
            if len(rows) < n or sp.Matrix(rows).to_DM().rank() < n:
                continue
            counts["full_span_patterns"] += 1
            feasible, nonsingular = enumerate_rows(c, rows)
            # Compare all possible unordered row sets using two recursions:
            # suffix-count pruning and reverse include/exclude branching.
            alternate = crosscheck_rows(c, rows)
            assert alternate == {tuple(sorted(matrix)) for matrix in feasible}
            counts["distinct_row_realizations"] += len(feasible)
            counts["nonsingular_realizations"] += len(nonsingular)
            for matrix in nonsingular:
                candidates.append(verify_binary_candidate(matrix, c, beta))
        counts_by_order.append(counts)
        print(
            f"  matrix order {n}: {counts['nonsingular_realizations']} nonsingular candidate(s).",
            flush=True,
        )
    assert counts_by_order == saved["counts"]
    assert counts_by_order[-1:] == order8["counts"]
    assert [c["nonsingular_realizations"] for c in counts_by_order] == [0, 0, 0, 0, 0, 0, 1]
    assert candidates == saved["nonsingular_candidates"] == order8["nonsingular_candidates"]
    print("  The unique order-8 candidate has reducible h_M = (x^2-1)^5 (x^4-8x^2+13).")


def main():
    if not __debug__:
        raise SystemExit("Run without -O: the verification uses assertions.")
    atlas = nx.graph_atlas_g()
    print("Section 5.1: exclude graph orders below 10 (modular and Bareiss elimination).", flush=True)
    exclude_below_10(atlas)
    print("Section 5.2: exclude side orders below 10, hence graph orders below 20.", flush=True)
    exclude_below_20(atlas)
    print(
        "Section 5.3: exclude matrix orders below 9, hence bipartite graph orders below 36.", flush=True
    )
    exclude_below_36()
    print("PASS: verified the lower bounds 10, 20 and 36.")


if __name__ == "__main__":
    main()
