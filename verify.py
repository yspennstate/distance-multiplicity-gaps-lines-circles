#!/usr/bin/env python3
"""Exact, offline certificates for distance multiplicity gaps.

Python 3.9+; standard library only. No floating point, subprocesses, network,
platform-specific APIs, or unbounded searches occur in the default run.
Run: OMP_NUM_THREADS=1 python3 verify.py
Use --write-certificate once to regenerate the deterministic companion files.
The infinite theorems are proved in PAPER.tex; finite checks are not proofs of
those infinite statements. A failed check raises even under python -O.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
ZERO = (F(0), F(0))
ONE = (F(1), F(0))
THREE = (F(3), F(0))
TWO = (F(2), F(0))
FOUR = (F(4), F(0))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def neg(x):
    return (-x[0], -x[1])


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    return (x[0]*y[0] + 3*x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def scale(x, t):
    return (x[0]*t, x[1]*t)


def norm2(p):
    return add(mul(p[0], p[0]), mul(p[1], p[1]))


def d2(p, q):
    return norm2((sub(p[0], q[0]), sub(p[1], q[1])))


def rotate120(p):
    x, y = p
    return (sub(scale(x, F(-1, 2)), mul((F(0), F(1, 2)), y)),
            add(mul((F(0), F(1, 2)), x), scale(y, F(-1, 2))))


def orbit(t):
    t = F(t)
    p = ((F(1-t*t, 1+t*t), F(0)), (F(2*t, 1+t*t), F(0)))
    q = rotate120(p)
    return [p, q, rotate120(q)]


def square_orbit(t):
    p = orbit(t)[0]
    q = (neg(p[1]), p[0])
    return [p, q, (neg(p[0]), neg(p[1])), (neg(q[0]), neg(q[1]))]


def greedy_square_orbits(count):
    parameters, blocks = [0], [square_orbit(0)]
    occupied = {TWO, THREE, FOUR}
    candidate = 1
    while len(blocks) < count:
        require(candidate <= 10000, "square search bound exceeded")
        block = square_orbit(candidate)
        candidate += 1
        if set(block) & {p for old in blocks for p in old}:
            continue
        new_keys = set()
        valid = True
        for old in blocks:
            c = Counter(d2(p, q) for p in old for q in block)
            if (len(c) != 4 or set(c.values()) != {4}
                    or set(c) & (occupied | new_keys)):
                valid = False
                break
            new_keys.update(c)
        if valid:
            parameters.append(candidate-1)
            blocks.append(block)
            occupied.update(new_keys)
    return parameters, blocks


def spectrum(points):
    require(len(set(points)) == len(points), "duplicate points")
    counts = Counter(d2(p, q) for p, q in combinations(points, 2))
    require(ZERO not in counts, "zero distance")
    return counts


def ranks(counts):
    values = sorted(counts.values(), reverse=True)
    require(len(values) >= 2, "second distance does not exist")
    return (values[0], values[1], values[0]-values[1])


def line_bound(n):
    require(type(n) is int and n >= 3, "line domain")
    return 1 if n == 3 else n//2 - 1


def circle_bound(n):
    require(type(n) is int and n >= 3, "circle domain")
    if n == 3:
        return 1
    if n <= 5:
        return 2
    return n - (3 if n % 3 == 0 else 4)


def line_witness(n):
    require(type(n) is int and n >= 3, "line witness domain")
    if n == 3:
        return [0, 1, 2]
    length = 4 if n % 2 == 0 else 5
    return list(range(length)) + [16**j + a
        for j in range(1, (n-length)//2 + 1) for a in (0, 1)]


def line_spectrum(xs):
    require(len(set(xs)) == len(xs), "duplicate line points")
    return Counter(abs(x-y) for x, y in combinations(xs, 2))


def chain_lengths(xs, r):
    s = set(xs)
    return sorted((sum(1 for _ in walk(x, r, s))
                   for x in s if x-r not in s), reverse=True)


def walk(x, r, points):
    while x in points:
        yield x
        x += r


def greedy_orbits(count):
    """Bounded deterministic search; proof of existence is in the manuscript.

    Distances from each new full orbit to each old full orbit must form three
    distinct classes of size three, disjoint from all previous such classes.
    """
    parameters = [0]
    blocks = [orbit(0)]
    occupied = {THREE}
    candidate = 1
    while len(blocks) < count:
        require(candidate <= 10000, "certificate search bound exceeded")
        block = orbit(candidate)
        candidate += 1
        if set(block) & {p for old in blocks for p in old}:
            continue
        new_keys = set()
        valid = True
        for old in blocks:
            c = Counter(d2(p, q) for p in old for q in block)
            if (len(c) != 3 or set(c.values()) != {3}
                    or set(c) & (occupied | new_keys)):
                valid = False
                break
            new_keys.update(c)
        if valid:
            parameters.append(candidate-1)
            blocks.append(block)
            occupied.update(new_keys)
    return parameters, blocks


def circle_witness(n, blocks):
    if n == 3:
        return [(ONE, ZERO), (ZERO, ONE), (neg(ONE), ZERO)]
    full, rem = divmod(n, 3)
    return [p for block in blocks[:full] for p in block] + (
        blocks[full][:rem] if rem else [])


def square_witness(n, blocks):
    full, rem = divmod(n, 4)
    return [p for block in blocks[:full] for p in block] + (
        blocks[full][:rem] if rem else [])


def field_key(x):
    return [[v.numerator, v.denominator] for v in x]


def encode_hist(counts):
    return sorted([[field_key(k), v] for k, v in counts.items()])


def read_field(raw):
    require(type(raw) is list and len(raw) == 2, "field shape")
    parts = []
    for a in raw:
        require(type(a) is list and len(a) == 2, "fraction shape")
        require(all(type(t) is int for t in a), "fraction integer type")
        require(a[1] > 0, "fraction denominator")
        f = F(a[0], a[1])
        require([f.numerator, f.denominator] == a, "fraction canonical form")
        parts.append(f)
    return tuple(parts)


def validate_record(record, expected_points, expected_gap):
    require(set(record) == {"points", "histogram", "ranks"}, "record keys")
    require(type(record["ranks"]) is list and len(record["ranks"]) == 3
            and all(type(v) is int for v in record["ranks"]), "rank integer types")
    require(type(record["histogram"]) is list, "histogram list type")
    for row in record["histogram"]:
        require(type(row) is list and len(row) == 2, "histogram row shape")
        read_field(row[0])
        require(type(row[1]) is int and row[1] > 0, "histogram integer count")
    points = []
    for p in record["points"]:
        require(type(p) is list and len(p) == 2, "point shape")
        points.append((read_field(p[0]), read_field(p[1])))
    require(points == expected_points, "witness coordinates")
    counts = spectrum(points)
    require(record["histogram"] == encode_hist(counts), "histogram mismatch")
    actual = ranks(counts)
    require(record["ranks"] == list(actual), "rank mismatch")
    require(actual[2] == expected_gap, "gap mismatch")


def make_record(points):
    counts = spectrum(points)
    return {"points": [[field_key(x), field_key(y)] for x, y in points],
            "histogram": encode_hist(counts), "ranks": list(ranks(counts))}


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    for first in range(minimum, n+1):
        for tail in partitions(n-first, first):
            yield (first,) + tail


def check_partitions():
    tested = 0
    for n in range(3, 37):
        for parts in partitions(n):
            lengths = sorted(parts, reverse=True)
            m = sum(t-1 for t in lengths)
            if not m:
                continue
            k = sum(t >= 2 for t in lengths)
            twice = sum(max(t-2, 0) for t in lengths)
            second_length = lengths[1] if len(lengths) > 1 else 0
            competitor = max(1, twice, second_length)
            require(m-competitor <= line_bound(n), "partition bound")
            require(m-twice == k, "chain identity")
            if n >= 6 and n % 2 == 0 and m-competitor == line_bound(n):
                require(lengths == [4] + [2]*(n//2-2), "even rigidity")
            tested += 1
    return tested


def check_integer_subsets():
    tested = 0
    for mask in range(1 << 15):
        xs = [0] + [j+1 for j in range(15) if mask & (1 << j)]
        if len(xs) < 3:
            continue
        counts = line_spectrum(xs)
        a, b, gap = ranks(counts)
        require(gap <= line_bound(len(xs)), "integer subset bound")
        for r, m in counts.items():
            lengths = chain_lengths(xs, r)
            k = sum(t >= 2 for t in lengths)
            require(sum(lengths) == len(xs), "chain coverage")
            require(m == len(xs)-len(lengths), "edge identity")
            require(counts.get(2*r, 0) >= m-k, "double-step inequality")
            if (len(xs) >= 6 and len(xs) % 2 == 0
                    and gap == line_bound(len(xs)) and m == a):
                require(lengths == [4]+[2]*(len(xs)//2-2), "geometric even rigidity")
            if len(lengths) >= 2:
                require(max((c for d, c in counts.items() if d != r), default=0)
                        >= lengths[1], "two-chain inequality")
        tested += 1
    return tested


def check_regular_subsets():
    tested = 0
    for order in range(3, 15):
        for mask in range(1 << order):
            xs = [j for j in range(order) if mask & (1 << j)]
            if len(xs) < 3:
                continue
            # Exact chord equality: step s and order-s have equal length;
            # sin(pi*s/order) is strictly increasing for s <= order/2.
            counts = Counter(min(abs(x-y), order-abs(x-y))
                             for x, y in combinations(xs, 2))
            if len(counts) < 2:
                continue
            a, b, gap = ranks(counts)
            n = len(xs)
            require(gap <= circle_bound(n), "regular subset circle bound")
            for step, m in counts.items():
                if 2*step == order or 3*step == order:
                    continue
                degrees = [sum(min(abs(x-y), order-abs(x-y)) == step
                               for y in xs if x != y) for x in xs]
                w = sum(d == 2 for d in degrees)
                doubled = (2*step) % order
                other = min(doubled, order-doubled)
                require(other != step and other > 0, "chord exception")
                require(w >= 2*m-n, "wedge degree identity")
                require(2*counts.get(other, 0) >= w, "wedge endpoint bound")
                require(m-max(c for s, c in counts.items() if s != step)
                        <= n//2, "nonequilateral obstruction")
                if 4*step != order:
                    require(counts.get(other, 0) >= w, "unique wedge endpoint bound")
                    require(m-max(c for s, c in counts.items() if s != step)
                            <= min(m-1, n-m), "nonsquare obstruction")
            has_triangle = (order % 3 == 0 and any(
                all((x+j*(order//3)) % order in xs for j in range(3))
                for x in xs))
            if not has_triangle:
                require(gap <= n//2, "triangle-free circle bound")
            tested += 1
    return tested


def check_orbit_types():
    tested = 0
    for n in range(4, 121):
        for p in range(n//3+1):
            for q in range((n-3*p)//2+1):
                s = n-3*p-2*q
                m = 3*p+q
                if not m:
                    continue
                lower = 3 if p >= 2 else (2 if p+q >= 2 else 1)
                require(m-lower <= circle_bound(n), "equilateral orbit bound")
                if n >= 9 and m-lower >= circle_bound(n):
                    require((q, s) == ((0, 0), (0, 1), (1, 0))[n % 3],
                            "circle extremal orbit rigidity")
                tested += 1
    return tested


def expect_failure(action):
    try:
        action()
    except (ValueError, TypeError, KeyError, IndexError):
        return
    raise ValueError("negative test accepted invalid input")


def negative_tests(cert, blocks):
    cases = 0
    for bad in (0, 1, 2, -1, 3.0, True):
        expect_failure(lambda bad=bad: line_bound(bad))
        expect_failure(lambda bad=bad: circle_bound(bad))
        cases += 2
    for bad in ([[0, 0], [0, 1]], [[2, 2], [0, 1]],
                [[1.0, 1], [0, 1]], [[0, 1], [True, 1]]):
        expect_failure(lambda bad=bad: read_field(bad))
        cases += 1
    expect_failure(lambda: ranks(Counter({1: 3})))
    expect_failure(lambda: spectrum([(ONE, ZERO), (ONE, ZERO)]))
    cases += 2
    original = cert["circle"]["8"]
    for mode in range(6):
        bad = json.loads(json.dumps(original))
        if mode == 0:
            bad["ranks"][2] += 1
        elif mode == 1:
            bad["histogram"][0][1] += 1
        elif mode == 2:
            bad["points"][1] = bad["points"][0]
        elif mode == 3:
            bad["points"][0][0][0][0] += 1
        elif mode == 4:
            bad["ranks"][0] = float(bad["ranks"][0])
        else:
            bad["histogram"][0][1] = float(bad["histogram"][0][1])
        expect_failure(lambda bad=bad: validate_record(
            bad, circle_witness(8, blocks), circle_bound(8)))
        cases += 1
    # Deliberately wrong universal claims and missing exceptional hypotheses.
    require(ranks(line_spectrum(line_witness(10)))[2] != 10//2, "false line law")
    require(ranks(spectrum(circle_witness(12, blocks)))[2] > 12//2,
            "equilateral exception must not be dropped")
    rhombus = [(ZERO, ZERO), (ONE, ZERO),
               ((F(1, 2), F(0)), (F(0), F(1, 2))),
               ((F(1, 2), F(0)), (F(0), F(-1, 2)))]
    require(ranks(spectrum(rhombus)) == (5, 1, 4), "planar boundary witness")
    require(ranks(spectrum(rhombus))[2] > circle_bound(4), "circle hypothesis")
    cases += 4
    square = square_witness(4, [square_orbit(0)])
    require(ranks(spectrum(square))[2] > (4-1)//2, "square exception")
    cases += 1
    return cases


def tex_values(stats, cert):
    out = ["% Generated and checked by the standalone exact verifier."]
    for key, value in stats.items():
        out.append("\\newcommand{\\%s}{%s}" % (key, value))
    out += ["\\newcommand{\\VerifiedTable}{%", "\\begin{tabular}{r|rr|rr}",
            "$n$ & $L(n)$ & $(a_1,a_2)_{\\rm line}$ & $C(n)$ & $(a_1,a_2)_{\\rm circle}$\\\\",
            "\\hline"]
    for n in range(3, 19):
        a = cert["line"][str(n)]["ranks"]
        b = cert["circle"][str(n)]["ranks"]
        out.append("%s & %s & $(%s,%s)$ & %s & $(%s,%s)$\\\\" %
                   (n, a[2], a[0], a[1], b[2], b[0], b[1]))
    out += ["\\end{tabular}}", ""]
    return "\n".join(out)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    parameters, blocks = greedy_orbits(20)
    square_parameters, squares = greedy_square_orbits(15)
    cert = {"schema": 1, "circle_parameters": parameters,
            "square_parameters": square_parameters,
            "line": {}, "circle": {}, "triangle_free_circle": {}}
    for n in range(3, 61):
        xs = line_witness(n)
        points = [((F(x), F(0)), ZERO) for x in xs]
        rec = make_record(points)
        require(rec["ranks"][2] == line_bound(n), "line attainment")
        q = 4 if n % 2 == 0 else 5
        require(rec["ranks"][:2] == ([2, 1] if n == 3 else
                [q-1+(n-q)//2, q-2]), "line rank identity")
        cert["line"][str(n)] = rec
        points = circle_witness(n, blocks)
        require(all(norm2(p) == ONE for p in points), "circle equation")
        rec = make_record(points)
        require(rec["ranks"][2] == circle_bound(n), "circle attainment")
        p, e = divmod(n, 3)
        expected = ([2, 1] if n == 3 else
                    [3*p+int(e == 2), 3 if p >= 2 else e])
        require(rec["ranks"][:2] == expected, "equilateral rank identity")
        cert["circle"][str(n)] = rec
        points = square_witness(n, squares)
        require(all(norm2(p) == ONE for p in points), "square circle equation")
        counts = spectrum(points)
        require(THREE not in counts, "equilateral triangle exclusion")
        rec = make_record(points)
        require(rec["ranks"][2] == n//2, "triangle-free attainment")
        p, e = divmod(n, 4)
        require(rec["ranks"][:2] == [4*p+max(e-1, 0), 2*p+int(e == 3)],
                "square rank identity")
        cert["triangle_free_circle"][str(n)] = rec
    path = ROOT / "exact_certificate.json"
    if args.write_certificate:
        path.write_bytes((json.dumps(cert, sort_keys=True, indent=2)+"\n").encode("utf-8"))
    stored = json.loads(path.read_text(encoding="utf-8"))
    require(stored == cert, "certificate regeneration mismatch")
    for n in range(3, 61):
        validate_record(stored["line"][str(n)],
                        [((F(x), F(0)), ZERO) for x in line_witness(n)], line_bound(n))
        validate_record(stored["circle"][str(n)], circle_witness(n, blocks), circle_bound(n))
        validate_record(stored["triangle_free_circle"][str(n)], square_witness(n, squares), n//2)
    stats = {"LineSubsets": check_integer_subsets(),
             "CircleSubsets": check_regular_subsets(),
             "PartitionCases": check_partitions(),
             "OrbitCases": check_orbit_types(),
             "NegativeCases": negative_tests(stored, blocks),
             "WitnessCases": 174, "WitnessLimit": 60,
             "PartitionLimit": 36, "OrbitLimit": 120}
    print("PASS: exact witnesses, exhaustive finite checks, structural inequalities, and tamper tests.")
    for k, v in stats.items():
        print("%s=%s" % (k, v))


if __name__ == "__main__":
    main()
