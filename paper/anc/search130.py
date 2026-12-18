"""Reproduce the restricted length-130 search, using only Python 3.10+.

Run python3 search130.py to print verified witnesses and counts as JSON.
Adapted from the discovery programs twist_projections.py and twist_order3.py.
For a parity half, bit j denotes a positive sign at CRT coordinate j.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import json


def correlation(row, shift):
    return sum(x * row[(i + shift) % len(row)] for i, x in enumerate(row))


def alternating_mate(row, k):
    return tuple(row[(k * i) % len(row)] * (-1 if i % 2 else 1)
                 for i in range(len(row)))


def complementary(a, b):
    return all(correlation(a, d) + correlation(b, d) == 0
               for d in range(1, len(a)))


def column_patterns(total):
    """Group five compressed column sums by squared norm."""
    by_norm = defaultdict(list)
    # The other five odd column sums contribute at least 5 to the norm 130.
    for columns in product(range(-11, 12, 2), repeat=5):
        if sum(columns) == total:
            norm = sum(x * x for x in columns)
            if norm <= 125:
                by_norm[norm].append(columns)
    return by_norm


def branch_patterns(row_sum, alternating_sum):
    evens = column_patterns((row_sum + alternating_sum) // 2)
    odds = column_patterns((row_sum - alternating_sum) // 2)
    candidates = set()
    tested = 0
    for norm, even_patterns in evens.items():
        for even, odd in product(even_patterns, odds[130 - norm]):
            row = tuple(x for pair in zip(even, odd) for x in pair)
            tested += 1
            # At length ten, k=3 and k=7 (= -3) have the same lag tests.
            if (correlation(row, 1) != correlation(row, 3) or
                    correlation(row, 2) != -correlation(row, 4)):
                continue
            if not complementary(row, alternating_mate(row, 3)):
                raise RuntimeError("compressed lag check failed")
            candidates.add(row)

    representatives = set()
    for row in candidates:
        orbit = {tuple(row[(k * i + shift) % 10] for i in range(10))
                 for k in (1, 3, 7, 9) for shift in range(0, 10, 2)}
        if not orbit.issubset(candidates):
            raise RuntimeError("compression lost under a normalized symmetry")
        representatives.add(min(orbit))
    return tested, candidates, sorted(representatives)


def rotate(bits, shift, p):
    return (bits >> shift) | ((bits << (p - shift)) & ((1 << p) - 1))


def lag_representatives(p, h, k):
    # h^3 = 1 and k^2 = -1, so the signatures repeat on these orbits.
    units = {pow(h, i, p) * pow(k, j, p) % p for i in range(3) for j in range(4)}
    seen = set()
    representatives = []
    for d in range(1, p):
        if d not in seen:
            representatives.append(d)
            seen.update(d * u % p for u in units)
    return representatives


@lru_cache(None)
def column_masks(p, h, residue, modulus, positives):
    """Enumerate masks with a prescribed count of positive signs in one column."""
    remaining = set(range(residue, p, modulus))
    orbits = []
    while remaining:
        j = min(remaining)
        orbit = set()
        while j not in orbit:
            orbit.add(j)
            j = j * h % p
        if not orbit.issubset(remaining):
            raise RuntimeError("subgroup mixes compressed columns")
        remaining.difference_update(orbit)
        orbits.append(sum(1 << j for j in orbit))

    masks = []
    for size in range(len(orbits) + 1):
        for selected in combinations(orbits, size):
            mask = sum(selected)
            if mask.bit_count() == positives:
                masks.append(mask)
    return masks


def half_patterns(template, parity, p, h):
    width = len(template) // 2
    columns = []
    for i in range(parity, len(template), 2):
        positives = (p // width + template[i]) // 2
        columns.append(column_masks(p, h, i % width, width, positives))
    return [sum(selected) for selected in product(*columns)]


def signature(bits, p, k, lags):
    # Half of C(d) + C(kd). A mismatch at either lag contributes -1.
    def mismatches(d):
        return (bits ^ rotate(bits, d, p)).bit_count()

    return tuple(p - mismatches(d) - mismatches(k * d % p) for d in lags)


def odd_equations(even, odd, p, k, lags):
    def mismatches(d):
        forward = (even ^ rotate(odd, d, p)).bit_count()
        backward = (odd ^ rotate(even, d, p)).bit_count()
        return forward + backward

    return all(mismatches(d) == mismatches(k * d % p) for d in lags)


def signs(row):
    return "".join("+" if x == 1 else "-" for x in row)


def expand(even, odd, p, k):
    a = []
    for i in range(2 * p):
        half = odd if i % 2 else even
        a.append(1 if (half >> (i % p)) & 1 else -1)
    b = alternating_mate(a, k)
    if not complementary(a, b):
        raise RuntimeError("reduced equations accepted an invalid full pair")
    return dict(A=signs(a), B=signs(b), E=0)


def search(evens, odds, p, h, k):
    lags = lag_representatives(p, h, k)
    by_signature = defaultdict(list)
    for even in evens:
        by_signature[signature(even, p, k, lags)].append(even)
    even_matches = 0
    hits = []
    for odd in odds:
        target = tuple(-v for v in signature(odd, p, k, lags))
        for even in by_signature.get(target, ()):
            even_matches += 1
            if odd_equations(even, odd, p, k, lags):
                hits.append(expand(even, odd, p, k))
    return even_matches, hits


def control():
    # Compare the reduced equations with a full search at length ten.
    halves = range(1 << 5)
    even_matches, hits = search(halves, halves, 5, 1, 3)
    direct = {signs(a) for a in product((-1, 1), repeat=10)
              if complementary(a, alternating_mate(a, 3))}
    if {hit["A"] for hit in hits} != direct or not direct:
        raise RuntimeError("length-10 exhaustive control failed")
    return dict(full_rows=1024, even_matches=even_matches, exact_rows=len(hits))


def check_decimations(hits):
    """Check the four claimed common decimations against all hits of one branch."""
    units = (1, 11, 31, 51)
    if len(hits) != len(units):
        raise RuntimeError("unexpected number of surviving assignments")
    first = hits[0]

    def decimate(word, u):
        return "".join(word[u * i % len(word)] for i in range(len(word)))

    expected = {(first["k"], decimate(first["A"], u), decimate(first["B"], u))
                for u in units}
    observed = {(hit["k"], hit["A"], hit["B"]) for hit in hits}
    if len(expected) != len(units) or expected != observed:
        raise RuntimeError("survivors differ from the four common decimations")
    return units


def main():
    report = dict(length=130, control10=control(), branches=[], witnesses=[])
    for row_sum, alternating_sum in ((2, 16), (8, 14)):
        tested, candidates, catalog = branch_patterns(row_sum, alternating_sum)
        counts = dict(row_sum=row_sum, alternating_sum=alternating_sum,
                      norm_feasible=tested, compressed_pairs=len(candidates),
                      templates=len(catalog), eligible=0, row_multiplier_cases=0,
                      hash_insertions=0, hash_lookups=0, even_matches=0, exact_pairs=0)
        survivors = []
        for index, template in enumerate(catalog):
            evens, odds = (half_patterns(template, parity, 65, 61) for parity in (0, 1))
            if not evens or not odds:
                continue
            counts["eligible"] += 1
            for k in (47, 57):
                counts["row_multiplier_cases"] += len(evens) * len(odds)
                counts["hash_insertions"] += len(evens)
                counts["hash_lookups"] += len(odds)
                matched, hits = search(evens, odds, 65, 61, k)
                counts["even_matches"] += matched
                survivors.extend(dict(template=index, k=k, **hit) for hit in hits)

        counts["exact_pairs"] = len(survivors)
        counts["verified_common_decimations"] = check_decimations(survivors)
        report["witnesses"].append(survivors[0])
        report["branches"].append(counts)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
