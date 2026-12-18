"""Reproduce the length-106 mask inventory and sum the discovery-run checkpoints.

Run with Python 3.8 or later. The orbit counts use the method of the discovery
program norm_supports.py. The historical checkpoint totals are inputs, not
the result of rerunning the search.

Why the overlap test works: write E and O for the even and odd entries of
A indexed by their residues modulo 53. Put U=(E+O)/2 and V=(E-O)/2.
The even- and odd-shift Golay equations, added together, give
C_U(d)+C_V(kd)=0 for d != 0. The supports of U and V are the mask M
and its complement. Modulo two each correlation counts overlapping
support positions. The complementary mask has 53-2|M|+H(d) overlaps
at shift d, so H(d) and H(kd) must have opposite parity.

An even-weight mask is an element z of the even part of F_2[C_53], a field
of order 2^52 since 2 is primitive modulo 53. The coefficients of the norm
u = z(x) z(x^-1) give the overlap parities. Since 2^26 = -1 modulo 53,
this is the norm to the subfield of order 2^26. Each nonzero norm has
2^26+1 preimages. An admissible norm has coefficient zero at 0 and chooses
one of the two unsigned distances {d,23d} at each of the 13 distance pairs,
setting both coefficients at the selected distance and its negative.

Index multiplication acts by powers of the Frobenius map (doubling indices).
Fix a norm target with orbit size d. Its square root, which lies in the
subfield, is one preimage, fixed by the stabilizer. The other preimages are
obtained by multiplying this root by norm-one elements. Removing translations
quotients their cyclic group by the 53rd roots of unity, giving order q.
The stabilizer acts on exponents modulo q by powers of 2^d. Burnside's
lemma counts its orbits: multiplication by t fixes gcd(q,t-1) exponents.
"""

from collections import Counter
from math import gcd


P = 53
K = 23
NORM_FIBER = 2**26 + 1
Q = NORM_FIBER // P


def double_indices(bits):
    result = 0
    while bits:
        low = bits & -bits
        i = low.bit_length() - 1
        result |= 1 << (2 * i % P)
        bits ^= low
    return result


def norm_orbits():
    targets = {0}
    for d in range(1, (P + 1) // 2):
        other = K * d % P
        other = min(other, P - other)
        if d < other:
            choices = [(1 << j) | (1 << (P - j)) for j in (d, other)]
            targets = {u | choice for u in targets for choice in choices}

    orbits = []
    while targets:
        start = next(iter(targets))
        orbit = [start]
        u = double_indices(start)
        while u != start:
            orbit.append(u)
            u = double_indices(u)
        targets.difference_update(orbit)
        orbits.append((min(orbit), len(orbit)))
    return sorted(orbits)  # The discovery run used this bucket numbering.


def class_count(orbit_size):
    group_order = (P - 1) // orbit_size
    fixed = sum(gcd(Q, pow(2, orbit_size * j, Q) - 1) for j in range(group_order))
    assert fixed % group_order == 0
    return fixed // group_order


def main():
    orbits = norm_orbits()
    by_size = Counter(size for _, size in orbits)
    sizes = [class_count(size) for _, size in orbits]
    masks = sum(size * count for size, count in by_size.items()) * NORM_FIBER
    classes = sum(sizes)
    print("Even-weight masks:", 2**(P - 1))
    print("Masks passing overlap parity:", masks)
    for size, count in sorted(by_size.items()):
        label = "bucket" if count == 1 else "buckets"
        print(f"{count} {label} of norm-orbit size {size}: {class_count(size):,} classes each")
    print("Classes under rotation and index multiplication:", classes)

    # Discovery-run checkpoint records: run started with bucket 315, then
    # exhausted buckets 0 and 1. The saved bucket-2 checkpoint gave
    # next_phase=68736, canonical_supports=68736, winning phase 68615.
    # The stopping point refers to the entire batch containing that phase.
    complete = (315, 0, 1)
    next_phase = 68736
    d = orbits[2][1]
    stabilizer = [pow(2, j * d, Q) for j in range((P - 1) // d)]
    partial = sum(all(j <= j*t % Q for t in stabilizer) for j in range(next_phase))
    contributions = [sizes[i] for i in complete] + [partial]
    examined = sum(contributions)
    assert (masks, classes) == (549755822080, 199476148)
    assert contributions == [48703, 633103, 633103, 68736]
    assert examined == 1383645
    print("Checkpoint totals (buckets 315, 0, 1, 2):", *contributions)
    print(f"Classes examined through the winning batch: {examined:,} ({100*examined/classes:.3f}%)")


if __name__ == "__main__":
    main()
