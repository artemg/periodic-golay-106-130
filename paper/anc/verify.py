"""Check every entry and cyclic shift of the three certificates in pairs.json."""

import json
from pathlib import Path


def decode(word, length):
    if len(word) != length or set(word) - {"+", "-"}:
        raise ValueError("Invalid length or sign alphabet")
    return [1 if sign == "+" else -1 for sign in word]


def correlation(row, shift):
    return sum(x * row[(i + shift) % len(row)] for i, x in enumerate(row))


def difference_counts(row):
    positions = [i for i, x in enumerate(row) if x == -1]
    counts = [0] * len(row)
    for i in positions:
        for j in positions:
            counts[(j - i) % len(row)] += 1
    return counts


def verify(pair, length, multiplier):
    if (pair["length"], pair["k"]) != (length, multiplier):
        raise ValueError("Unexpected length or multiplier")
    a, b = (decode(pair[key], length) for key in ("A", "B"))
    if b != [(-1)**i * a[multiplier * i % length] for i in range(length)]:
        raise ValueError("Alternating decimation failed")
    if length == 130 and any(a[i] != a[61*i % length] for i in range(length)):
        raise ValueError("Order-three symmetry failed")
    da, db = difference_counts(a), difference_counts(b)
    lam = da[0] + db[0] - length // 2
    for shift in range(1, length):
        if correlation(a, shift) + correlation(b, shift) != 0:
            raise ValueError(f"Autocorrelation failed at shift {shift}")
        if da[shift] + db[shift] != lam:
            raise ValueError(f"Difference multiplicity failed at shift {shift}")
    print(f"{pair['label']}: {length-1}/{length-1} cyclic shifts cancel; "
          f"difference family ({length}; {da[0]},{db[0]}; {lam})")


if __name__ == "__main__":
    pairs = json.loads(Path(__file__).with_name("pairs.json").read_text())
    expected = {"106": (106, 23), "130a": (130, 57), "130b": (130, 47)}
    if sorted(pair["label"] for pair in pairs) != sorted(expected):
        raise ValueError("Expected the three certificates printed in the paper")
    for pair in pairs:
        verify(pair, *expected[pair["label"]])
