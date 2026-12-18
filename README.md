# Binary periodic Golay pairs of lengths 106 and 130

Artem Germanov · 25 November 2026

[Read the paper](paper/periodic-golay-106-130.pdf) · [LaTeX source](paper/main.tex)

The paper gives one periodic Golay pair of length 106 and two inequivalent pairs of length 130. The [supporting files](paper/anc/) include the sequences, verification code, and search programs.

## Verify the pairs

Run this command from the repository root with Python 3. It uses only the standard library.

```sh
python3 paper/anc/verify.py
```

The script checks every nonzero cyclic shift of each pair in [pairs.json](paper/anc/pairs.json). It should report 105 of 105 shifts for the length-106 pair and 129 of 129 for each length-130 pair.

