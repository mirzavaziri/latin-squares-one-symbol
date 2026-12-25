# Latin squares one symbol at a time: code

Exact-arithmetic checks and tables for the paper

> M. Mirzavaziri and D. Yaqubi, *Latin squares one symbol at a time: leafless subgraphs, four-cycles and the last two rows*, 2026.

## Files

| File | Purpose |
|---|---|
| `verify.py` | Checks the identities of the paper on random Latin rectangles (k ≤ 5, n ≤ 12): the leafless expansion, the formula for the number of extensions, the description of 4-cycles by proper quadruples, and the coefficients in the tree basis. It also compares L(k+1,n)/L(k,n) for k = 2, 3 with the asymptotic values. |
| `tables.py` | Reproduces Tables 1–4 of the paper. |
| `enumerate_squares.c` | Enumerates the reduced Latin squares of order n (used for n ≤ 7) and computes row-cycle statistics, including the number L(n-2,n) of (n-2) × n Latin rectangles. |

## Usage

Python 3.8 or later is enough; no packages are needed.

```
python3 verify.py
python3 tables.py
gcc -O3 enumerate_squares.c -o enumerate_squares
./enumerate_squares 7
```

In the output of `enumerate_squares`, the first line of counts lists the reduced squares by the total number of row cycles over all pairs of rows, and `L_n*E2^-c` is the number L(n-2,n).

## Data source

The numbers of 4 × n Latin rectangles in Table 3 are from [OEIS A000573](https://oeis.org/A000573).

## License

MIT, see [LICENSE](LICENSE).
