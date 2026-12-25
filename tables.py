"""Reproduces Tables 1-4 of 'Latin squares one symbol at a time' (exact arithmetic).

Table 2 uses a fixed random seed.  The numbers of 4 x n Latin rectangles in
Table 3 are taken from OEIS A000573.  The numbers L(n-2,n) in Table 4 are the
output of enumerate_squares.c.
"""
import random
from fractions import Fraction as F
from math import comb, e, factorial as f, pi, sqrt
import verify as v

def derangements(n):
    return sum((-1)**j * comb(n, j) * f(n-j) for j in range(n+1))

def menage(s):
    if s == 0: return 2
    return sum((-1)**j * 2*s * comb(2*s-j, j) * f(s-j) // (2*s-j) for j in range(s+1))

def R3(n):
    """number of 3 x n Latin rectangles divided by n!"""
    return sum(comb(n, j)*derangements(j)*derangements(n-j)*menage(abs(n-2*j)) for j in range(n+1))//2

# normalized 4 x n Latin rectangles, OEIS A000573
A000573 = {8: 420909504, 10: 147174521059584, 12: 188237563987982390784,
           14: 695457005987768649183581184, 16: 6314083806394358817244705266941952,
           17: 25655084790196439186603345691314159616}

def table1():
    print('Table 1: Phi^(3)_e(n), e = 0..n')
    for n in range(5, 9):
        print(n, [v.Phi(3, t, n) for t in range(n+1)])

def table2(sample=600, seed=11):
    print('Table 2: range of D(G) by number of 4-cycles, k = 3')
    v.random.seed(seed)
    for n in (10, 12):
        d = {}
        for _ in range(sample):
            R = v.rand_graph(n, 3)
            d.setdefault(v.q4(R, n), set()).add(v.D(v.matchpoly(R, n), n))
        ks = sorted(d)
        bad = [a for a, b in zip(ks, ks[1:]) if max(d[a]) >= min(d[b])]
        print('n =', n, {q: (min(d[q]), max(d[q])) for q in ks})
        print('   values q whose range meets the next one:', bad)

def table3():
    print('Table 3: gamma_k(n)')
    for n in A000573:
        g2 = (F(R3(n), derangements(n)) - v.Phi(2, 0, n))/v.Phi(2, 4, n)
        g3 = (F(A000573[n]*f(n-1)//f(n-4), R3(n)) - v.Phi(3, 0, n))/v.Phi(3, 4, n)
        print(f'{n:3d}  {float(g2):.4f}  {float(g3):.4f}')

def table4():
    print('Table 4: L(n-2,n)/L_n, a_n/D_n, sqrt(e/(pi n))')
    data = {4: (216, 4), 5: (66240, 56), 6: (283046400, 9408), 7: (20449013760000, 16942080)}
    a = [F(1), F(0)]
    for n in range(2, 8): a.append((n-1)*(a[n-1] + a[n-2]/2))
    for n, (rect, reduced) in data.items():
        print(n, f'{rect/(f(n)*f(n-1)*reduced):.4f}', f'{float(a[n]/derangements(n)):.4f}', f'{sqrt(e/(pi*n)):.4f}')

if __name__ == '__main__':
    table1(); table2(); table3(); table4()
