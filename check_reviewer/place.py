# place.py hepta.json pairs.txt THRESH : reviewer's own exact integer placement checker.
# Coordinates scaled by 2d: A=(0,0), B=(2d^2... ) -- point P=(X, S*sqrt(C))/(2d) with X, S integers.
import sys, json
from math import isqrt
from collections import Counter
H = json.load(open(sys.argv[1])); D = H['distance_matrix']; C = 2002
TH = int(sys.argv[3])
d = D[0][1]; n = len(D); dd = 2 * d
def sq(n):
    if n < 0: return None
    r = isqrt(n); return r if r * r == n else None
# vertex i: X_i = D0i^2 - D1i^2 + d^2 ; (2d y_i)^2 = 4d^2 D0i^2 - X_i^2 = C S_i^2
V = []
for i in range(n):
    X = D[0][i]**2 - D[1][i]**2 + d * d
    Y2 = dd * dd * D[0][i]**2 - X * X
    assert Y2 % C == 0, i
    S = sq(Y2 // C); assert S is not None, i
    V.append([X, S])
# fix signs: vertex 2 positive; others chosen by distance to vertex 2; then verify all distances
def dist2(p, q, sgn=1):
    num = (p[0] - q[0])**2 + C * (p[1] - sgn * q[1])**2
    return num
for i in range(3, n):
    ok = [s for s in (1, -1) if dist2(V[2], [V[i][0], s * V[i][1]]) == (dd * D[2][i])**2]
    assert len(ok) >= 1, i
    if len(ok) == 2: assert V[i][1] == 0
    V[i][1] *= ok[0]
for i in range(n):
    for j in range(n):
        assert dist2(V[i], V[j]) == (dd * D[i][j])**2, (i, j)
# no three collinear / characteristic check sanity
print("vertices (2d-scaled X, S):", V)
hist = Counter(); histhi = Counter(); full = 0; total = 0; zero = 0; maxint = 0; best = []
for line in open(sys.argv[2]):
    a, b = map(int, line.split())
    X = a * a - b * b + d * d
    Y2 = dd * dd * a * a - X * X           # = (u^2-d^2)(d^2-v^2) >= 0
    assert Y2 > 0, (a, b)                  # P off line AB
    assert Y2 % C == 0, (a, b)
    S = sq(Y2 // C); assert S is not None, ("core condition fails", a, b)
    for sgn in (1, -1):
        P = (X, sgn * S); total += 1
        cnt = 0; hasz = False
        for i in range(n):
            num = dist2(P, V[i])
            if num % (dd * dd) == 0:
                r = sq(num // (dd * dd))
                if r is not None:
                    cnt += 1
                    if r == 0: hasz = True
        assert cnt >= 2
        if hasz: zero += 1
        if cnt == n and not hasz: full += 1; print("FULL HIT", a, b, sgn)
        hist[cnt] += 1
        if max(a, b) > TH: histhi[cnt] += 1
        if cnt > maxint: maxint = cnt
print("points", total, "full hits (P not a vertex)", full, "points coinciding with a vertex", zero, "max integral", maxint)
print("histogram", sorted(hist.items()), "above", TH, sorted(histhi.items()))
