# Erdős #213: neither Kreisel–Kurz heptagon has an eighth integral point with distances up to 10^16

Erdős Problem #213 asks whether, for every n ≥ 4, there are n points in the plane, no three on a line and no four on
a circle, with all pairwise distances integers. The largest known examples have seven points (Kreisel and Kurz,
Discrete Comput. Geom. 39 (2008) 786–790, arXiv:0804.1303): diameters 22,270 and 66,810, characteristic 2002.

**Result.** Let H be either published Kreisel–Kurz heptagon (`code/hepta22270.json`, `code/hepta66810.json`). There is
no point P ∉ H whose distances to all seven points of H are integers between 1 and **10^16**. No general-position
condition is imposed on P.

This raises our verified bounds of 10^10 (fdj3vw), 10^11 and 10^15 (backlands420/erdos-213-heptagon-1e10, -1e11,
-1e15) by a factor of 10. Like those results it concerns fixed heptagons, so it does not settle n = 8.

## Method (as in the 10^15 submission)

Anchors A, B = vertices 0 and 1 at (0,0), (d,0); a = |PA|, b = |PB|, u = a + b, v = |a − b|.

1. *P off the line AB.* The triangle PAB has the characteristic 2002 of the heptagon, so
   core((u − d)(u + d)) = core(2002(d − v)(d + v)). With g = gcd(u − d, u + d) | 2d, u − d = g·c1·x², u + d = g·c2·y²,
   c1·c2 = k squarefree. Enumerating this parametrisation (no sieve over u) gives every such ordered pair with
   a, b ≤ 10^16: **heptagon 22,270: 29,858 pairs; heptagon 66,810: 64,060 pairs** (`data/`).
   - Generator 1: `code/gpell.cpp` (written by the blind reviewer of the 10^11 submission; 27 and 73 minutes on 4 cores).
   - Generator 2: `own/gen213.c`, written separately. Its sorted output is byte-identical to gpell's for both heptagons
     at 10^16 (md5 in `logs/md5_generators_1e16.txt`).
   - Restricted to a, b ≤ 10^15, both lists have exactly the verified 10^15 md5s (27,358 and 58,300 pairs).
   `code/check.py` places every candidate exactly (both sides of AB) and tests the other five distances: **no
   candidate has all seven distances integral** (`logs/check_h22270_1e16.txt`, `logs/check_h66810_1e16.txt`).
   Histograms of integral distances (`logs/hist_*.txt`): heptagon 22,270: 2: 59,532, 3: 166, 4: 12, 6: 6; heptagon
   66,810: 2: 127,019, 3: 1,073, 4: 20, 5: 1, 6: 7. **Every candidate with max(a, b) > 10^15 has exactly 2 integral
   distances** (5,000 and 11,520 points); the points with 3 or more are all below 10^11 and were listed before.
2. *P on the line AB.* Proven for all x with no bound in fdj3vw (at most 4 integral distances, only at x = d/2).

## Checks

- **Blind reviewer** (separate Claude instance, verdict CORRECT; files in `check_reviewer/`):
  - audited both generators at M = 10^16 (completeness of the parametrisation, all 64-bit intermediates ≤ U + d ≈
    2·10^16, 128-bit guards and re-check, exact integer square roots, loop bounds);
  - **own segmented core sieve** (`sieve.c`, `drive.sh`, `filt.py`, trial division by all primes ≤ √(U+d)) on windows of
    u for both heptagons: 10^8 at 10^15, 2·10^15, 6·10^15, 10^16 and the top window below 2·10^16; 26 windows of 2^24
    around candidates from 2·10^15 to 1.999·10^16; 50 windows of 2^23 around random candidates; all u < 2·10^7 —
    about 1.9·10^9 values of u, 0 mismatches;
  - **own exact placement checker** (`place.py`) on all 93,918 pairs, both sides: vertices rebuilt from the 21
    distances, no non-vertex point with all seven distances integral (with no upper bound), histograms identical;
  - md5 of both lists at 10^15 equal to the verified values.
- **Second session, before publishing:** re-ran `code/check.py` on both full lists (59,716 and 128,120 placements: 0 full hits, at most 6 integral distances) and confirmed that the pairs with a, b ≤ 10^15 are exactly the published 10^15 candidate lists (27,358 and 58,300 pairs). It did not re-run the generators or the sieve.

Reproduce: `g++ -O3 -march=native -fopenmp code/gpell.cpp -o gpell && ./gpell 22270 10000000000000000 2002 22271
20000000000000000 > p1.txt && python3 code/check.py code/hepta22270.json p1.txt 10000000000000000`; the same with 66810;
`gcc -O3 -fopenmp own/gen213.c -o gen213 && ./gen213 22270 10000000000000000 2002 | sort -n | md5sum`.

Tools: Claude Opus wrote and ran the programs. No human check is claimed.
