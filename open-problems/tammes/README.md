# Explicit lower bounds for the Tammes problem
For each N, place a point on the unit sphere in R³ in the direction of each integer triple v in N.csv; the exact point is v/√(v·v). The objective is to maximize the minimum angular separation of the N points. These constructions give strict improvements over the explicit configurations in Henry Cohn's *Table of spherical codes* checked 2026-12-19 (Copenhagen). They do not prove global optimality, independent publication priority, or database acceptance.

|N|Reference cosine ceiling|New certified cosine ceiling|Minimum angle, approx.|Angular gain, approx.|
|---:|---:|---:|---:|---:|
|716|0.990404155372|0.990400744005|7.945192771°|0.001414166°|
|809|0.991493686308|0.991485973912|7.481931599°|0.003394328°|
|810|0.991498684160|0.991495575992|7.477705363°|0.001368531°|
|868|0.992053167248|0.992052209740|7.228511716°|0.000436018°|
|957|0.992788011740|0.992785933464|6.886350662°|0.000993200°|

Angles in the table are approximate conversions of the certified cosine ceilings; the exact valid lower bound is arccos(new ceiling). The old witness included for each N also establishes that the improvement exceeds rounding error in the original coordinates.

**Check:** Run python3 verify.py (standard library only). For each pair with positive integer dot product a, the verifier checks a²·10²⁴ ≤ t²(v·v)(w·w), where the claimed ceiling is t/10¹². Negative or zero products satisfy the positive bound automatically. This tests every pair, with no numerical tolerances or dependence on the optimizer.

**Search:** The public seed for N=809 or 810 was Chance Kremer's 811-point configuration; for N=956 or 957 it was Kremer's 958-point configuration. For N=716 or 868 it was Vadim Borisov's 717- or 869-point configuration, respectively. For double deletions the intermediate configuration was reoptimized before the next point was removed. We removed a point, not necessarily the last one, then relaxed the other points on the sphere using tangent-plane linear programs, in some trials preceded by a smooth squared-overlap relaxation and stress-guided deletion. The construction proof is independent of that search. cases.json contains a witness pair for comparison: the one-based row numbers of the original N-point file and the two triples rescaled to integers by a common power of ten. Full source and benchmark links below.

**References**
- N=716: https://spherical-codes.org/code/3/716 ; benchmark coordinates: https://spherical-codes.org/coordinates/3/716 ; seed credit and coordinates: https://spherical-codes.org/code/3/717
- N=809: https://spherical-codes.org/code/3/809 ; benchmark coordinates: https://spherical-codes.org/coordinates/3/809 ; seed credit and coordinates: https://spherical-codes.org/code/3/811
- N=810: https://spherical-codes.org/code/3/810 ; benchmark coordinates: https://spherical-codes.org/coordinates/3/810 ; seed credit and coordinates: https://spherical-codes.org/code/3/811
- N=868: https://spherical-codes.org/code/3/868 ; benchmark coordinates: https://spherical-codes.org/coordinates/3/868 ; seed credit and coordinates: https://spherical-codes.org/code/3/869
- N=957: https://spherical-codes.org/code/3/957 ; benchmark coordinates: https://spherical-codes.org/coordinates/3/957 ; seed credit and coordinates: https://spherical-codes.org/code/3/958
Interaction with the table was read-only. General reference: Henry Cohn, *Table of spherical codes*, https://hdl.handle.net/1721.1/153543 .
