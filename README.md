# How large can the central circle be?

[Erich Friedman’s Math Magic problem 29](https://erich-friedman.github.io/mathmagic/unsolved.html) asks whether the largest circle can reach radius **6.2**. In the plane, pack circles with disjoint interiors. Every circle of radius $r>1$ must touch exactly three circles of radius $r-1$. Smaller circles can be shared by several larger ones.

**Yes.** The new **460-circle packing** reaches **6.403242184680039089…**. It is a **local maximum**: no sufficiently small change to these circles can increase the largest radius, even if the change breaks the threefold symmetry. The global maximum is unknown.

[New construction, proof and verifier](verify_6403242.py) · [Earlier 484-circle proof](PROOF.md) · [Proposed 6.8 upper bound](UPPER_680.md) · [Earlier upper bound](UPPER_946.md)

## The 460-circle construction

The seven levels contain **1, 3, 9, 21, 45, 96 and 285 circles**, with each step reducing the radius by one. Rearranging the branches allowed more children to be shared. At the limiting radius, two additional contacts per sector replace redundant branches without giving any parent a fourth child.

The [self-contained proof](verify_6403242.py) uses integer interval arithmetic to certify a root of 99 equations for a 151-circle core. The remaining 309 circles are placed by exact directions or circle intersections. A separate 198-dimensional derivative check covers motions that break symmetry. In local contact coordinates, opening any non-required core contact decreases the radius. The other circles can still move at fixed radius.

## How close is this to the limit?

Let $M$ be the supremum of the largest radius over all valid finite packings. The 460-circle construction and a new [computer-assisted upper-bound argument](UPPER_680.md) give the proposed interval

$$
6.403242184680039089 < M \le 6.8.
$$

The proposed upper bound is **under review**, not independently peer reviewed. The exact supremum is unknown, and **6.5 remains open**.

| Result | Argument | Reproduce the checks |
|---|---|---|
| The 460-circle local maximum is strictly between 6.403242184680039089 and 6.403242184680039090. | [The core equations and derivative tests certify the construction and local maximality.](verify_6403242.py) | [verify_6403242.py](verify_6403242.py) |
| The earlier 484-circle local maximum lies strictly between 6.321617793114066282 and 6.321617793114066283. | [An 88-circle subset prevents any small improvement. The other circles complete the packing.](PROOF.md) | [verify_local.py](verify_local.py) |
| Proposed: no disk can have radius at least 6.8. | [Two local angle inequalities contradict each other.](UPPER_680.md) | [check_all68.cc](check_all68.cc) and [negative controls](controls_all68.py) |
| The earlier upper bound excluded every radius at least 9.46. | [The two-share theorem, circular order and area exclude all larger packings.](UPPER_946.md) | [verify_two_shares.py](verify_two_shares.py) and [verify_946.py](verify_946.py) |
| The earlier, coarser upper bound was 11.35. | [Above this threshold, the required circles occupy more area than the space available.](UPPER.md) | [verify_upper.py](verify_upper.py) |

A larger packing would require more than small adjustments of the 460-circle configuration. The general upper bound makes no symmetry assumption and allows any number of circles.

## Restrictions on sharing

For a starting radius of at least **6.1**, if two first-level circles share a second-level circle, at most one of its three children can also touch another second-level circle from either of those branches. The [proof and counting consequence](fork_complete.md) use no symmetry assumption. They rule out a family of arrangements, **not** radius 6.5 itself.

At **6.46 or above**, at most one pair of the first three children can share a child. So at least eight distinct second-level circles are required. [Why two shares cannot fit](two_shares.md) covers arbitrary arrangements of the later levels. At this threshold the count of **at least 19 third-level circles is conditional**: it requires that no third-level circle have two parents without a common first-level parent. The 9.46 upper-bound argument derives its counts separately, allowing cross-branch sharing.

A [separate restriction](adjacent_fork.md) applies one level deeper. Even within a single first-level branch, two neighboring shared children cannot both share on both sides in the specified pattern. These results still allow arrangements with zero or one second-level share.

The [9.46 upper bound](UPPER_946.md) uses the [two-share theorem](two_shares.md) together with separate counting and area arguments.

## Why the new check covers all radii at least 6.8

The [proposed proof](UPPER_680.md) allows shared children and does not assume symmetry. It scales the geometry so each fixed-angle displacement is an affine function of a parameter in $(0,1]$. If the **same pair** strictly overlaps at both ends of a parameter interval, it overlaps throughout that interval. The checker uses this fact to cover continuous ranges of radii and angles. It does not assume that excluding exactly 6.8 excludes larger radii.

## Run the checks

The [new checker](check_all68.cc) needs C++17 with signed 128-bit integers and assertions enabled. Use no fast-math. See [the reproduction notes](UPPER_680.md#arithmetic-and-reproduction) for expected output. The [controls](controls_all68.py) check potential coincidences, distinct obstacles, exact tangency, and five deliberately unsuccessful variants. Those failures do not establish a lower bound.

```sh
g++ -std=c++17 -O3 check_all68.cc -o check_all68
./check_all68
python3 controls_all68.py
```

The seven earlier scripts below include their data and use only the standard library. Run them with Python 3.8 or later.

```sh
python3 verify_6403242.py
python3 verify_local.py
python3 verify_upper.py
python3 verify_fork.py
python3 verify_two_shares.py
python3 verify_adjacent.py
python3 verify_946.py
```

`verify_6403242.py` checks all **105,570 pairs**: 525 required tangencies, 90 other exact tangencies and 104,955 gaps greater than 0.0001. It also encloses the radius between consecutive multiples of $10^{-40}$. The proof is at the top of the file.

`verify_local.py` checks the earlier 484-circle construction. `verify_upper.py` checks the earlier 11.35 bound. `verify_fork.py` checks the angle inequality for the first restriction. `verify_two_shares.py` and `verify_adjacent.py` check the interval inequalities for the two restrictions at 6.46. `verify_946.py` checks the rational area comparisons for 9.46 and relies on the two-share result. All seven should report `PASS`.

## How the construction changed

The [original May 2018 page](https://erich-friedman.github.io/mathmagic/0518.html) credits Joe DeVincentis with a packing of radius 6.193+. His diagram was the starting point for this work.

| Largest radius | Circles | What changed |
|---|---:|---|
| [6.21](https://github.com/augult/math/tree/acfaf46c9a50c4f346331957f4205e209df84c4c) | 484 | The first construction here exceeded 6.2. |
| [6.321617](circle-packing-6321617.pdf) | 508 | Splitting six shared circles into pairs made more room. Each added circle needed three children. |
| [6.321617793114066282…](PROOF.md) | 484 | Six gaps closed. The new contacts allowed 24 circles to be removed while keeping exactly three children per parent. |
| [6.403242184680039089…](verify_6403242.py) | 460 | A different arrangement of shared children and terminal circles gives a higher local maximum. |

![Earlier 484-circle packing, with circle 12 and its children 26, 29 and 30 shown in detail.](packing-local.png)

*The diagram above shows the earlier 484-circle packing, not the new 460-circle construction.*

The [illustrated PDF](circle-packing-6321617.pdf), [diagram](packing-6321617.png) and [earlier verifier](verify_6321617.py) describe the 508-circle version. Its simpler construction uses explicit placements throughout.

The constructions and arguments were developed with ChatGPT. They have not been independently peer reviewed. Corrections and independent checks are welcome.
