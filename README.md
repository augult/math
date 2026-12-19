# How large can the central circle be?

[Erich Friedman’s Math Magic problem 29](https://erich-friedman.github.io/mathmagic/unsolved.html) asks whether the largest circle can reach radius **6.2**. In the plane, pack circles with disjoint interiors. Every circle of radius $r>1$ must touch exactly three circles of radius $r-1$. Smaller circles can be shared by several larger ones.

**Yes.** A packing of **463 circles** reaches radius **6.4032597** exactly. This improves the lower bound here by about 0.0000175. The global maximum is unknown.

[463-circle construction and verifier](verify_64032597.py) · [460-circle local maximum](verify_6403242.py) · [Earlier 484-circle proof](PROOF.md) · [Universal upper bound](UPPER_946.md)

## The 463-circle construction

The seven levels contain **1, 3, 9, 21, 45, 96 and 288 circles**. The first six levels have the same counts as the previous packing, but now each of the 96 parents at the penultimate level has three separate children. The final level therefore contains 288 circles instead of 285.

[The verifier](verify_64032597.py) starts at $R=64032597/10000000$ and gives 154 placement rules, each repeated in three sectors around the root. A rule either fixes an exact direction from one parent or intersects two circles about two parents. These placements guarantee the required contacts. Integer interval arithmetic checks every remaining pair for strict separation. This construction establishes a lower bound, not a local or global maximum.

## The earlier 460-circle local maximum

The **460-circle packing** reaches **6.403242184680039089…**. No sufficiently small change to those circles can increase the largest radius, even if the change breaks the threefold symmetry. The new construction uses a different set of circles, so it does not contradict that result.

The seven levels contain **1, 3, 9, 21, 45, 96 and 285 circles**, with each step reducing the radius by one. Rearranging the branches allowed more children to be shared. At the limiting radius, two additional contacts per sector replace redundant branches without giving any parent a fourth child.

The [self-contained proof](verify_6403242.py) uses integer interval arithmetic to certify a root of 99 equations for a 151-circle core. The remaining 309 circles are placed by exact directions or circle intersections. A separate 198-dimensional derivative check covers motions that break symmetry. In local contact coordinates, opening any non-required core contact decreases the radius. The other circles can still move at fixed radius.

## How close is this to the limit?

Let $M$ be the supremum of the largest radius over all valid finite packings. The strongest lower bound here and the universal upper bound give

$$
6.4032597 \le M \le 9.46.
$$

The local and global results have different scopes.

| Result | Argument | Reproduce the checks |
|---|---|---|
| A complete packing reaches 6.4032597. | [Exact placements and pairwise separation certify all 463 circles.](verify_64032597.py) | [verify_64032597.py](verify_64032597.py) |
| The 460-circle local maximum is strictly between 6.403242184680039089 and 6.403242184680039090. | [The core equations and derivative tests certify the construction and local maximality.](verify_6403242.py) | [verify_6403242.py](verify_6403242.py) |
| The earlier 484-circle local maximum lies strictly between 6.321617793114066282 and 6.321617793114066283. | [An 88-circle subset prevents any small improvement. The other circles complete the packing.](PROOF.md) | [verify_local.py](verify_local.py) |
| Every valid packing has largest radius strictly below 9.46. | [The two-share theorem, circular order and area exclude all larger packings.](UPPER_946.md) | [verify_two_shares.py](verify_two_shares.py) and [verify_946.py](verify_946.py) |
| The earlier, coarser upper bound was 11.35. | [Above this threshold, the required circles occupy more area than the space available.](UPPER.md) | [verify_upper.py](verify_upper.py) |

The general upper bound makes no symmetry assumption and allows any number of circles.

## Restrictions on sharing

For a starting radius of at least **6.1**, if two first-level circles share a second-level circle, at most one of its three children can also touch another second-level circle from either of those branches. The [proof and counting consequence](fork_complete.md) use no symmetry assumption. They rule out a family of arrangements, **not** radius 6.5 itself.

At **6.46 or above**, at most one pair of the first three children can share a child. So at least eight distinct second-level circles are required. [Why two shares cannot fit](two_shares.md) covers arbitrary arrangements of the later levels. At this threshold the count of **at least 19 third-level circles is conditional**: it requires that no third-level circle have two parents without a common first-level parent. The 9.46 upper-bound argument derives its counts separately, allowing cross-branch sharing.

A [separate restriction](adjacent_fork.md) applies one level deeper. Even within a single first-level branch, two neighboring shared children cannot both share on both sides in the specified pattern. These results still allow arrangements with zero or one second-level share.

The [9.46 upper bound](UPPER_946.md) uses the [two-share theorem](two_shares.md) together with separate counting and area arguments. **Both 6.5 and 6.8 remain open.**

## Run the checks

All eight scripts include their data and use only the standard library. Run them with Python 3.8 or later.

```sh
python3 verify_64032597.py
python3 verify_6403242.py
python3 verify_local.py
python3 verify_upper.py
python3 verify_fork.py
python3 verify_two_shares.py
python3 verify_adjacent.py
python3 verify_946.py
```

`verify_64032597.py` checks all **106,953 pairs**: 525 required tangencies and 106,428 gaps greater than $10^{-8}$. It also checks that every circle of radius greater than one has exactly three children.

`verify_6403242.py` checks all **105,570 pairs**: 525 required tangencies, 90 other exact tangencies and 104,955 gaps greater than 0.0001. It also encloses the radius between consecutive multiples of $10^{-40}$. The proof is at the top of the file.

`verify_local.py` checks the earlier 484-circle construction. `verify_upper.py` checks the earlier 11.35 bound. `verify_fork.py` checks the angle inequality for the first restriction. `verify_two_shares.py` and `verify_adjacent.py` check the interval inequalities for the two restrictions at 6.46. `verify_946.py` checks the rational area comparisons for 9.46 and relies on the two-share result. All eight should report `PASS`.

## How the construction changed

The [original May 2018 page](https://erich-friedman.github.io/mathmagic/0518.html) credits Joe DeVincentis with a packing of radius 6.193+. His diagram was the starting point for this work.

| Largest radius | Circles | What changed |
|---|---:|---|
| [6.21](https://github.com/augult/math/tree/acfaf46c9a50c4f346331957f4205e209df84c4c) | 484 | The first construction here exceeded 6.2. |
| [6.321617](circle-packing-6321617.pdf) | 508 | Splitting six shared circles into pairs made more room. Each added circle needed three children. |
| [6.321617793114066282…](PROOF.md) | 484 | Six gaps closed. The new contacts allowed 24 circles to be removed while keeping exactly three children per parent. |
| [6.403242184680039089…](verify_6403242.py) | 460 | A different arrangement of shared children and terminal circles gives a higher local maximum. |
| [6.4032597](verify_64032597.py) | 463 | The final level has 288 distinct children. The new construction gives a higher lower bound. |

![Earlier 484-circle packing, with circle 12 and its children 26, 29 and 30 shown in detail.](packing-local.png)

*The diagram above shows the earlier 484-circle packing, not the 460- or 463-circle constructions.*

The [illustrated PDF](circle-packing-6321617.pdf), [diagram](packing-6321617.png) and [earlier verifier](verify_6321617.py) describe the 508-circle version. Its simpler construction uses explicit placements throughout.

The constructions and arguments were developed with ChatGPT. They have not been independently peer reviewed. Corrections and independent checks are welcome.

## Other open-problem results

See [the exact certificates and sphere configurations](open-problems/README.md).
