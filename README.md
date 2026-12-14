# How large can the central circle be?

[Erich Friedman’s Math Magic problem 29](https://erich-friedman.github.io/mathmagic/unsolved.html) asks whether the largest circle can reach radius **6.2**. In the plane, pack circles with disjoint interiors. Every circle of radius $r>1$ must touch exactly three circles of radius $r-1$. Smaller circles can be shared by several larger ones.

**Yes.** This 484-circle packing reaches **6.321617793114066282…**. No sufficiently small change to these circles can increase the largest radius, even if the change breaks the threefold symmetry.

[Construction and local maximum proof](PROOF.md) · [Universal upper bound](UPPER.md)

![The full packing and a close-up of circle 12 with its three children, circles 26, 29 and 30.](packing-local.png)

## How close is this to the limit?

Let $M$ be the supremum of the largest radius over all valid finite packings. The two proofs give

$$
6.321617793114066282 < M \le 11.35.
$$

The exact global limit remains unknown. The two results have different scopes.

| Result | Argument | Reproduce the checks |
|---|---|---|
| A local maximum lies strictly between 6.321617793114066282 and 6.321617793114066283. | [An 88-circle subset prevents any small improvement. The other circles complete the packing.](PROOF.md) | [verify_local.py](verify_local.py) |
| Every valid packing has largest radius strictly below 11.35. | [Above this threshold, the required circles occupy more area than the space available.](UPPER.md) | [verify_upper.py](verify_upper.py) |

The local proof shows that a larger packing would require a change beyond small adjustments of this one. The general upper bound makes no symmetry assumption and allows any number of circles.

## Run the checks

Both scripts include their data and use only the standard library. Run them with Python 3.8 or later.

```sh
python3 verify_local.py
python3 verify_upper.py
```

The first script verifies 534 required tangencies, 51 other tangencies and 116,301 strictly separated pairs. It uses floating point to suggest an approximate inverse matrix, then verifies the certificate with integers. The second script uses exact fractions for the counting and area calculations in the upper-bound proof. Both runs should report `PASS`. The written proofs explain why these checks suffice.

## How the construction changed

The [original May 2018 page](https://erich-friedman.github.io/mathmagic/0518.html) credits Joe DeVincentis with a packing of radius 6.193+. His diagram was the starting point for this work.

| Largest radius | Circles | What changed |
|---|---:|---|
| [6.21](https://github.com/augult/math/tree/acfaf46c9a50c4f346331957f4205e209df84c4c) | 484 | The first construction here exceeded 6.2. |
| [6.321617](circle-packing-6321617.pdf) | 508 | Splitting six shared circles into pairs made more room. Each added circle needed three children. |
| [6.321617793114066282…](PROOF.md) | 484 | Six gaps closed. The new contacts allowed 24 circles to be removed while keeping exactly three children per parent. |

The [illustrated PDF](circle-packing-6321617.pdf), [diagram](packing-6321617.png) and [earlier verifier](verify_6321617.py) describe the 508-circle version. Its simpler construction uses explicit placements throughout.

The constructions and arguments were developed with ChatGPT. They have not been independently peer reviewed. Corrections and independent checks are welcome.
