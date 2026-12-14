# A circle packing of radius 6.321617

Can a circle of radius **6.2 or larger** belong to a finite packing in which every circle of radius **r > 1** touches exactly three circles of radius **r − 1**?

**Yes.** This construction uses 508 circles with disjoint interiors. The largest has radius 6.321617. This answers the existence question in [Erich Friedman's Math Magic problem 29](https://erich-friedman.github.io/mathmagic/unsolved.html). The maximum possible radius is a separate question.

[Read the illustrated proof and exact construction data (PDF)](circle-packing-6321617.pdf) · [Inspect the verifier](verify_6321617.py)

<p align="center">
  <img src="packing-6321617.png" width="590" alt="Three sectors of successively smaller circles surround a central circle of radius 6.321617. The smallest circles appear in groups of three.">
</p>

## Verify the result

Download [verify_6321617.py](verify_6321617.py) and run it with Python 3.8 or later. It uses only the standard library and includes all construction data.

```sh
python3 verify_6321617.py
```

A successful run ends with `PASS` and reports the following counts.

| Check | Result |
| --- | ---: |
| Circles | 508 |
| Circles required to touch three smaller ones | 184 |
| Exact tangencies | 552 |
| Other pairs with a gap greater than 0.0000004 | 128,226 |
| Total pairs checked | 128,778 |

## How it works

The same sector repeats at 120° and 240°. Within a sector, the two sides can differ. This gives room for **45 smaller circles** to touch two larger circles each. The process ends at radius 0.321617, where no further contacts are required.

| Radius | 6.321617 | 5.321617 | 4.321617 | 3.321617 | 2.321617 | 1.321617 | 0.321617 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Circles | 1 | 3 | 9 | 21 | 42 | 108 | 324 |

For a parent of radius *r*, the distance to the center of a child must be *r* + (*r* − 1) = $2r - 1$. The construction places each child at exactly this distance. For a shared child, it uses the intersection of two equal-radius circles around the parent centers.

The placement formulas establish exact tangency. The verifier uses integer interval arithmetic to prove that all other pairs are separated. It rounds bounds outwards so that uncertainty can only make the check harder to pass. The picture is for illustration.

For a detailed audit, see page 2 of the PDF for the formulas and pages 3 and 4 for the integer tables. These correspond to `PLAN` in the script.

## From 6.21 to 6.321617

In the [earlier construction](https://github.com/augult/math/tree/acfaf46c9a50c4f346331957f4205e209df84c4c), six small circles each touched two larger ones in tight spots. Replacing each of the six with a pair of circles allowed one of each pair to occupy an interior gap. With three new children per extra circle, this raised the total from 484 to 508.

## Background

[The original May 2018 problem](https://erich-friedman.github.io/mathmagic/0518.html) credits Joe DeVincentis with a packing of radius 6.193+. His diagram was the starting point for this construction. The 6.321617 construction and verifier were developed with ChatGPT. Independent checks are welcome.
