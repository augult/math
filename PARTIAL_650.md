# Radius 6.5: partial packing and local obstruction

For [Math Magic problem 29](https://erich-friedman.github.io/mathmagic/0518.html), this checkpoint places 369 disks with disjoint interiors and a root of radius exactly 6.5. It is **not a complete packing** and does not improve the complete lower bound of 6.4032597.

- The seven levels contain 1, 3, 8, 19, 39, 88, and 211 disks, with radii from 6.5 down to 0.5 in unit steps.
- The certificate checks all 67,896 unordered pairs: 473 parent–child contacts, two incidental contacts that do not affect child counts, and 67,421 strictly separated pairs.
- Every disk of radius greater than one has three children of radius one less, except disk 17. It has radius 3.5 and only two radius-2.5 children. The missing child would itself need descendants.

## Why the last branch is not a drop-in fix

If disks 1, 4, 7, 17, and 21 each keep their centers within 0.95 units of their certified positions, disk 17 cannot have three disjoint radius-2.5 children. This holds even if its existing children are repositioned. Four other disks block arcs of possible child directions, leaving too little room for three. This excludes only a neighborhood of this partial layout, not other layouts or radius 6.5 itself.

## Reproduce

Run from the repository root with Python 3.8+ and no dependencies:

    python3 -I -S -B blocked_6500_369.py

The checker uses algebraic placement and integer interval arithmetic. It checks the partial witness and the local obstruction in the same run. Wider heuristic searches, allowing asymmetric layouts and shared children without a fixed parent cap, did not find a complete witness. Those runs were not exhaustive. The constructive search is paused at this checkpoint.
