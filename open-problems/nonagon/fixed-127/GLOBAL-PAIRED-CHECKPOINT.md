# Global paired-replacement checkpoint, seed 30 / deleted vertex 10

This is a fixed 127-anchor instance, not a proof or a counterexample for
arbitrary point sets, and the number ES(9) was not changed by this experiment.

**The adjacency BFS originally proposed can miss valid cells.** Relative to
the remaining 127 points, the original point (index 10, zero-based order of
`insertion-k9-seed30.json`) lies in a three-facet arrangement cell. All
three cells across a facet already give convex 9-gons when a single point
is inserted. Yet eight different cells outside that isolated component also
allow a single replacement. Distances from the original are respectively
2,318, 1,396, 816, 391, 2,006, 1,614, 606, and 251 signs of anchor-pair
lines, each out of 8,001 signs. Nine 128-point representatives had maximum
convex subset eight, separately checked by a second exact algorithm. No
pair of distinct cells among those nine can accommodate two replacements:
all 36 unordered combinations, 72 directions, verified by exact clipping.
This does not prove that the eight alternatives are all in different
components from each other.

**Broader test without per-cell enumeration.** Drop from the earlier
whole-plane saturation certificate all octagons that use index 10. Subtract
the remaining 3,161 distinct certified extension wedges; their complement
has been partitioned into 40 coarse convex regions (two unbounded). These
are over-approximations: a point in one is not necessarily admissible.
Consider all 820 unordered products of two such pieces, including same-piece
products with distinct candidate points.
* 717 products have a fixed explicit convex 9-cycle, valid on the entirety of
  that product. Each orientation determinant involving two candidates is linear
  in each homogeneous argument separately. Test its sign on every pair of
  generators (vertices and extreme recession directions). By multilinearity the
  sign persists throughout; a valid general-position configuration cannot attain
  zero. In homogeneous coordinates all terms have nonnegative coefficients.
* 32 additional products were eliminated by shared seven-anchor convex polygons.
  For each given seven-gon, either candidate, anywhere in its respective region,
  would produce a convex octagon by extending the same edge ab. The old seven
  anchors must remain extreme with *both* new points present: all old support
  edges other than ab remain available, including both edges adjacent to ab.
  If a and b are on the same side of the line through the two new points, the
  whole old seven-gon lies on that side: its rays from either new point are in
  the cone between a and b. The two new points form an exposed edge and we get
  a nonagon. Therefore every shared edge forces opposite signs at its ends.
  The line must also intersect both open pieces. The replay proves a list of
  such strict conditions incompatible by exact integer half-plane clipping
  in the normalized line coordinates. Vertical lines need no separate chart
  because general position and the open pieces admit small perturbations.
* Combined: **749/820 whole region pairs ruled out, 71 unresolved** (63 distinct
  piece pairs and eight same-piece pairs). These counts are not area, probability,
  or coverage of all 129-point configurations. The other 71 are an explicit
  worklist, not feasible extensions. Some pairs can be eliminated even if a
  single candidate already forces a nine-gon.

The auxiliary square is used only to compute a finite polygon decomposition.
All supporting walls come from the integer anchor-line arrangement; with
coefficient magnitude at most M, every finite arrangement vertex lies strictly
in the square of radius 2M²+2. Every open chamber has a finite vertex in its
closure, since the total arrangement has nonparallel normals. Any nonredundant
strict sign difference, even in an unbounded wedge, therefore intersects the
square. Removing the artificial square facets from clipped pieces recovers the
true pieces before the generator tests. Only signs for points outside
anchor-line boundaries are needed.

## Reproduce

From this directory, Python 3, with libz3 for generation:
```sh
python -B disconnected_cells.py insertion-k9-seed30.json 10 disconnected-10.json --verify
python -B coarse_products.py insertion-k9-seed30.json disconnected-10.json coarse-10.json --verify
python -B stable_octagons.py insertion-k9-seed30.json coarse-10.json stable-10.json --verify
```
For regeneration omit `--verify`. Pair certificates and shared-septagon
conditions are checked by explicit polyhedral arithmetic, not trusted as
black-box solver UNSAT. The 749 is based on actual replays, not predicted
from observed sample behavior.

## Practical next step

Start from the 71 pairs in `stable-10.json`, not another connected-cell BFS.
For a surviving pair, split only on an anchor line on which a prospective
nonagon / seven-anchor wedge actually changes sign, then repeat whole-region
and line-dual checks on its children. For same-piece products include both
same-child branches and the mixed branch. Prefer certificates that cover
multiple pairs and stop with the untested set if branching grows. Do not rely
on exhaustive single-cell enumeration: deleting 123 left 28 coarse pieces,
and naive subdivision of the very first piece already exceeded 30,121 cells.
Two bounded auxiliary single-point searches (10 and 123, at most 1,100
iterations each) are experimental diagnostics, not part of the proof and not
necessary to rerun. No claim of finishing these searches is needed.
