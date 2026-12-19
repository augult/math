# Full-plane two-point exclusion for one 127-anchor configuration

**Fixed-instance theorem.** Let A be the 127 integer points obtained by
omitting point 10 (zero-based indexing) from Q in insertion-k9-seed30.json.
For any two points anywhere in the real plane such that the combined
129-point set is in general position, it contains nine in convex position.

This is not a bound for unrestricted ES(9). The remaining 127 anchors and
their coordinates are fixed. In particular it does not prove that every
129-point set has a convex nonagon, nor that the same holds if a
*different* anchor of this example is removed. The 71 candidates listed in
GLOBAL-PAIRED-CHECKPOINT.md were all resolved, not just sampled.

## Partition and certificates

The earlier whole-plane single-insertion cover gives 40 possible open
coarse regions, hence 820 unordered coarse products (including the
diagonal). The previous certificates ruled out 717 by direct
counterclockwise-cycle determinants and a further 32 by shared
seven-anchor geometry, leaving 71.

1. Additional independently checked convex anchor octagons cut away
   regions where a single point extends one of their edges to form a
   nonagon. Only the anchor lines of their extension wedges matter. In
   this run one original region disappears and the others involved each
   refine to one region. Of the 71 remaining coarse products, four are
   consequently empty. For another 23 refined products the shared
   seven-anchor witness forces incompatible conditions on the candidate
   join line. This closes all eight remaining diagonal coarse products.
2. Split the last 44 disjoint pairs by which candidate has smaller
   x-coordinate. A nonvertical join can be represented as y=mx+b.
   Intersecting both open regions is a disjunction of strict signs on
   their homogeneous vertices/recession generators, for each sign in
   each region. Along the join, the derivative of an oriented separating
   facet with normal (u,v) is u+v*m. Its sign is fixed by the order of
   the two candidates in x. These conditions are necessary, not assumed
   sufficient.
3. For each recorded cycle of nine *distinct* points, check every
   oriented edge against the other seven vertices. Triples of old anchors
   are checked directly. For one candidate, nonnegativity on every region
   generator guarantees positivity at a valid general-position position.
   For both candidates and an anchor, the determinant has the sign of
   that anchor's displacement above/below the oriented join. A putative
   avoiding configuration must violate at least one of these last signs
   for each listed cycle. A list of incompatible strict linear clauses
   in (m,b) rules out that product and x-order.
4. Three branches split one candidate polygon further on an anchor line
   where a cycle changes orientation. Both open children are checked;
   the split line is forbidden by no three collinear. Overall 88 initial
   directed products yield 91 certified leaves. Vertical joins need not
   be checked separately: a general-position realization avoids a
   nonagon on an open neighborhood of its coordinates whenever it does
   so at all, and the two candidates can be perturbed inside their open
   regions to have distinct x-coordinates.

The discovery used an SMT solver only as an oracle for witnesses. It was
not trusted for any negative answer. The discovery-side replay tests exact
linear infeasibility by polygon clipping. An independently implemented
verifier in the opposite slope chart branches over the disjunctive
clauses and eliminates b by exact rational Fourier–Motzkin elimination.
It also verifies that the four lists partition the entire 820 products,
with neither omissions nor overlaps. All numerical replay is exact.

## Reproduce

From this directory, plain Python 3 (do not use -O):
    python -B coarse_products.py insertion-k9-seed30.json disconnected-10.json coarse-10.json --verify
    python -B stable_octagons.py insertion-k9-seed30.json coarse-10.json stable-10.json --verify
    python -B adaptive_pairs.py verify
    python -B joined_products.py verify
    python -B independent_joined.py

Expected partition: 717 previously certified + 32 previously certified +
27 adaptive + 44 directed = 820. Last line verifies complete coverage,
91 leaves, 3 splits. The auxiliary deleted-cell discovery and disconnected
point sample are *not* prerequisites as mathematical assumptions; only
the original seed, coarse cover, and checked cycles are used.
