# A universal upper bound of 9.46

**Claim.** Every finite packing under the [Math Magic 29 rule](https://erich-friedman.github.io/mathmagic/unsolved.html) has largest radius **strictly below $473/50=9.46$**. There is no symmetry assumption and no restriction on which children may be shared. This improves the [earlier upper bound of 11.35](UPPER.md). It does not settle 6.5 or 6.8.

The key is to count descendants in their circular order while controlling exceptions to that order. Through level four every newest disk must be accessible from outside. At the next level, a shared child can surround earlier disks, but there is only enough room to surround two of its parents' peers. This limits how much sharing can reduce the population.

The proof uses the [two-share theorem](two_shares.md). The geometric arguments are given here; [verify_946.py](verify_946.py) checks the finite rational inequalities. This is AI-assisted work, not a peer-reviewed result.

## 1. The contact graph

Suppose a disk of radius $R\ge473/50$ occurs. Start at that disk and retain its descendants, keeping only the required parent-child edges. The disks have disjoint interiors. A disk of radius $r>1$ has three children, tangent disks of radius $r-1$. Level $i$ consists of the $n_i$ distinct descendants of radius $R-i$.

Let $G_i$ be the graph through level $i$ drawn on disk centers. Each center segment lies in the corresponding two tangent disks. It cannot cross another such segment: interior overlap is forbidden and three positive disks cannot have a common point. In particular these are simple connected plane graphs, bipartite by level parity. A child can be shared, but is counted only once as a vertex.

We will prove these lower bounds:

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 1 | 3 | 8 | 19 | 46 | 91 | 103 | 165 |

Two elementary facts will be useful.

- A disk of radius $u\ge4.46$ has at least seven distinct grandchildren. Indeed, any two children can share at most one child, on the opposite side of their line from the starting disk. Otherwise the distance from that disk to the grandchild would be at most $\sqrt{(2u-1)^2-(2u-3)^2}<2u-2$. Their half-angle at the starting disk has cosine at least $(u+1)/(2u-1)$ by the cosine rule and the lower bound $2u-2$ on the same distance. The cosine expression increases with the distance on this range. This lower bound exceeds both $1/2$ and $\cos\alpha$, where $\alpha=2\arcsin((u-1)/(2u-1))$ is the minimum sibling spacing. The minor angle is therefore less than $120^\circ$ and less than $2\alpha$, so cannot contain the third sibling. At most two of the three consecutive gaps can support a shared child. No grandchild can have all three as parents, since their only common equidistant point is the starting center.
- For $u\ge6.46$, [at most one pair can share](two_shares.md). Thus $n_2$ is 8 or 9. The same restriction applies to each triple of siblings whose parent is at levels 1, 2 or 3.

Only finitely many levels are needed for the contradiction. The deepest auxiliary subtree below reaches level 9, and every parent used to reach it has radius at least $R-8\ge1.46$. At larger $R$, ignoring extra generations only weakens the necessary conditions. No threshold crossing at an integer radius removes a required parent from the argument.

## 2. How much fits inside an ancestral cycle?

Select a **parent tree** through any given level by choosing one incoming edge per nonroot vertex. An extra edge to a level-$j$ disk closes a simple cycle of length $2m$ for some $2\le m\le j$. Its two sides are downward paths from a common ancestor to the level-$j$ disk, called the apex. We also use cycles obtained from a tree through level $j-1$ by joining two of its last-level vertices to the same new level-$j$ disk. These have the same form.

Put $s=R-j$. On the cycle the radii, starting at the apex, are $s+a$ with offsets
$$
 0,1,\ldots,m-1,m,m-1,\ldots,1.
$$
The perimeter is $2m(2s+m)$. By isoperimetry, the area inside, divided by $\pi$, is at most
$$
 \left(\frac{m(2s+m)}{3.14}\right)^2.
$$

### Boundary sectors

We use only $j\le5$. Every interior angle is at least $54^\circ$, or $3/20$ of a turn. At the top vertex with two smaller neighbors the radius $r$ is at least $6.46$ and the angle has cosine at most $1-2((r-1)/(2r-1))^2$. At an intermediate vertex the radius is at least $5.46$ and the bound is $1/2+3/(2(4r^2-1))$. At the apex both neighbors are larger, so the bound is below $1/2$. These bounds follow from nonoverlap. They are below $7/12<\cos54^\circ$, using $\cos^2 54^\circ=(5-\sqrt5)/8$. A reflex angle is already large enough.

The sectors cut out of the boundary disks by the interior angles lie inside the polygon. No other boundary segment enters the interior of a disk. These sectors have disjoint interiors. The interior angles total $m-1$ turns. Charge $3/20$ turn to each vertex, leaving $b=m-1-2m(3/20)$. At most $a=\min(b,1-3/20)$ more can be charged at the apex; the rest costs at least $(s+1)^2$ per turn. The boundary area divided by $\pi$ is at least
$$
 B(s,m)=\frac3{20}\sum_{\text{offsets }z}(s+z)^2
            +a s^2+(b-a)(s+1)^2 .
$$

### Interior descendants

Once a disk center is strictly inside a cycle, its disk lies inside. Its descendants must stay inside unless a descendant can be a boundary vertex: the contact edges cannot cross the cycle. This qualification matters when a level-4 center is inside a cycle with a level-5 apex. In that case we will use the count **only if the apex is not its child**. There is no other cycle vertex at level 5 or deeper.

For a single interior disk at level $i\le4$ count at least
$$
 (1,3,7,8,12,18)
$$
disks at successive levels starting with that disk. The first three entries follow from section 1. If $p$ vertices have already appeared, adding the next $n$ gives $3p$ edges on $p+n$ vertices, so $3p\le2(p+n)-4$ by Euler's inequality for simple bipartite plane graphs. This gives the remaining entries. The last required parents have radius at least $R-8>1$. For a single interior level-5 disk use only $(1,3,7)$.

For three interior level-4 disks with the stated qualification use
$$
 (3,4,7,10,15,22).
$$
To see this, retain these disks and their descendants, along with one incoming edge to each from the connected earlier graph $G_3$. Contract the latter to one vertex, dropping its internal edges. This simple bipartite plane graph has $3+3p$ edges on $1+p+n$ vertices, so $2n\ge p+5$. At the second step we may also use the seven grandchildren of just one of the disks. Sharing between the three groups is allowed throughout.

### The exclusions

Each area sum below counts distinct disks only, even when a descendant has several parents. We never add the area requirements of different cycles together. For each row below, let $c_\ell$ be the corresponding population list just proved. The checker verifies
$$
 B(R-j,m)+\sum_{\ell} c_\ell(R-i-\ell)^2
   >\left(\frac{m(2(R-j)+m)}{3.14}\right)^2
$$
in every indicated case. Thus the listed interior disks cannot occur.

| Case | Apex level $j$ | Cycle half-length $m$ | Forbidden strictly interior disks |
|---|---|---|---|
| A | $2\le j\le i\le4$ | $2\le m\le j$ | One at level $i$ |
| B | 5 | 2, 3 or 4 | One at level 4, not a parent of the apex |
| C | 5 | 5 | Three at level 4, none a parent of the apex |
| D | 5 | 2 or 3 | One at level 5 |

All 16 differences are quadratics in $R-473/50$ with positive constant and nonnegative other coefficients. The smallest constant is $9464609/12324500>0$.

## 3. The outside order through level four

Call a vertex **exposed** if it is incident to the unbounded face of the graph under discussion. For $1\le i\le4$ all level-$i$ vertices are exposed in $G_i$.

Indeed, if not, remove a nonexposed last-level vertex $X$ and its edges. The remaining graph is connected, and $X$ lies in a bounded face of it, since none of the merged incident faces was unbounded. Some simple cycle therefore encloses $X$. Choose a parent tree of the remaining graph. A fundamental cycle of that tree must also enclose $X$: the simple cycle is the mod-two sum of the fundamental cycles for its nontree edges. A generic ray from $X$ crosses it oddly, so crosses at least one of them oddly. This contradicts case A. Level one is immediate without this argument.

Here are two consequences concerning circular order.

1. For a parent tree through level $i$, take a thin closed neighborhood of the tree, which is a topological disk. Its boundary gives a cyclic order of the level-$i$ leaves, ignoring any earlier leaves. This order is independent of the chosen incoming edges when all those vertices are exposed. In fact draw disjoint access arcs from them to a large enclosing circle through the outside face of $G_i$. One can take short spokes to the outer boundary of a thin neighborhood of $G_i$ and then disjoint arcs across the surrounding annulus. With the tree neighborhood thin enough, the same arcs from its leaf tips give the same order on the large circle. In particular each parent's three children occur consecutively: choose the tree giving all three to that parent. Descendants assigned to a vertex in a rooted plane tree form a consecutive block in the contour order.
2. Two distinct parents cannot share **two** exposed children. More generally, suppose $A,B$ share $U,V$. Their four segments form the convex rhombus $AUBV$ by the two circle intersections. A path from $A$ to $B$ through earlier vertices must run outside it: it cannot cross a side and no earlier center lies inside. Indeed, each side would subtend an acute angle at such a center, since the distance to its larger endpoint is at least the side length. The path has an internal vertex, so cannot run through the rhombus. On adding that outside path, one of $U,V$ is strictly inside the cycle through the path and the other child. To see the separation, the path splits the exterior of the rhombus into two parts, only one unbounded. Thus both children cannot be exposed. In particular the two internal gaps of one consecutive sibling triple cannot also be internal gaps of a different triple.

### Counting shared children by intervals

Fix a tree through level $i-1$, with the $n_{i-1}$ last-level vertices as the parent positions on its contour. Add a level-$i$ child $U$ with $q$ parents and all $q$ incident edges. This gives $q-1$ bounded faces, each corresponding to the gap between two successive parent edges at $U$. Each such gap determines a **bounded interval** of parent positions:

- The two incident edges and their connecting tree path form a simple cycle. Take the contour interval between their parents on the bounded side of this cycle. Its length is the number of consecutive parent-position gaps it spans.
- Every parent position strictly between the endpoints lies strictly inside the cycle. Indeed the endpoints are leaves, and the contour on this side visits the branches attached to that side of their tree path. None of these intermediate positions is a parent of $U$: its edge would enter the same sector at $U$, contrary to consecutiveness.
- Equivalently, on the sphere collapse the thin tree neighborhood to a disk boundary. The complementary disk contains the star of $U$ drawn to its parent tips. Of the $q$ sectors, the one containing infinity is omitted. For a single parent there is no bounded interval. The remaining intervals have disjoint interiors on the contour. Distinct stars cannot give intervals with alternating **distinct** endpoints, since their connecting arcs would cross in the disk.

This counts exactly
$$
 \sum_U(q-1)=3n_{i-1}-n_i
$$
bounded intervals, including multiplicity.

For $i=3,4$ all children are exposed. A bounded interval cannot contain another child inside its cycle. In particular it cannot have an intermediate parent: all three children of that parent would have to be inside, since none could be the apex. Thus the interval has length one. No pair gives two such intervals, by the rhombus argument. Of the $n_{i-1}$ possible gaps, at least one per level-$(i-2)$ parent is unavailable: among the two internal gaps of its sibling triple at most one pair can share. These missing gaps are distinct by consequence 2. Hence
$$
 3n_{i-1}-n_i\le n_{i-1}-n_{i-2},\qquad
 n_i\ge2n_{i-1}+n_{i-2}.
$$
This gives $n_3\ge19$ and $n_4\ge46$.

## 4. Counting the exceptions at level five

Fix a parent tree through level four. Its last-level order is still the exposed order just proved. We count the bounded intervals contributed by level-5 children, which need not be exposed.

**Length one.** There are at most $n_4-n_3$ distinct eligible gaps, by the same missing-sibling argument. A pair of parents can have at most two common children. If it has two, the rhombus argument using their fixed tree path puts one level-5 child inside a cycle through the other. By case D that cycle has half-length at least four, so the two parents have different level-2 ancestors in the chosen tree. The level-4 leaves of each assigned level-2 ancestor form one consecutive block, and there are at most $n_2$ transitions between such blocks. Thus at most $n_2$ extra intervals of length one can be counted.

**Length at least two.** There is at least one intermediate level-4 position inside the cycle, not a parent of its apex. By case B, the half-length must be five. Thus the connecting tree path goes through the root, and the interval contains a transition between different assigned level-1 branches. There are at most three such transition gaps. By case C there can be at most two intermediate positions, so the interval length is two or three.

For a fixed transition gap and a fixed one of these two lengths, there is at most one pair of endpoints. Two different intervals of the same length containing this gap would have alternating distinct endpoints, since there are at least 46 positions and the lengths are at most three. This contradicts noncrossing, or disjointness of sectors for the same child. For each endpoint pair at most two common children are possible. This gives at most $3\cdot2\cdot2=12$ longer intervals.

Consequently
$$
 3n_4-n_5\le n_4-n_3+n_2+12,\qquad
 n_5\ge 2n_4+n_3-n_2-12\ge91 .
$$
For the last inequality use $n_4\ge2n_3+n_2$ and $n_3\ge2n_2+3$ **before** using $n_2\ge8$.

## 5. Two more levels

For $i=6,7$ write $n=n_i$ and $v=\sum_{j<i}n_j$. There are $3v$ edges through level $i$. For a face of boundary walk length $m$, counting bridges twice, put $d=m/2-2\ge0$. By Euler's formula
$$
 \sum d=2n-v-4 .
$$
At most $m/2$ boundary positions are on level $i$, so at most $3d+6$ next-level edges enter the face. For $d\ge1$ this is at most $9d$.

A bounded face with $d=0$ cannot receive any such edge. Its boundary is a simple four-cycle. If it has a level-$i$ center of radius $s=R-i$, the neighbors have radius $s+1$, and the opposite radius is $s$ or $s+2$. For a child inside, put $z=2s+1\ge5.92$. As in [the earlier area argument](UPPER.md), the angle subtended by each side at the child is at most its angle at the two minimum endpoint distances: shorten both proportionally until one reaches its minimum, then shorten the other. The fixed minimum is shorter than the edge. For sides between radii $s,s+1$ and $s+2,s+1$ these angle caps have cosines
$$
 B=\frac{z^2-6z+5}{2(z-1)(z-2)},\qquad
 A=\frac{z^2-6z-3}{2z(z-1)} .
$$
Here $B>0$ and $A+B>0$, the latter by $z^3-7z^2+7z+3>0$. Thus either four angles of the first type or two of each total less than $2\pi$, impossible at an interior point.

Only the unbounded face can therefore need the extra six. Summing over faces,
$$
 3n\le9(2n-v-4)+6,\qquad n\ge\left\lceil\frac{3v+10}5\right\rceil .
$$
This gives $n_6\ge103$ and $n_7\ge165$.

## 6. The final area contradiction

Let $H=15R-56$ and $L=2R-1$. The sum of center steps through level seven plus the level-7 radius is $H$. Thus every nonroot disk through that level lies in one of the three disks of radius $H-L$ centered on level one. These also cover the root disk since $H-2L\ge R$.

For a unit direction $u$ let $c(u)$ be the largest dot product with the three unit directions from the root to level one. Projection bounds the radial extent of the union by $H-L+Lc(u)$. Let the three cyclic angular gaps be $g_j$. Integrating the nearest-direction cosine and its square on the two halves of each gap gives
$$
 \overline c=\frac{\sum_j\sin(g_j/2)}{\pi}
   \le\frac{3\sqrt3}{2\pi}<\frac{29}{35},\qquad
 \overline{c^2}=\frac12+\frac{\sum_j\sin g_j}{4\pi}<\frac34.
$$
The first bound uses concavity of sine on $[0,\pi]$. Integrating the squared radial bound therefore gives an upper bound on area divided by $\pi$ of
$$
 (H-L)^2+\frac{58}{35}L(H-L)+\frac34L^2
   =H^2-\frac{12}{35}L(H-L)-\frac14L^2.
$$
Subtract this from the sum of squared radii using the table. With $x=R-473/50\ge0$ the difference is
$$
 \frac{931479}{12500}+\frac{735461}{875}x+\frac{7732}{35}x^2>0 .
$$
The disks would occupy more area than the region containing them. This proves the claim.

## Reproducing the arithmetic

Run these standard-library checks with Python 3.8 or later:

```sh
python3 -I -S -B verify_two_shares.py
python3 -I -S -B verify_946.py
```

The second script uses exact rational arithmetic. It recovers the three coefficients of each known quadratic by finite differences at $x=0,1,2$ and checks their signs. It does not infer a bound from sampling. The planar order and geometric arguments above, including the use of earlier lemmas, are mathematical deductions rather than formal computer proofs.
