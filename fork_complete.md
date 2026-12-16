# A forbidden fork at a shared second-level disk

For [Math Magic #29](https://erich-friedman.github.io/mathmagic/unsolved.html), let a **child** mean a tangent disk whose radius is one less. All interiors are disjoint, and every disk of radius greater than 1 has exactly three children.

**Claim.** Let a disk of radius $R\ge 61/10$ have two children $P,Q$ sharing a child $S$. Of the three children of $S$, at most one can also be a child of another child of $P$ or $Q$.

This excludes a particular way of sharing disks in the first few layers. It does **not** preclude a shared second-level disk, prove that 6.5 is impossible, or improve the lower bound. No symmetry is assumed. The proof is AI-assisted and not peer reviewed.

## The empty quadrilaterals

Use the disk labels for centers. Write $O$ for the starting disk, and let $A$ be another child of $P$ sharing a child $G$ with $S$. Put
$$
 f=2R-5\ge36/5,\qquad d=f+2,\qquad h=f-2.
$$
The quadrilaterals $OPSQ$ and $PSGA$ have sides, in cyclic order, $(d+2,d,d,d+2)$ and $(f+2,f,f,f+2)$. Each is a convex kite: for sides $(b+2,b,b,b+2)$, the first and third vertices are on the perpendicular bisector of the other diagonal. If they were on the same side, their distance would be at most $\sqrt{(b+2)^2-b^2}<b+1$, contrary to disjointness. Neither can lie on the diagonal.

No center of a further disk of radius at least the radius of the third vertex minus one is inside either kite. Indeed, distances from such a center to the first, second, third and fourth vertices are at least $b,b-1,b-2,b-1$. For $b\ge36/5$,
$$
 b^2+(b-1)^2>(b+2)^2,\qquad (b-1)^2+(b-2)^2>b^2.
$$
Thus every side subtends an acute angle there, impossible since the four angles add to $2\pi$.

A segment joining centers of tangent disks lies within the two disks, so it cannot cross an edge of a kite of other disks. No three disks with disjoint interiors and positive radii can meet at a point. Hence none of the forbidden disks tangent at a kite vertex can have its center ray in that vertex's interior angle.

## Ordering the children

At $S$ all three children lie on the exterior arc from $SP$ to $SQ$ of the first kite. The interior angle from $SP$ to $SG$ of the second kite lies on that exterior arc: going the other way would put $G$ inside the first kite or $Q$ inside the second. No other child of $S$ lies between $SP$ and $SG$, by emptiness of the second kite. Thus $G$ must be the first child on this arc. Analogously, any child shared via $Q$ must be the last.

Suppose two children are shared this way. Call them $G_1,G_2$, and the middle child $H$. On each side (dropping the index) let $2x=\angle SGA$, $2z=\angle SPA$, and $\delta=\angle GSH$ measured along the exterior arc. The angle $\angle PSG$ in the second kite is $\pi-x-z$, and
$$
 \sin z=\frac f{f+2}\sin x,\qquad
 \sin x\ge\frac{f+1}{2f},\qquad
 \cos x\ge\frac{f-3}{2f}.
$$
The first two relations follow from $SA=2f\sin x=2d\sin z\ge f+1$. The third follows from $PG\ge f+1$ and the cosine rule in $PSG$, since $\cos x=(f^2+PG^2-d^2)/(2f\,PG)$ increases with $PG$.

Set $\tau=\arcsin((d+1)/(2d))$. As $PQ\ge d+1$, the first kite's angle at $S$ is at least $2\tau$. Summing angles there gives
$$
 \delta_1+\delta_2\le (x_1+z_1-\tau)+(x_2+z_2-\tau).
$$
Choose a side with $\delta\le y=x+z-\tau$. In particular $0<\delta\le y<\pi$.

## No room for three children of G

At $G$, its three children must lie on the exterior arc from $GS$ to $GA$, of length $2\pi-2x$. They have center distance $h$ from $G$. At each end of the arc, $S$ and $A$ exclude angles below $\mu$; two children require angular separation at least $a$, where
$$
 \cos\mu=\frac12+\frac3{2fh},\qquad a=2\arcsin\frac{h-1}{2h}.
$$
These follow by the cosine rule. Also $GH=2f\sin(\delta/2)$. The ray $GH$ makes angle $\eta=\pi/2-\delta/2$ from $GS$ into the exterior arc, since $H$ is on the other side of line $GS$ from $A$. Disk $H$ excludes angles below $\nu=\arccos(q\sin(\delta/2))$ from this ray, where $q=f/h$. The interval check below ensures $q\sin(y/2)<1$.

This exclusion joins the one from $S$ without an isolated feasible direction between them. If $\eta\le\mu$ this is immediate. Otherwise $\tan(\delta/2)<\cot\mu$; since $q\cos\mu<1$ for $f\ge36/5$, this implies
$$
 q\sin(\delta/2)<\sin(\delta/2+\mu)=\cos(\eta-\mu).
$$
So $\nu>\eta-\mu$. Consequently three children would require
$$
 2x+\mu+2a+\pi/2-y/2+\arccos(q\sin(y/2))\le 2\pi,
$$
using monotonicity in $\delta\le y$.

## Exact angle check

Set $U=2x+\mu+2a$, $T=3\pi/2-U+y/2$. The last requirement says $\arccos(q\sin(y/2))\le T$. Here $T<\pi$: indeed $2x>\pi/3$, $\mu>\pi/4$, and $a>\pi/4$ since $(h-1)/(2h)\ge 21/52>\sin(\pi/8)$. A negative $T$ is already impossible. Otherwise it suffices to show $\cos T>q\sin(y/2)$. Expanding $\cos T$ and multiplying by $2\cos(y/2)>0$, this is exactly
$$
 -\sin U\,(1+\cos y)>(q-\cos U)\sin y.
$$

Run `python3 -I -S -B verify_fork.py` with Python 3.8 or later. This checks the strict inequality and $q^2(1-\cos y)<2$ using only integer intervals with outward rounding. It covers $0\le t=1/f\le5/36$, $(1-3t)/2\le c=\cos x\le 7/8$; the actual parameters lie in this domain since $\sin x>1/2$. The sines and cosines of $x,z,\tau,\mu,a/2$ are obtained from the formulas above and nonnegative square roots. Angle addition gives the needed functions of $U,y$. Every surviving interval box satisfies the contrary inequality, proving the claim.

## Consequence for the first three levels

Keep only descendants of $O$. Say a third-level disk has a **cross-branch share** if it is a child of two second-level disks with no common first-level parent. Write $k$ for the number of shared second-level disks.

For any parent of radius $u$ in the first two levels (starting with $O$), any two of its children have at most one shared child: the kite argument puts the common child on the opposite side of the line of those two centers from the parent. Its two distances are prescribed, so the intersection there is unique. Also, no disk can be a child of all three siblings. Their centers are distinct points on a circle about their parent; only that parent is equidistant from all three, and at the wrong distance.

Whenever two siblings share a child, their angular gap at the parent is less than $120^\circ$. Indeed half that angle is a base angle in the triangle formed by the parent, one sibling and the shared child. With $D=2u-1$, the cosine rule gives its cosine at least
$$
\frac{D^2+(D-1)^2-(D-2)^2}{2D(D-1)}=\frac{D+3}{2D}>\frac12,
$$
since the distance from the parent to the shared child is at least $D-1$ and the cosine increases with that distance. This angular gap cannot contain the third sibling's center ray by the empty kite argument above. Hence at most two of the three sibling pairs can share a child, since the three successive angular gaps add to $360^\circ$.

In particular $k\le2$, and the second level has $9-k$ disks. At each first-level parent, draw a graph on its three children: an edge denotes that the pair shares a third-level disk. Each graph has at most two edges. Each shared second-level disk occurs in two graphs, but by the forbidden-fork result it must be isolated in at least one of them: a child shared via one first-level parent must be first on the exterior arc, and one shared via the other must be last. Each graph containing $j$ such designated isolates loses at least $j$ of its possible two edges ($j\le k\le2$). Thus the three graphs have at most $6-k$ edges altogether.

If there is no cross-branch share at level three, then a third-level disk with $m$ parents accounts for at least $m-1$ graph edges, since each pair of those parents has a common first-level parent. No two such disks use the same edge by the uniqueness above. The $3(9-k)$ required child incidences therefore demand at least
$$
3(9-k)-(6-k)=21-2k
$$
distinct third-level disks. In particular with one early share, 18 or fewer third-level disks require a cross-branch share; with two early shares, 16 or fewer require one. This count does not assume the three branches are congruent.
