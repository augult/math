# A computer-assisted upper bound of 6.8 for Math Magic 29

**Claim under review.** Pack disks with disjoint interiors in the plane.
Every disk of radius greater than one must touch exactly three of radius
one less. Then no disk has radius $R\ge34/5$. Consequently the supremum
of feasible largest radii is at most 6.8. The argument does not settle
6.5 or determine the supremum. This work is AI-assisted and has not
been independently peer reviewed.

This proof does **not** infer an interval result from an exclusion at
one radius. It uses a common normalization in which displacement vectors
at fixed angles depend affinely on a parameter. A convexity argument
then certifies continuous intervals. The checker needs no earlier
packing, global bound, or separate sharing theorem.

## Reduction to local angles

Suppose such a disk $O$ exists. Follow only required contacts to depth
five; a child may have any number of parents. Ignore every other disk,
all nonrequired contacts, and even the child requirement on level 5.
Every level 0 through 4 vertex has three distinct children. All these
radii are large enough for that rule, since $R\ge6.8$.

Multiply lengths by $43/(2R-5)=5\tau$, where
$$
\tau=\frac{43}{10R-25}\in(0,1].
$$
Write $\ell_t(\tau)=43+(t-43)\tau$. The required separation of
distinct disks of levels $i,j$ is $\ell_{68-5(i+j)}(\tau)$.
In particular successive edge lengths are
$$
p=\ell_{63},\quad d=\ell_{53},\quad f=\ell_{43}=43,\quad
h=\ell_{33},\quad k=\ell_{23}.
$$
Here and below letters denoting disks may also denote their centers.
The checker stores the **tags** $63,53,43,33,23$ rather than assuming
those lengths stay fixed. Level labels remain distinct for $\tau>0$.
The endpoint $\tau=0$ corresponds to $R\to\infty$ and is used only
to bound affine expressions. It is not a packing of infinite disks
and does not require the labels of different levels to coincide.

All angles below are in degrees. At a vertex whose children are at
distance $t$, minimum child-child and parent-child angular separations
are, by the cosine rule,
$$
s_t=2\arcsin\frac{t-5\tau}{2t},\qquad
m_t=\arccos\frac{t(t+10\tau)+75\tau^2}{2t(t+10\tau)}.
$$
Only $s_p$ is used at $O$. Elsewhere fix a particular parent ray and a
direction of rotation. The three child rays have unique angles
$u,u+e,u+e+e'$ measured from this ray in $[0,360)$. Each end gap
is at least $m_t$, and both internal gaps are at least $s_t$.
Consequently $m_t\le u\le360-m_t-2s_t$ and
$s_t\le e\le360-2m_t-s_t$. Define the **lean**
$L=180-u-e$. Reversing direction with the same parent negates the
lean, even if the vertex has additional parents. This is an ordering
on a cut circle, not an assumption that all children lie in a semicircle.

Let $H$ be the nondecreasing piecewise-linear function with the following
knots, constant beyond the ends. Both columns in each pair are in **hundredths**
of a degree. These numbers are just a choice of auxiliary function.

```
(-9000,4855) (-4400,4855) (-3800,5055) (-3000,5373) (-2400,5579)
(-1800,5758) (-1400,5985) (-800,6305) (-200,6900) (0,7114)
(800,7836) (1400,8458) (2000,9067) (2300,9280) (3300,10310)
(4000,10890) (4900,11500) (5400,12000) (5600,12240)
(5800,12700) (6800,13900) (7000,14100)
```

We check two inequalities. A local picture can always be reflected to
use the indicated orientation. “First” means first in the specified
ordering, not necessarily closest by Euclidean distance.

* **Internal gap.** At a level-1 center $X$, let $U,V$ be consecutive
  children in the order cut at $XO$, with $U$ one of the two outer
  children and $V$ the middle child. Orient so the internal gap $g$
  runs clockwise from $XU$ to $XV$. At $U$ order children
  counterclockwise from $UX$, and at $V$ clockwise from $VX$.
  Write $J,J'$ for the respective first children, $u,v$ for their
  angles, $e,j$ for first-to-middle gaps and $L=180-u-e$,
  $M=180-v-j$. We check
  $$
  g\ \ge\ H(L)+\tfrac{58}{100}M. \tag{1}
  $$
* **Root gap.** Let $X,Y$ be cyclically consecutive children of $O$
  with clockwise gap $g$ from $OX$ to $OY$. At $X$ take the first
  child $U$ counterclockwise from $XO$ at angle $a$; at $Y$ take
  the first child $V$ clockwise from $YO$ at angle $b$. Order the
  children of $U,V$ from $UX,VY$ respectively, counterclockwise at
  $U$ and clockwise at $V$. Use $J,J',u,v,e,j,L,M$ as above. We check
  $$
  a+b+H(-L)+H(-M)+\tfrac{121}{100}(g-120)>360. \tag{2}
  $$
  We may take $a\le b$ by reflection and exchange of sides. This
  exchanges $L,M$ as well and leaves (2) unchanged. No such sorting
  is used for (1).

**Why this suffices.** At each $X$ draw the three children in
counterclockwise order from $XO$. The first and last are exactly the
two outer children used for the adjacent root gaps. For the first,
the internal gap toward the middle child runs counterclockwise at
$X$, so its ordering at the outer child is clockwise, opposite to
the ordering in (2). For the last, both directions reverse. The
middle child's two leans in (1) are negatives. Hence the sum of
the two internal gaps at $X$ is at least the two $H$ charges used
for this $X$ by (2). The two end gaps at $X$ plus these two
internal gaps total exactly 360. Summing all three copies of (2)
would therefore give a left side at most 1080: the three root gaps
sum to 360, canceling the tilt term. But the right side is strictly
exceeded. The accounting is per parent-child incidence, so a shared
vertex does not spoil cancellation.

## Common geometric tests

**A sibling obstruction.** If the vertex has a sibling at angular gap
$w$ around their parent on the side under consideration, every child
shot on that side, measured from the parent ray, must be at least
$$
B_t(w)=\max\left(m_t,\ 180-w/2-
\arcsin\bigl(\min(1,(t+10\tau)\sin(w/2)/t)\bigr)\right)
$$
for $w\le180$, and we use $m_t$ otherwise. To see this, the sibling
center is at distance $2(t+10\tau)\sin(w/2)$ and bearing $90-w/2$.
A child at distance $t$ must be at least $t$ from it. When a forbidden
arc exists its upper endpoint is the second expression in the maximum.
The lower endpoint is $\arcsin((t+10\tau)\sin(w/2)/t)-w/2$; it increases
up to $\arccos(t/(t+10\tau))<m_t$ for $t=d,f,h,k$ (square-free check:
$t(t+10\tau)+75\tau^2<2t^2$). Once the arc disappears the second expression
is already below $m_t$. $B_t$ is nonincreasing. Here $t$ is an actual edge length, not a tag. The last inequality
follows from $\tau/t\le1/23$; the weaker ratio at $\tau=1$ suffices.
A reflected obstruction acts at the other end of the fan. Inverting such an
inequality always gives a **lower** bound on the sibling gap.

**A bound on the lean at $J$.** Suppose $J$ is the first child of $U$
and its next sibling is at gap $e$ around $U$. The lean at $J$ toward
that sibling is at most
$$
C(e)=\min(180-s_h-B_h(e),\ \lfloor c(e)\rfloor_{\rm tick}),
$$
where $c$ is the interpolation of the following hundredths-degree
pairs (constant outside) **plus $1/8$ degree**, and the floor is to
a multiple of $1/384$ degree.
```
(6500,2877) (6800,3062) (7400,3424) (8000,3817) (8600,4240)
(9200,4690) (9800,5159) (10400,5647) (11000,6152)
(11600,6673) (12200,7207)
```
The first bound is immediate. For the second, take the first child $A$
of $J$ toward the sibling at angle $\beta$, and call the next gap
at $J$ $\delta$. At $A$ use $AJ$ as the positive real direction.
For $E(x)=(\cos x,\sin x)$, $J=hE(0)$,
$U=J-fE(-\beta)$ and the sibling is $U+fE(-\beta-e)$.
Exclude overlaps of $A$ with these two centers and require three
level-5 children at distance $k$ avoiding them. If $z$ is the earliest
possible last shot, the next sibling of $A$ forces
$B_k(\delta)\le360-z$. Thus $\delta\ge s_h$ and the inverse bound
give an upper bound for $180-\beta-\delta$. `Aux::ceiling` checks
this against the rounded-down interpolation at the **left** endpoint
of every retained $e$ interval. Inputs are the full $f$-gap and
$h$-first-shot domains above, with $\beta\ge B_h(e)$.

**Direct sharing: two kite cases.** For (1) if $J=J'$, or for (2) if
$U=V$, write the four centers in order as parent, sibling, common child,
sibling. The two equal long sides have length $t=d$ or $p$ respectively,
and the two short sides have length $b_0=t-10\tau$. The parent and common
child lie on the perpendicular bisector of the sibling segment on
opposite sides: otherwise their distance is at most
$\sqrt{t^2-b_0^2}<b_0+5\tau$, insufficient even if one lies on the
segment. So this is a convex kite.

No additional center of radius at least the common child's radius minus $5\tau$ can lie inside. Its distances to the four vertices would be at least
$b_0,b_0-5\tau,b_0-10\tau,b_0-5\tau$.
In both cases $b_0\ge43$ and $0<\tau\le1$, so each pair of
consecutive squared lower bounds sums to more than the intervening
side squared: both differences are at least
$b_0^2-30b_0\tau-75\tau^2>0$. All four sides would subtend acute
angles, impossible.
A contact segment lies inside its endpoint disks except at their contact;
it cannot leave through a nonincident side, nor can three positive
disks with disjoint interiors meet at one point. Thus no such incident
ray enters the kite's interior. In particular $g$ must be the interior
gap $<180$: if the chosen order went the long way at the parent, the
common child would be last, not first, at each sibling. This also takes
care of wrap-around.

Let $x=\arcsin(t\sin(g/2)/b_0)$ and $z=x+g/2$.
The interior angles at the common child and at each sibling are $2x$
and $180-z$ respectively. All three next children lie on the exterior
arc of length $360-2x$. This gives the following checks, with
$L_* =180-m_f-s_f$.

* For (1), $L=z-e$, $M=z-j$. The two leans of the common child's
  fan from its two parent rays **toward the exterior** sum to $2x$:
  the distances to the middle ray along that arc sum to $360-2x$.
  The next siblings at gaps $e,j$ block these exterior ends. Hence
  $C(e)+C(j)\ge2x$. `Aux::kite(false,...)` ranges over the full $e$
  domain and uses $j\ge s_f$, this inverse $C$ bound, and
  $e,j\le z+L_*$.
* For (2), $a=b=180-z$. Here the leans as defined in (2) start
  **through the empty interior** before reaching the exterior children,
  so $-L-M=2x$. `Aux::kite(true,...)` ranges the first reversed lean
  over $[-L_*,L_*]$ and uses the lower bound on $2x$ for the other.

Both searches begin at $s_t$ and go through 180. If the sine ratio is
certainly above one, or $180-z$ too small, the interval is discarded.

## All remaining cases

`Tree::run` uses these closed domains:
$$
\begin{array}{c|c|c|c}
 &g&a,b&u,v\\ \hline
(1)&[s_d,360-2m_d-s_d]&0&[m_f,360-m_f-2s_f]\\
(2)&[s_p,360-2s_p]&[m_d,360-m_d-2s_d]&[m_f,360-m_f-2s_f].
\end{array}
$$
The gap endpoints follow by subtracting the minimum other gaps. For
(1) impose $u,v\ge B_f(g)$; for (2) impose $a,b\ge B_d(g)$.
The tests deliberately ignore the existence of unrelated disks if
it does not help the inequality.

In `Box::build` use $J$ as origin and $JU$ as the positive real ray.
Successive centers, by the rotations just defined, are
$$
U=fE(0),\quad X=U-dE(-u).
$$
For (2) put
$$
O=X+pE(-u-a),\quad Y=O-pE(-u-a-g),\quad
V=Y+dE(-u-a-g-b),\quad q=-u-a-g-b.
$$
For (1) put $V=X+dE(-u-g)$, $q=-u-g$. In both cases
$J'=V-fE(q-v)$. When available, the next siblings are
$U-fE(e)$ and $V-fE(q-v-j)$. The right-side test exchanges
$a,b$ and $u,v$ and reflects, so the same formulas apply.
`Box::restrict_u` is the same shortened chain starting at $U$
with $UX$ on the positive real ray. It uses $O,Y,V$ as obstacles
for $U$ and its three shots in (2). It discards no additional case:
$U=V$ was handled by the kite.

All differently leveled centers are distinct. Same-level centers must
either coincide or have the sum of the radii as a minimum distance.
In (1) $J=J'$ was handled by the kite, but in (2), with $U\ne V$,
**both $J=J'$ and $J\ne J'$ are admitted**: `Ball::ok` tests the
union of zero distance and sufficient separation. The same allowance
is made for the opposite next sibling. Any coincident obstacle that
is retained merely repeats an already valid required distance (e.g.,
a child of $J$ must be at distance at least $h$ from $J$).
No pair of newly considered level-4 or level-5 children from different
fans is tested against one another. They may also be shared. Only
distinct siblings of one parent incur sibling separation. Dropping
other constraints enlarges rather than shrinks the search domain.

For each local scene, keep a union of closed arcs allowed for each shot.
The earliest placement of three rays with separation $s$ is obtained
greedily: the first available point, then the first at least $s$ later,
and so on. Induction shows these are lower bounds on any ordered
placement. Reverse greed gives upper bounds. Thus isolation of an exact
tangency is allowed. At $J$ let the three shot angles in positive order
from $JU$ be $y_1,y_2,y_3$. The next sibling at $U$ is on the other
side, so $B_h(e)\le360-y_3$ and $C(e)\ge y_2-180$. `Children::gap`
inverts these with the earliest positions, obtaining $e\ge s_f$ and
possibly stronger bounds (likewise $j$). These give upper bounds on
$L,M$. Conversely the upper bound on $e$ restricts $y_2,y_3$.

`Children::extend` further tests, for each proposed level-4 shot interval,
whether three level-5 arcs remain after all scene obstacles. The
preceding sibling blocks the initial end and the following one the
final end via $B_k$, using **upper** bounds on sibling gaps. For a
level-4 shot $\alpha$, its own parent ray has direction $\alpha+180$;
varying $\alpha$ rotates the whole length-$h$ then length-$k$ path,
so the extra displacement bound uses $h+k$. This eliminates only
individually impossible shots. Early stopping after two passes or at
a cell width limit retains any uncertainty.

`Tree::excluded` uses upper bounds for both leans, since these give
the worst sides of both inequalities. It uses $H$ rounded **up** for
(1), **down** for (2); nonnegative slack suffices in (1), strictly
positive in (2). `minlean` binary searches the monotone possible
failure condition with the other lean at its upper bound. One tick
below the first possible integer is a safe necessary lower bound on
the actual lean of a counterexample. This restricts $u,v$ by
$u+e=180-L$, $v+j=180-M$ and similarly bounds $e,j$. All remaining
boxes are bisected into closed halves; reaching one tick unresolved
is a failure, never a successful verification.

## How an interval of radii is covered

The verifier uses the following three facts. None requires monotonicity
of the existence of an entire packing.

1. For $t=\ell_a(\tau)$, the ratio $\tau/t$ is increasing, with
   derivative $43/t^2$. Therefore $s_t,m_t,B_t(w)$ are nonincreasing
   with $\tau$ for fixed $w$: their only parameter dependence is
   through $\tau/t$, and
   $\cos m_t=1/2+(75/2)(\tau/t)^2/(1+10\tau/t)$.
   Use the **right** endpoint for these lower bounds. The ratio
   $t/b_0=1+10\tau/b_0$ in the kite argument is increasing. Bound
   the arcsine from below at the left endpoint with the lower $g$
   and above at the right endpoint with the upper $g$, capping
   the upper bound at 90. The functions $H,c$ themselves do not
   vary. The interpolation part of $C$ is checked over all
   $\tau$ before the general cases; its elementary part uses the
   lower bounds on $s_h$ and $B_h$ for the current interval.
2. Hold all angles fixed. Every center relative to any of the chosen
   coordinate frames is a sum of fixed unit vectors multiplied by
   affine lengths. So is every displacement $V(\tau)$ used in a
   separation test. If a pair's required distance is $r(\tau)$,
   the function $\|V(\tau)\|-r(\tau)$ is convex. **Strict overlap
   for that same pair at both ends** implies strict overlap
   throughout, by the triangle inequality. These endpoint centers
   need not themselves form valid packings. They are the formula
   for the same choice of angles evaluated at two parameter values.
   When coincidence is allowed, `Ball::ok` additionally requires
   one coordinate to have the same strict sign at both ends before
   rejecting a pair. That coordinate is affine, so it cannot be
   zero anywhere between.
3. For each angular query, `Arcs::exclude` constructs an open
   forbidden cone separately at each endpoint, with errors uniform
   over the proposed angle box. It removes only the intersection
   for the **same obstacle**. Consequently every angle removed
   is forbidden throughout the parameter interval by fact 2.
   No intersection between forbidden cones from different obstacles
   is used. Cones narrower than a semicircle can be intersected
   after moving one center by a whole number of turns so the
   centers differ by at most 180. A wholly forbidden circle is
   handled separately. Open ends and the cut at zero are retained.

The two covers in `main` are lists of integer cuts in millionths of
$\tau$. Each pair of consecutive cuts defines a closed **real** interval.
The ceiling and kite tests use one partition, and the two general
inequalities use another. Each starts at 0, ends at 1, and is checked
for strict ordering. In particular these are not sampled radii.
The 23 auxiliary intervals and 4 general intervals each cover
the **entire** parameter range. They need not be paired or matched:
whichever general interval contains a proposed configuration, its
own parameter belongs to at least one of the auxiliary intervals.

For example, write $V_0,V_1$ for the two endpoint displacements of the
same labeled pair and $r_0,r_1$ for its required distances. The tested
strict inequalities give, simultaneously for every choice in the angle box,
$$
\|(1-t)V_0+tV_1\|
\le (1-t)\|V_0\|+t\|V_1\|
< (1-t)r_0+tr_1,\qquad 0\le t\le1.
$$
This argument does not infer a common overlap from one pair failing
on the left and a different pair failing on the right. Even if a path
label repeats another label at an interior parameter, its algebraic
endpoints are still defined by the edge formulas. For a potentially
identical pair, failure of the strict coordinate-sign test retains
the box, regardless of the two overlap tests.

## Arithmetic and reproduction

Angles are integer multiples of $1/384$ degree at box boundaries;
the underlying angles range continuously. `make_trig` checks sine
and cosine to $10^{-9}$ by outward-rounded integer interval rotations,
starting from the one-tick Taylor bounds and
$3.14159265358979323<\pi<3.14159265358979324$. The control script
checks this bracket by Machin's formula. The one-tick angle $x$ has
$x^2<3\cdot10^{-9}$, so $10^{17}x^4/24<1$ and
$10^{17}x^5/120<1$. `Geometry` obtains lower angle bounds by integer
sine/cosine comparisons, using an upper arcsine bound in $B$. Each
monotone inverse lower bound backs off a tick, or certifies that not
even the extreme endpoint works.

Lengths are stored in millionths. A nominal edge's vector error is
less than two length ticks, including direction and truncation.
`Scene::add` sums these errors plus a rotation allowance for each
turn. Perturb angles from the anchor toward the end: at each turn the
remaining subchain still has its nominal length up to the edge errors,
because earlier turns rotated it rigidly. A turn of at most $x$ moves
a vector of length $\ell$ by at most $2\ell\sin(x/2)$ for $x\le180$
and $2\ell$ otherwise. Every proposed square-root upper bound is
checked by squaring. For an obstacle enclosed in a ball, reduce the
required distance by the error. `Arcs::exclude` uses floating point
only to suggest a cone. Its two angular endpoints are verified strictly inside
the forbidden disk by integer dot products with sine/cosine error
subtracted. Both projections on the obstacle vector are nonnegative
and the cone width is below 180, so intermediate projections are at
least the smaller endpoint projection. Only the open cone is removed.
Floating-point suggestions cannot by themselves reject a box.

The nominal chain lengths sum to at most 318 units; even adding a
shot gives at most 361. Rotation-loss sums are bounded by twice the
sum of the suffix lengths, below 1,600 units per chain including rounding. With the optional
level-4 shot rotation allowance the combined error is below 1,800.
Squared distances and squared errors fit signed 64 bits, with wider
products explicitly using 128 bits. The largest recurrence products
are below $3\cdot10^{34}$, within signed 128 bits.

Use a C++17 compiler with signed 128-bit integers, assertions enabled
and no fast-math. The reference run used GCC; python3 is only needed
for the regression checks and negative controls. Run:

```sh
g++ -std=c++17 -O3 check_all68.cc -o check_all68
./check_all68
python3 controls_all68.py
```

Reported run with undefined-behavior and bounds sanitizers (different
valid cone proposals can change the counts):

```
ceiling: 20367; internal kites: 113209; root kites: 57575
tau in [0,500000] / 1000000
  inner: 749 boxes, 0 extended
  root: 557663 boxes, 75968 extended
tau in [500000,750000] / 1000000
  inner: 3807 boxes, 387 extended
  root: 2091059 boxes, 266568 extended
tau in [750000,900000] / 1000000
  inner: 10239 boxes, 2557 extended
  root: 4288219 boxes, 696705 extended
tau in [900000,1000000] / 1000000
  inner: 23369 boxes, 11502 extended
  root: 8681605 boxes, 2935720 extended
PASS: 15847861 boxes covering all R >= 34/5.
```

The controls also check small synthetic cases: two paths that coincide
inside the interval, opposite endpoints blocked by different obstacles,
a tangency at one endpoint, and strict overlap by the same pair at both.
These cases use exact integer coordinates, not complete packings.

The five negative controls must stop at an unresolved interval, not
succeed or crash. They tighten the ceiling, increase the low-end
internal charge, demand an extra 30 degrees of root slack at 6.8,
try to reuse the ceiling at $R=6805/1002$ (about 6.79142, $\tau=1.002$),
and coarsen the auxiliary cover to a single interval. Failure of the
fourth control does **not** show that 6.79142 is feasible; it shows why
this certificate cannot simply be extended below the stated threshold.
