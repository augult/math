# Two neighboring shared branches cannot both fork

Consider the same circle-packing problem. Start with a disk of radius $R\ge323/50=6.46$, and number levels by the number of child steps from this disk. All circles enclose disjoint interiors. A child is an externally tangent disk with radius one less.

**Claim.** Suppose a first-level disk $P$ has three children $A_1,M,A_2$. Suppose $M$ shares a child $G_i$ with each $A_i$, and call its third child $H$. Say $G_i$ **forks** if it has both of the following:

- a child $E_i$ shared with $H$;
- another child $F_i$ shared with a child $J_i\ne G_i$ of $A_i$.

Then **at most one** of $G_1,G_2$ forks. In particular a pair of adjacent, fully shared branches of this type is impossible at radius 6.5. No symmetry is assumed. The claim does **not** preclude a single fork, a less connected arrangement, or radius 6.5 itself. The proof is AI-assisted and not peer reviewed.

## Empty kites and angular order

Put $h=2R-7\ge148/25$, $f=h+2$, $d=h+4$, $k=h-2$. The distances from a disk at levels 1, 2, 3 and 4 to a child are respectively $d,f,h,k$.

We use a kite whose first vertex has two children sharing a child, in cyclic order parent, child, shared child, child. Its side lengths are $m+2,m,m,m+2$, for $m=f$ or $m=h$. The first and third vertices are on opposite sides of the other diagonal: otherwise their distance would be at most $\sqrt{(m+2)^2-m^2}<m+1$, violating nonoverlap. The kite is convex.

No further disk of radius at least the radius of the third vertex minus one has its center in this kite. The four distances from such a center to the vertices are at least $m,m-1,m-2,m-1$. Each edge subtends at most its angle at these two minimum distances. Indeed, proportionally shorten the two distances until one hits its minimum, increasing the angle by the cosine rule. Shorten the other to its minimum; the fixed distance is less than the edge, so this cannot decrease the angle. The two distinct angle caps have cosines
$$
\frac{m^2-6m-3}{2m(m-1)},\qquad
\frac{m^2-6m+5}{2(m-1)(m-2)}.
$$
Their sum is positive, since $m^3-7m^2+7m+3$ is positive and increasing for $m\ge148/25$. Thus the two angle caps sum to less than $\pi$, inconsistent with four angles adding to $2\pi$.

A segment connecting centers of tangent disks lies within the two disks. It cannot cross an edge connecting other tangent disks, since no three positive disks with disjoint interiors can meet at a point. Hence a forbidden disk tangent at a kite vertex cannot have its center ray in that vertex's interior angle.

For the two kites $PMG_iA_i$, the interior angles at $M$ run from $MP$ to $MG_i$ on opposite sides: if they used the same side, one $G_i$ would enter the other kite. Thus $H$ lies in the remaining arc between $G_1,G_2$. On either side suppress the index $i$ and write
$$
2a=\angle MPA,\qquad 2b=\angle MGA,\qquad y=\angle GMH
$$
with $y$ measured along this remaining arc. Since $MA=2d\sin a=2f\sin b$, the angle $\angle PMG$ is $\pi-a-b$. It follows that
$$
y_1+y_2=(a_1+b_1)+(a_2+b_2).
$$
Choose a side with $y\le a+b$.

Suppose both sides fork. At each $G$, the two kites $MGEH$ and $AGFJ$ lie outside $PMGA$ at $G$: their arcs from $GM$ toward $GE$ and from $GA$ toward $GF$ must be exterior or one kite would contain a forbidden center ray. These two exterior arcs cannot overlap, for the same reason. The third child $U$ of $G$ is between $E,F$ in the remaining arc.

## An angular budget for each fork

Use variables $x,z,\delta$ at either endpoint $V$ of the fork, labeled $E$ or $F$. Put $B=M$, $W=H$ at $E$ and $B=A$, $W=J$ at $F$; then the kite is $BGVW$. Define
$$
2x=\angle GVW,\qquad 2z=\angle GBW,\qquad \delta=\angle VGU
$$
with $\delta$ measured along the remaining arc containing $U$. As before,
$$
\sin z=\frac h f\sin x,\quad \sin x\ge\frac{h+1}{2h},\quad
\cos x\ge\frac{h-3}{2h}.
$$
The second bound uses $GW\ge h+1$, and the third follows from $BV\ge h+1$ by the cosine rule in $BGV$. At $G$ the kite angle $\angle BGV$ is $\pi-x-z$. Write $L_V=x+z-\delta$. Summing angles at $G$ gives
$$
L_E+L_F=2b.
$$

We prove two bounds, using $\tau=\arccos(11/15)$ and $\kappa=f/d$:
$$
L_V<\tau,\qquad L_V<2\theta-\tau,\qquad
\theta=\arg(\kappa+\exp(2iz)).
$$
The argument is in $(0,\pi/2)$: the positive real part is checked by the verifier. On the chosen side, at $E$ we have $2z=y\le a+b$ and $\sin a=\kappa\sin b$. Hence
$$
\sin(2z-b)\le\kappa\sin b,\qquad
\sin(2z)\cos b\le(\kappa+\cos(2z))\sin b,
$$
so $\theta\le b$. The two bounds then imply $L_E+L_F<(2b-\tau)+\tau=2b$, a contradiction.

## Proving the two bounds

It suffices to show $\delta>Y$ for each of $Y=x+z-\tau$ and $Y=x+z+\tau-2\theta$. Both lie in $(-\pi,\pi)$; for the second use $\theta>z$, since rotating $\kappa+\exp(2iz)$ by $-z$ leaves positive imaginary part. If $Y$ is below the sibling spacing $2\arcsin((h-1)/(2h))$, the inequality is immediate.

Otherwise suppose $0<\delta\le Y$. At $V$, its three fifth-level children must all lie on the exterior arc from $VG$ to $VW$ of length $2\pi-2x$. Each has center distance $k$ from $V$. Both ends exclude angles below $\mu$, and each pair of children requires angular separation at least $s$, where
$$
\cos\mu=\frac12+\frac3{2hk},\qquad s=2\arcsin\frac{k-1}{2k}.
$$
Also $VU=2h\sin(\delta/2)$. The ray $VU$ makes angle $\eta=\pi/2-\delta/2$ from $VG$ into the exterior arc, since $U$ is on the other side of line $VG$ from $W$. Write $q=h/k$. The verifier checks $q\sin(Y/2)<1$, so $U$ excludes angles below $\nu=\arccos(q\sin(\delta/2))$ from this ray. This exclusion overlaps the one from $G$. Indeed if $\eta>\mu$ then $\tan(\delta/2)<\cot\mu$, and $q\cos\mu<1$ implies
$$
q\sin(\delta/2)<\sin(\delta/2+\mu)=\cos(\eta-\mu).
$$
Thus $\nu>\eta-\mu$; the overlap is immediate if $\eta\le\mu$.

Using monotonicity in $\delta\le Y$, the three children would therefore require
$$
D+\pi/2-Y/2+\arccos(q\sin(Y/2))\le 2\pi,
\qquad D=2x+\mu+2s.
$$
The verifier checks $\sin D<0$, hence $\pi<D<2\pi$ since $0<D<3\pi$. Therefore $T=3\pi/2-D+Y/2<\pi$. The requirement is impossible if $T<0$. Otherwise it suffices to show $\cos T>q\sin(Y/2)$. Expanding and multiplying by $2\cos(Y/2)>0$ gives exactly
$$
-\sin D\,(1+\cos Y)>(q-\cos D)\sin Y.
$$

## Integer interval check

Run `python3 -I -S -B verify_adjacent.py` with Python 3.8 or later. The program treats $t=1/h$ and $c=\cos x$ as independent intervals on $[0,25/148]\times[73/296,7/8]$, discarding boxes entirely outside the bounds above. For each of the two test angles, it either certifies a negative angle or one below sibling spacing, or checks the three strict inequalities used in the angular argument. It uses only integer interval operations with outward rounding. All trigonometric expressions use the above formulas, positive square roots and angle addition. The real and imaginary parts of $\exp(-2i\theta)$ are obtained by squaring the conjugate of $\kappa+\exp(2iz)$ and dividing by its squared norm. The check is not a formalization of the geometric argument.
