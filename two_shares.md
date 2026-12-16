# Two shared second-level disks cannot fit at radius 6.46 or above

Consider a disk $O$ of radius $R$ in a packing as in [Math Magic 29](https://erich-friedman.github.io/mathmagic/unsolved.html). Interiors are disjoint, and each disk of radius greater than one is tangent to exactly three **children** of radius one less. Number levels by the number of child steps from $O$.

**Theorem.** If $R\ge323/50=6.46$, at most one pair of the three children of $O$ can share a child. In particular at least eight distinct second-level disks are required.

No symmetry or restrictions on sharing in later levels are assumed. By [the first sharing bound](fork_complete.md), if no third-level disk has two parents without a common first-level parent, there must also be at least $21-2=19$ distinct third-level disks. This extra condition is for the count of 19 **only**.

This result rules out an entire family of layouts, **not** radius 6.5. Zero or one second-level share is still possible as far as the theorem is concerned. This is an AI-assisted argument with integer interval checks, not a peer-reviewed proof.

## Setup

Labels denote disks or their centers. Write
$$
 f=2R-5\ge198/25,\qquad d=f+2,\qquad h=f-2,\qquad k=f-4.
$$
The successive distances to a child at levels 1, 2, 3 and 4 are $d,f,h,k$. If the incoming and outgoing distances at a center are $m,n$ with $m=n+2$, the cosine rule gives the minimum angular separations
$$
 s(n)=2\arcsin\frac{n-1}{2n}
 \quad\text{between children},\qquad
 \mu(m,n)=\arccos\left(\frac12+\frac3{2mn}\right)
 \quad\text{between a parent and a child}.
$$
Use $s,\mu$ for $(d,f)$, $s_0,\mu_0$ for $(f,h)$ and $s_1,\mu_1$ for $(h,k)$.

We use the [empty kite argument](fork_complete.md): if two siblings share a child, their parent, the siblings and the shared child form a convex kite with the parent and shared child on opposite sides of the line of siblings. For the kites with shorter side $d$ or $f$ used here, no further center of radius at least the shared child's radius minus one lies inside. Nor can a tangent disk of such a radius enter an interior angle: its center segment cannot cross a segment joining other tangent disks. In particular, a pair of first-level disks can have only one common child. All three cannot share a child because their only common equidistant point is $O$.

Suppose two pairs share. Name the first-level disks $P,Q_1,Q_2$. Let $P$ and $Q_i$ share $S_i$, and let $H$ be the third child of $P$. The two kite interiors at $P$ run from $PO$ on opposite sides: otherwise one $S_i$ ray would be inside the other kite. Thus $H$ lies in the remaining arc between $S_1$ and $S_2$.

On each side omit the index $i$. Use angles
$$
 2a=\angle POQ,\qquad 2b=\angle PSQ,\qquad y=\angle SPH,
$$
where $y$ follows the arc just specified. The kite angle at $P$ is $\pi-a-b$. In particular, with $\rho=y-a-b$,
$$
 \rho_1+\rho_2=0,\qquad
 \sin a=\frac d{d+2}\sin b,\qquad
 \sin b\ge\frac{d+1}{2d},\qquad
 y\ge2\arcsin\frac{d-1}{2d}.
$$

Name the three children of $S$ in order $U,T,W$ along the exterior arc from $SP$ to $SQ$. Let $\alpha$ be the gap from $SP$ to $SU$ and $\delta$ from $SU$ to $ST$. We have
$$
 \alpha\ge\mu,\qquad \delta\ge s,\qquad
 \alpha+\delta\le2\pi-2b-s-\mu,\qquad b\le\pi-s-\mu.
 \tag{1}
$$
At $H$, order its three children $V_1,Z,V_2$ around the circle starting from $HP$ toward the $S_1$ side. Thus from $HP$ toward the $S_i$ side the first two are $V_i,Z$. Write $\beta$ for the gap from $HP$ to $HV$ on that side and $\epsilon$ from $HV$ to $HZ$. As $Z$ is the same from both sides,
$$
 (\beta_1+\epsilon_1)+(\beta_2+\epsilon_2)=2\pi.
$$

**Strategy.** We will show on each side that
$$
 \beta+\epsilon+\tfrac54\rho>\pi.
 \tag{2}
$$
The two inequalities sum to a contradiction. Fix a side and suppose instead that
$\beta+\epsilon\le\pi-\tfrac54\rho$. We treat $U=V$ and $U\ne V$ separately, without specifying any other contacts.

## Two useful angle estimates

### Side budgets

The check called `budgets` proves
$$
\begin{aligned}
 a+b&<121^\circ,\\
 2\pi-2s-\mu+\tfrac54a-\tfrac34b&<210.5^\circ,\\
 \tfrac65(\pi-s-\mu)+\tfrac54a-\tfrac{23}{20}b&<79.5^\circ,\\
 y&>a+b-24^\circ.
\end{aligned}
\tag{3}
$$
The first three are inequalities in $1/f,b$ using the bounds above. For the last, suppose $y\le Y=a+b-24^\circ<\pi$. In units of $f$, put
$$
 S=(0,0),\quad H=(q,0),\quad P=(q/2,-(d/f)\cos(y/2)),\quad
 q=2(d/f)\sin(y/2).
$$
Then $U=(\cos\theta,\sin\theta)$, where $\theta=\alpha-\pi/2+y/2$. This orientation follows because $SU$ is the first child ray from $SP$ on the side toward $SH$, outside $OPSQ$. Nonoverlap gives $UH\ge1$ in these units, hence $q\ge2\cos\theta$.

In fact $\theta>0$. Otherwise $\alpha,y>45^\circ$ imply $\theta>-22.5^\circ$ and $y/2\le\pi/2-\mu$, giving
$q\le 2(d/f)\cos\mu=1+2/f+3/f^2<2\cos(22.5^\circ)$, a contradiction. Now (1) gives
$$
 \theta\le \Theta=2\pi-2b-2s-\mu-\pi/2+Y/2 .
$$
For surviving boxes the checker gives $\Theta<\pi/2$ and $2(d/f)\sin(Y/2)<2\cos\Theta$, again impossible.

Consequently $|\rho|<24^\circ$ by applying the last inequality to both sides. In particular $y<145^\circ$ and we may keep these coordinates. Define $\psi=\beta-\pi/2+y/2$, so $V=(q-\cos\psi,\sin\psi)$. As for $\theta$, we have $\psi>0$; (1) and the assumed failure of (2) give $\theta,\psi<\pi$.

### A bound from an adjacent sibling

For a sibling gap $v$ at a common parent define
$$
 B_{m,n}(v)=
 \max\left(\mu(m,n),\frac\pi2-\frac v2+
       \arccos\left(\min\left(1,\frac mn\sin\frac v2\right)\right)\right)
 \quad(0<v<\pi)
$$
and set $B_{m,n}(v)=\mu(m,n)$ for $v\ge\pi$. This nonincreasing function bounds from below the angle to the first child measured from the parent ray on the side toward that sibling. Indeed for $v<\pi$ the sibling is at distance $2m\sin(v/2)$ and its ray makes angle $\pi/2-v/2$ from the parent ray. The exclusion overlaps the one from the parent, with no isolated legal direction in between, by the calculation in [the first sharing proof](fork_complete.md); $(m/n)\cos\mu(m,n)<1$ for $n\ge98/25$. If the sibling gives no exclusion, $\pi/2-v/2\le\mu(m,n)$. For a gap of at least $\pi$ we use only the parent.

## The corner lemma

Let a level-2 disk $B$ have level-3 children $G,J$, with angular gap $w$ at $B$. At $G$ take the first two level-4 children $F,E$ starting from $GB$ on the side toward $J$; let $p$ be the turn to $GF$ and $r$ the further turn to $GE$. Then
$$
 w+p+r>212^\circ,\qquad \tfrac65 w+p+r>227.5^\circ.
 \tag{4}
$$
For $w\ge120^\circ$ these hold in either direction by $p\ge\mu_0>55^\circ$, $r\ge s_0>45^\circ$. Otherwise $45^\circ<w<120^\circ$. To prove each inequality assume $p+r\le K$ with $K=212^\circ-w$ or $K=227.5^\circ-\tfrac65 w$. Thus $p\le A=K-s_0$.

For this lemma only, **change units to $h$**. Put
$$
 t=1/h,\quad D=f/h=1+2t,\quad L=k/h=1-2t,\quad j=1-t.
$$
Place $G=(0,0)$ and $J=(q,0)$ with $B$ below. As in the side estimate,
$$
 q=2D\sin(w/2)>1,\quad F=(\cos\theta,\sin\theta),\quad
 \theta=p-\pi/2+w/2,\qquad 1\le m=FJ.
$$
Again $\theta>0$: if not, $\theta>-22.5^\circ$ and $q\le2D\cos\mu_0=D+3t^2<2\cos(22.5^\circ)$, whereas $q\ge2\cos\theta$. With $\Theta=A-\pi/2+w/2$ the checker confirms $\theta\le\Theta<\pi/2$ on the remaining boxes. Hence
$$
 m\le M=\sqrt{1+q^2-2q\cos\Theta}.
$$

### The interior of BGFJ

This quadrilateral is convex, since $B,F$ lie on opposite sides of $GJ$ with both projections interior. A fifth-level center inside would have distances at least $1,j,L,j$ to $B,G,F,J$, respectively. At least one distance to $G,J$ is also at least $q/2$. Thus one of those minima may be increased to $\ell=\max(j,\min(1,q/2))$.

An edge of length at most $c$ with minimum distances $u,v$ to its endpoints subtends an angle at most
$$
 T(u,v,c)=\arccos\frac{u^2+v^2-c^2}{2uv}
$$
in these applications. Shorten both distances proportionally until one reaches its minimum, increasing the angle. Shorten the other to its minimum; the fixed minimum is no greater than the actual edge length, so this cannot decrease the angle. Finally increase the edge to its upper bound. The checker verifies $M<L+j$ and
$$
\begin{aligned}
 T(1,j,D)+T(1,\ell,D)+\max\{&
 T(L,j,1)+T(L,\ell,M),\\
 &T(L,\ell,1)+T(L,j,M)\}<2\pi .
\end{aligned}
$$
This contradicts the sum of angles about an interior point. A child segment from $F$ in an interior direction cannot exit except through $BG$ or $BJ$, which join tangent disks. Thus all three children of $F$ must be on the exterior arc.

### The three children of F

Write $\phi=\angle GFJ$. Since $0<r<\pi$, $E$ is on the other side of $GF$ from $J$. The exclusion from $FG$ reaches at least $B_{h,k}(r)$ into the exterior arc, and the exclusion from $FJ$ is at least
$$
 \nu(m)=\arccos\frac{m^2-2t+3t^2}{2mL}.
$$
The three children would therefore require
$$
 \phi+\nu(m)+B_{h,k}(r)+2s_1\le2\pi .
$$
The angle at $J$ in triangle $GFJ$ is acute, so $\phi=\pi-\theta-\arcsin(\sin\theta/m)$. A lower bound for $\phi+\nu(m)$ is
$$
 \min\bigl\{\pi-2\Theta+\mu_1,\ 
   \pi-\Theta-\arcsin(\sin\Theta/M)+\nu(M)\bigr\}.
$$
Indeed, the expression decreases with $\theta$ at fixed $m$. At $\theta=\Theta$ the sign of its derivative in $m$ is the sign of
$2(1-t)\sin\Theta-m^2-(2t-3t^2)$, by differentiating the inverse trigonometric terms, comparing the positive magnitudes and squaring. A minimum therefore occurs at $1$ or $M$.

The `corner` check verifies that this lower bound, $B_{h,k}(r)$ and $2s_1$ sum to more than $2\pi$. In the finer checks on $p\in[c,C]$ it uses $C$ in place of $A$ for $\Theta$ and $r\le K-c$. This proves (4).

## Proof of (2) when U and V coincide

Return to the original notation. Let $G=U=V$. The kite $PSGH$ has angles $2x=\angle SGH$, $2z=y$ and $\alpha=\beta=\pi-x-z$. As in [the first sharing proof](fork_complete.md),
$$
 \sin z=(f/d)\sin x,\qquad \cos x\ge(f-3)/(2f)\ge41/132.
$$
In particular $x<72^\circ$ and $z\ge2x/3$: the function $\arcsin((f/d)\sin x)$ is concave on $[0,72^\circ]$, vanishes at zero and $(f/d)\sin72^\circ\ge(99/124)\sin72^\circ>\sin48^\circ$.

The three children of $G$ lie outside the kite. The turns from $GS$ and $GH$ to the middle child along the exterior arc sum to $2\pi-2x$. Apply the second inequality of (4) from $GS$ with sibling $T$ at gap $\delta$, and the first from $GH$ with sibling $Z$ at gap $\epsilon$. These are the directions into the exterior arc by the ordering at $S,H$. This gives
$$
 \tfrac65\delta+\epsilon>2x+79.5^\circ.
$$
But (1) and the assumed failure of (2) give
$$
 \delta\le\pi-2b-s-\mu+x+z,\qquad \epsilon\le x+z-\tfrac54\rho.
$$
Using $\rho=2z-a-b$ and (3),
$$
 \tfrac65\delta+\epsilon-2x
 \le\tfrac65(\pi-s-\mu)+\tfrac54a-\tfrac{23}{20}b
       +\tfrac15x-\tfrac3{10}z<79.5^\circ.
$$
This is the desired contradiction.

## Proof of (2) when U and V are distinct

Use units of $f$ again and write
$$
 t=1/f,\quad D=1+2t,\quad L=1-2t,\quad K=1-4t .
$$
For this local argument reflect the picture and interchange the roles of the two ends of $SH$ if necessary, so $\theta\le\psi$. The letters $S,H$ now mean the left and right ends and $U,V$ the corresponding children. Carry along the appropriate companion gap $\delta$ at the left end (originally $\delta$ or $\epsilon$).

Adding the bounds for $\alpha+\delta$ and $\beta+\epsilon$ before this interchange, and dropping the companion gap on the right, which is at least $s$, gives by (3)
$$
 \theta+\psi+\delta \le 210.5^\circ-y/4.
$$
The smaller of the two angles also satisfies
$$
 \theta+\tfrac34 y\le150.5^\circ,
$$
since the original $\alpha$ was at most $2\pi-2b-2s-\mu$ and $y<a+b+24^\circ$. Both angles are at least $\mu-\pi/2+y/2$ and $\arccos(\min(1,q/2))$, with $q=2D\sin(y/2)$.

Order the three children of $U$ clockwise from $US$ with angles $\omega_0,\omega_1,\omega_2=\pi+w$. Let $F$ be the last one. The companion at gap $\delta$ and the first inequality of (4) give
$$
 \omega_1-\pi\ge M_0=\max(32^\circ-\delta,B_{f,h}(\delta)+s_0-\pi),
 \qquad M_0+s_0\le w\le\pi-\mu_0.
$$
The positions in this orientation, with $e(\gamma)=(\cos\gamma,\sin\gamma)$, are
$$
\begin{aligned}
 S&=(0,0), & H&=(q,0), & P&=(q/2,-D\cos(y/2)),\\
 U&=e(\theta), & V&=H-e(-\psi), & F&=U+L e(\theta-w).
\end{aligned}
$$
We must have $UV\ge1-t$. The required minimum distances to the four obstacles are

| Center | $V$ | $H$ | $P$ | $S$ |
|---|---:|---:|---:|---:|
| $F$ | $L$ | $1-t$ | $1$ | $1-t$ |
| A child of $F$ | $1-3t$ | $L$ | $1-t$ | $L$ |

The gap to the preceding sibling of $F$ at $U$ is at most $w-M_0$. Thus the three children of $F$, at distance $K$ from $F$, must lie at clockwise angles from $FU$ in
$$
 [\,B_{h,k}(w-M_0),\,2\pi-\mu_1\,]
$$
with consecutive gaps at least $s_1$. Here we use only the parent exclusion if the gap bound reaches $\pi$.

The `fan` check rules this out. It covers the five variables $(t,y,\theta,\psi,w)$ in
$$
 [0,25/198]\times[45^\circ,145^\circ]\times[0,\pi]^2
   \times[-90^\circ,135^\circ].
$$
This contains the stated ranges since $M_0\ge\mu_0+s_0-\pi$. Each box is narrowed by the angle bounds and tested for impossible distances. For surviving boxes the checker uses only **certainly forbidden open arcs** for the three children of $F$:

1. Enclose the displacement from $F$ to each obstacle in a rectangle. Replace it by its rounded midpoint $c$ and decrease the required minimum distance by an upper bound on the displacement error. A collision with this smaller obstacle is a collision throughout the box.
2. With the new radius $m>0$ and step $K$, the forbidden half-angle about $c$ has cosine $(|c|^2+K^2-m^2)/(2K|c|)$, clipped to $[-1,1]$. The maximum cosine on a step interval occurs at an endpoint: the only possible interior stationary point is a minimum. Retain the common open arc after allowing for the bearing uncertainty of $c$ relative to $FU$.
3. Starting at the earliest permitted angle, advance to the end of any open arc containing it. After each placement add the minimum required gap. This greedily gives a lower bound for each of the three angles by induction. If even the third earliest placement exceeds the upper endpoint, the box is impossible.

Any unresolved box is split and both closed halves checked. All boxes are excluded. This completes the proof of (2) and the theorem.

## Reproducing the checks

Run `python3 -I -S -B verify_two_shares.py` with Python 3.8 or later. The program checks the numerical inequalities and box exclusions, not the geometric deductions. It uses only integer arithmetic. Angles are enclosed in units of $\pi/2^{17}$, trigonometric values and normalized lengths in units of $10^{-22}$. A first-quadrant sine table is enclosed using half-angle identities and then angle addition. Binary search gives outward-rounded inverse functions.

The side and corner checks subdivide $(1/f,b)$ and $(1/h,w)$, respectively, including the limit of zero inverse distance. Angular spacing and parent exclusion bounds decrease with the inverse distance; $d/(d+2)$ also decreases with $1/f$. In the corner calculation, the triangle caps use the smallest applicable minimum distances and largest edge bounds in a box. For fixed $M\ge1$ the cosine defining $\nu(M)$ increases with $t$, since its derivative has the sign of $M^2-1+3t-3t^2$. No floating-point estimates are required.

```text
Side budgets: 1457
Corner, slope 1: 102
Corner, slope 6/5: 218
Nonshared fan: 57085
PASS: two-share obstruction for R >= 323/50.
```
