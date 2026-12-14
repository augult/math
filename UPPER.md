# A universal upper bound

**Claim.** Every finite packing with this rule has largest radius **strictly below 11.35**. This bound allows arbitrary arrangements, shared children and extra contacts. It is much larger than the constructed radius. The sharp global value remains open here.

The argument below reduces the bound to a small table of rational calculations. Run `python3 verify_upper.py` to reproduce them. No numerical optimization is used.

## 1. Draw the contact graph

Suppose a circle of radius $R \ge 227/20$ occurs. Start there, choose three of its required children, then three of each child's children, and continue for each distinct circle reached. A child of a circle of radius $r>1$ has radius $r-1$ and touches it externally. Count each shared child only once. Keep only the selected edges. At level $i$ the radius is $R-i$.

The straight segments between the centers of touching disks form a plane drawing. Apart from the tangency, each segment runs inside one of the two disks. The graph through level $i$ is connected, simple and bipartite, with the two colors given by level parity. For $i\ge1$ it has at least three edges. Each face has an even boundary walk length $m\ge4$, counting a bridge twice.

Write $n_i$ for the number of vertices at level $i$. We have $n_0=1$, $n_1=3$ and **$n_2\ge7$**. To see the last inequality, set $L=2R-1$. Level-one centers lie on a circle of radius $L$ about the root. Their angular separation is at least $\alpha=2\arcsin((R-1)/L)$. For two such centers a minor angle $\theta$ apart, a shared child's center lies on the perpendicular bisector, at distance $2R-3$ from each parent and at least $2R-2$ from the root.

The nearer intersection cannot work. Its signed coordinate along the bisector is $L\cos(\theta/2)-h$ with $0\le h\le 2R-3$, and $L\cos(\theta/2)\le\sqrt{L^2-(R-1)^2}<2R-2$ for the radii considered. For the other intersection, the cosine law at the root gives

$$
\cos(\theta/2)\ge\frac{(2R-2)^2+L^2-(2R-3)^2}{2(2R-2)L}
=\frac{R+1}{2R-1}.
$$

Here the cosine expression increases with the root-to-child distance for distances at least $2R-2$. The right side exceeds both $1/2$ and $\cos\alpha$. Thus $\theta<120^\circ$ and $\theta<2\alpha$. The minor arc cannot contain the third parent, and at most two of the three consecutive gaps can be below $120^\circ$. Each pair shares at most one child, so nine incidences give at least seven children.

## 2. How much branching fits in a face?

For each face define $d=m/2-2$. Let $e$ count the selected edges from level $i$ to level $i+1$ drawn in that face. Each level-$i$ vertex on its boundary has at most three such edges. At most half the boundary positions are at level $i$, so $e\le3d+6$.

If the graph through level $i-1$ has $v$ vertices and level $i$ adds $n$, there are $3v$ edges through level $i$. Euler's formula gives

$$
D=\sum_{\text{faces}}d=2n-v-4\ge0.
$$

In a particular face, adding $p$ vertices and $e$ edges increases its number of faces by $e-p$. The new boundary lengths sum to $m+2e$. The sum of the new $d$ values in that face is therefore $d'=d+2p-e$. All later descendants of these $p$ vertices stay in the same original face. Neither their disks nor their connecting segments can cross its boundary. In particular a bounded face produces only bounded faces.

We prove bounds of the form $e\le(3+\alpha_t)d$ for **bounded** faces, where $t=227/20-i$ is a lower bound for the actual level radius $s=R-i$. The same coefficients apply for all $R\ge227/20$.

### A quadrilateral cannot contain a child when $s\ge2.35$

A bounded face of length four has a simple four-cycle as boundary. If a level-$i$ vertex is present, its neighbors have radius $s+1$ and the opposite radius is $s$ or $s+2$. Suppose a disk of radius $s-1$ lies inside. Consider the four angles at its center subtended by the sides. Their sum is at least $2\pi$ by the winding number around that point.

An angle from an edge of length $c$ is largest when the distances to its endpoints equal their lower bounds set by nonoverlap. Indeed, shrink the two distances proportionally until one reaches its bound, increasing the angle. The fixed bound is less than $c$, so the cosine law then makes the angle decrease with the other distance. Decreasing the other distance to its bound is possible since the two bounds and $c$ form a triangle.

Put $z=2s+1\ge5.7$. For an edge joining radii $s,s+1$ the maximum angle has cosine $B$. For radii $s+2,s+1$ it has cosine $A$, where

$$
B=\frac{(z-2)^2+(z-1)^2-z^2}{2(z-2)(z-1)},\qquad
A=\frac{z^2+(z-1)^2-(z+2)^2}{2z(z-1)}.
$$

We have $B>0$ and $A+B=(z^3-7z^2+7z+3)/(z(z-1)(z-2))>0$ for $z\ge5.7$ (the numerator is positive and increasing there). Thus four angles of the first type, or two of each, sum to less than $2\pi$. This excludes $e>0$ when $d=0$.

### Bound the extra edges in longer faces

Only $a=e-3d>0$ needs analysis. It is an integer from 1 to 6. At least $d+\lceil a/3\rceil$ positions on the boundary have level $i$. The positions alternate parity. If $a\ge4$, all $d+2$ positions of the appropriate parity have level $i$, with level $i-1$ between them. If $a\le3$, one of these positions may instead have level $i-2$, adding at most 4 to the perimeter. Consequently

$$
P\le(2d+4)(2s+1)+4\,\mathbf{1}_{a\le3}.
$$

The area of a bounded face is at most $P^2/(4\pi)$ by the isoperimetric inequality. The boundary disks already occupy at least $(d+1)\pi s^2$ inside it. Indeed the angles inside the face sum to $(m-2)\pi$, and the sector of radius $s$ at each occurrence lies inside the incident disk. No nonincident edge can enter its interior. With bridges, use the boundary walk, taking $2\pi$ at a leaf. Equivalently, attaching a slit along one bridge adds two edge occurrences and $2\pi$ to the angle sum. Repeated occurrences at a vertex have disjoint sector interiors.

To bound the area of later disks inside, start with $y=e-d=2d+a$. At each subsequent level $j=1,\ldots,\lceil t\rceil-1$ let $p$ be its population inside the original face. Interpret $e,d$ now as totals over all current subfaces. Then $d'=2p-y\ge0$ and, when another step is needed, $e'=3p$, so $y'=y+p$. If the next level has an established coefficient $\alpha_{t-j}$, then $3p\le(3+\alpha_{t-j})(2p-y)$. Hence the following iteration gives a lower bound.

- With a coefficient $b=\alpha_{t-j}$ use $p=\lceil(3+b)y/(3+2b)\rceil$.
- Otherwise use $p=\lceil y/2\rceil$.
- Add $p(t-j)^2$ to the area sum $S$, starting at zero, and replace $y$ with $y+p$.

Each update is increasing in $y$, so using lower bounds at all steps is valid. The area test at $s=t$ is necessary even for $s>t$. After division by $s^2$, the perimeter bound squared decreases and every term $p(1-j/s)^2$ increases. We ignore additional generations. Using $3.14<\pi$, the necessary test is

$$
\big((2d+4)(2t+1)+4\,\mathbf{1}_{a\le3}\big)^2
\ge4(3.14)^2\big((d+1)t^2+S\big).
$$

For each $a$, test positive integers $d$ in order. If the first to pass is $d_a$, then $a/d\le a/d_a$. Taking the largest such fraction gives $\alpha_t$. The rows are computed from top to bottom so every coefficient used was already proved at a smaller radius.

| $t$ | First possible $d$ for $a=1,2,3,4,5,6$ | $\alpha_t$ |
|---:|:---|---:|
| 2.35 | 1, 1, 1, 1, 1, 1 | 6 |
| 3.35 | 1, 1, 1, 2, 2, 2 | 3 |
| 4.35 | 1, 2, 3, 4, 4, 4 | 3/2 |
| 5.35 | 5, 5, 6, 6, 7, 7 | 6/7 |
| 6.35 | 9, 10, 10, 11, 12, 12 | 1/2 |
| 7.35 | 17, 17, 18, 18, 19, 19 | 6/19 |
| 8.35 | 29, 29, 30, 31, 31, 32 | 3/16 |

## 3. Count disks through level ten

Let the outer boundary walk have $h$ edges, length $P$ and $d_0=h/2-2$. We have $0\le d_0\le D$. For levels 3 through 9, summing the bounded-face inequalities and subtracting from the total of $3n$ outgoing edges gives a lower bound on the number $e_0$ in the exterior.

$$
e_0-3d_0\ge 3n-3D-\alpha_t(D-d_0)
=3(v+4-n)-\alpha_t(D-d_0)=g.
$$

Reject $g>6$, since $e_0\le 3d_0+6$. Among the $h/2$ boundary positions of the same parity as level $i$, at most $q=\min(h/2,\lfloor(6-g)/3\rfloor)$ can be at earlier levels. Each position at level $i$ has two incident boundary edges of length $2(R-i)+1$. Each of the other positions contributes at most $4\lfloor i/2\rfloor$ more to their combined length, since its level can drop by at most $2\lfloor i/2\rfloor$ and each edge has length at most $2R-1$. Thus

$$
P\le U(R)=\min\{h(2R-1),\ h(2(R-i)+1)+4\lfloor i/2\rfloor q\}.
$$

At level ten simply use $U(R)=h(2R-1)$ without the test on $g$.

The convex hull of all centers through level $i$ has perimeter at most the length of the enclosing walk. Expanding the hull by distance $R$ covers all disks through that level. Its new perimeter is at most $U(R)+2\pi R$, by summing parallel sides and circular arcs. Isoperimetry gives a necessary inequality

$$
\sum_{j=0}^i n_j(R-j)^2\le \left(R+\frac{U(R)}{2\cdot3.14}\right)^2.
$$

For each level, insert the prior lower bounds for the earlier counts. This weakens the test since a smaller $v$ gives a larger $D$, a smaller $g$ and hence a weakly larger perimeter allowance. The left side of the area inequality also decreases.

Try $n$ in increasing order from $\lceil(v+4)/2\rceil$. For each trial, try every integer $d_0$ from zero through $D$. Both terms in the minimum for $U$ have the same slope $2h$, so the area comparison is quadratic in $x=R-11.35\ge0$. Reject a trial boundary if the left side minus the right has positive constant term and nonnegative linear and quadratic coefficients. The first $n$ with any surviving boundary gives a lower bound.

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 1 | 3 | 7 | 13 | 25 | 47 | 84 | 144 | 230 | 349 | 461 |

## 4. The three first branches cannot hold that area

Set $H=21R-110$ and $L=2R-1$. Summing the parent-child distances and adding the final disk radius shows every disk through level ten lies within distance $H$ of the root. More precisely, every nonroot disk lies inside one of three disks of radius $H-L$ centered on level one. The root disk also fits inside them since $H-2L\ge R$.

For a unit direction $u$, let $c(u)$ be the largest dot product of $u$ with the three unit directions from the root to level one. Projection onto $u$ bounds the radial extent of the union on that ray by $H-L(1-c(u))$. If the three successive angular gaps are $g_j$, integrating the nearest-direction cosine over each gap gives mean $\bar c=\sum_j\sin(g_j/2)/\pi$. By concavity of sine on $[0,\pi]$, this is at most $3\sqrt3/(2\pi)<29/35$.

Using $0\le1-c\le2$, square the radial bound and integrate in polar coordinates. The area divided by $\pi$ is at most

$$
H^2-2L(H-L)(1-\bar c)\le H^2-12L(H-L)/35.
$$

Subtract this last expression from the sum of squared radii using the table. With $x=R-11.35\ge0$, the difference is

$$
\frac{23687}{2000}+\frac{979507}{350}x+\frac{32761}{35}x^2>0.
$$

The disjoint disks would occupy more area than the region containing them. This contradiction proves the bound.
