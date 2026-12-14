# A locally maximal packing of 484 circles

The largest radius $R_*$ lies strictly between **6.321617793114066282** and **6.321617793114066283**. The packing has 534 required tangencies and 51 additional tangencies between circles whose radii do not differ by one.

This is a computer-assisted existence and local optimality proof. [verify_local.py](verify_local.py) includes the data and all the checks. Run `python3 verify_local.py` with Python 3.8 or later. The numbers in the certificate define a small box containing the exact solution, so treating the decimal centers as exact would change the problem.

## What is proved

Fix translation and rotation by putting the largest center at the origin and the first child on the positive horizontal axis. We establish two statements.

1. An exact packing exists in which every radius above 1 has exactly three externally tangent circles of radius one smaller.
2. Within the specified coordinate box for an 88-circle subset, preserving the indicated required contacts and level radii, no packing has a larger radius. The proof allows the three sectors to move independently. Circles outside this subset need no position restrictions for this conditional statement.

This implies local maximality for the full packing with its fixed number of circles. Indeed all other potential required contacts have either a strictly positive gap or a radius difference strictly separated from one. There are finitely many pairs, and no radius equals one. In sufficiently small perturbations, no new required contact can appear, so every existing required contact must persist. Every disk is reachable from the root by those contacts, fixing its radius to $R$ minus its level. This argument does not assert that every configuration in the full coordinate box automatically preserves the contacts.

Other contact patterns or more distant configurations might do better. See [the general upper bound](UPPER.md) for a separate result.

## Why the circle count changed

The [508-circle construction](verify_6321617.py) has six narrow gaps that close at the limit between circles whose radii differ by one. In each sector, circle 12 then touches circles 29 and 30. Keeping all its earlier children would give it five. We retain child 26 and omit 27 and 28 along with their six children. This removes eight circles per sector. The other new contacts at the limit do not count toward the rule.

## 1. Set up a square system

The root is label 0. A pair $(s,a)$ specifies a sector and a label. Levels 1 through 6 begin at labels 1, 2, 5, 12, 26 and 62 respectively. The physical radius of label $a$ is $R-\ell(a)$, where $\ell$ is its level.

The table `CENTER` gives 87 centers in addition to the root, in units of $10^{-26}$. The first child has its vertical coordinate fixed to zero. The remaining 173 coordinates and $R$ make a vector $x$ of dimension 174. Write $c$ for the tabulated values, including `R0` for the last component.

Each of the 58 rows in `CONTACTS` is used in each sector. A row $(a,b,k,f)$ joins label $a$ in sector $s$ to label $b$ in sector $s+k$ modulo 3. The root is common to all sectors. The flag $f=1$ marks an edge that must remain tangent in the upper-bound argument. Edges with $f=0$ may open up in that argument, even if a particular packing requires some of them.

For each of the 174 edges define

$$
F_{ab}(x)=\tfrac12\left(\|p_a-p_b\|_2^2-(2R-\ell(a)-\ell(b))^2\right).
$$

We seek a zero of $F$. Nonoverlap gives $F_{ab}\ge0$. Use the maximum absolute coordinate norm and its induced maximum row-sum matrix norm throughout.

## 2. Certify the exact root

Let $J$ be the Jacobian of $F$. The script uses floating-point elimination to propose a matrix $W$ with denominator $10^{18}$. All the following tests then use integer arithmetic on that rational matrix. Reproducing any particular floating-point result is unnecessary.

$$
\|I-WJ(c)\|_\infty < 10^{-10},\quad
\|W\|_\infty < 36,\quad
\|WF(c)\|_\infty < 10^{-21}.
$$

The first inequality makes $WJ(c)$ invertible, hence $W$ is invertible. Within distance $h$ of $c$, a Jacobian row changes by at most $12h$ in absolute row sum. Each of four coordinate entries changes by at most $2h$ and the radius derivative changes by at most $4h$.

On the closed box of radius $10^{-20}$ around $c$, the map $x\mapsto x-WF(x)$ therefore has Lipschitz constant below $10^{-10}+36\cdot12\cdot10^{-20}<10^{-9}$. Its displacement at the center is less than $10^{-21}$, so it maps the box into itself. The contraction mapping theorem gives a unique fixed point $x_*$ there, and $F(x_*)=0$. The radius bracket follows directly from the endpoints of that box.

## 3. Why the radius cannot increase nearby

Let $x$ be any candidate in the larger box $\|x-c\|_\infty\le10^{-5}$ with $s=F(x)\ge0$ and $s_j=0$ on rows flagged 1. Write $\delta=x-x_*$. Since $F$ is quadratic,

$$
s=J((x+x_*)/2)\delta,\qquad
\delta=Ws+E\delta,\qquad E=I-WJ((x+x_*)/2).
$$

Let $w$ be the last row of $W$. The script checks $\|w\|_1<0.52$ and, for every unflagged column $j$,

$$
\max_i |W_{ij}| < -13000\,w_j.
$$

In particular each such $w_j$ is negative. The Jacobian estimate gives $\|E\|_\infty<0.005$ and the last row has absolute sum below $10^{-10}+0.52\cdot12\cdot10^{-5}<0.000063$.

Put $b=-ws\ge0$. By nonnegativity of the slack, $\|Ws\|_\infty\le13000 b$, hence $\|\delta\|_\infty\le13000 b/0.995$. Taking the last component gives

$$
R-R_*\le -b+0.000063\,(13000/0.995)b\le0.
$$

For $b>0$ this is strict. If $b=0$, the displacement bound forces $\delta=0$. The core is thus unique at the local maximum. Positions of other circles need not be unique.

## 4. Complete and check the packing

The dictionary `RULES` constructs the remaining circles in order, repeating each rule in all three sectors. Let $d$ be the sum of parent and child radii.

- A triple $(a,x,y)$ adds $d$ times the unit vector along $(x,y)$, rotated by the sector angle, to center $a$.
- A quadruple $(a,b,k,\sigma)$ uses equal-radius parent centers $u,v$ with sector offset $k$ for the second parent. For $w=v-u$ and $J_0(x,y)=(-y,x)$, place the new center at

$$
(u+v)/2+\sigma J_0(w)\sqrt{d^2/\|w\|_2^2-1/4}.
$$

Perpendicularity gives distance $d$ from each parent. These formulas and the proven root establish exact contacts. The interval check for designated contacts is only a consistency check.

The remaining calculations enclose coordinates using integer intervals on a grid of step $10^{-26}$. Multiplication and division round the endpoint extrema outwards. Square roots use integer square roots and increase the upper endpoint by one grid step. The script checks all divisors and radicands. For every other pair it requires the lower bound on squared distance to exceed the upper bound on the squared sum of radii.

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Circles | 1 | 3 | 9 | 21 | 42 | 102 | 306 |

There are 585 exact contacts and 116,301 strictly separated pairs. This accounts for all 116,886 pairs. The script counts the contacts going down one level for each circle separately.
