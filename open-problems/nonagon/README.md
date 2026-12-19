# 1,144 points force a convex nonagon

For points in the real plane with no three collinear, this certificate
tightens the earlier computer-assisted result to 129 ≤ ES(9) ≤ 1,144.
No emptiness is required. This is not a proof of the conjectured equality
ES(9)=129. The numerical certificate below is exact and independently
replayable; the geometric reduction is taken from
[Schroeder, Theorem 3.2 and Proposition 7.4](https://michaelschroeder.ai/research/ErdosSzekeres/erdos_szekeres_upper_bounds_v1.pdf).
This research note has not been peer reviewed.

## Replay

From the extracted folder, run `python3 -B replay.py`. It only needs standard
Python, no solver. The previous proof's explanations are included for context;
the new checker does not use a solver or trust a solver's infeasibility claim.

## New certificate

Schroeder's reduction gives ES(9) ≤ C9 + D9 + 2. Retain the verified
balanced-state bound C9 ≤ 687. There are 582 allowed residual states for
D9. Let its omission vector x have one binary variable per state. In
a hereditary convex support of size k, at least k−8 states must be omitted.
In a compressed four-cap support of size k, at least k−29 must be omitted
by [Baek's restricted theorem](https://arxiv.org/abs/2206.04260). See
PREVIOUS-README.md and PREVIOUS-FOLLOW-UP.md for the exact definitions and
why these support tests suffice. The catalogue checker uses the original
rank conditions only, without any extra assumptions on terminal rank
values. It independently checks 9,484 cyclic and 400 compression rows.

Assume that at most 126 states are omitted. Write all premises as integer
inequalities Bx≤d, including the total budget. For each of 265 new rows,
the certificate gives positive integer combinations a x≤r of currently
verified rows and proposes an integer vector c and positive scale L.
Since 0≤x_i≤1,

    L c x = (L c + a)x − ax
          ≥ Σ_i min(0, L c_i + a_i) − r.

The replay checks that this lower bound exceeds L(k−1). Because c x is
integer, c x≥k follows and can be added to the verified row list. A final
integer combination a x≤r has Σ_i min(0,a_i)>r, a contradiction.
Hence at least 127 states are omitted, so D9≤455. Together,
687+455+2=1,144.

[Download the replay archive](ES9-proof-1144.zip) and extract it first.
