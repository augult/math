#!/usr/bin/env python3
"""A 460-disk construction and a local optimality certificate for Math Magic #29.

Run: python3 verify_6403242.py  (Python 3.8+, standard library only).
The radius is the unique zero in a certified small box, not the rounded
decimal printed below. No numerical packages or floating-point tests.
The result is a lower bound, NOT a global maximum and NOT a 6.5 packing.

Mathematical argument
---------------------
Let W rotate by 120 degrees. Label 0 is the unique root. Each nonzero
label i denotes three disks, at W^s p_i for s = 0,1,2. A label of depth
l has radius R-l. Take p_0=(0,0), p_1=(2R-1,0). For each row (i,j,k)
of LINKS set

 F_ijk = ( |p_i - W^k p_j|^2 - (2R-l_i-l_j)^2 ) / 2.

There are 99 equations and 99 scalar unknowns: the coordinates of the
other 49 core labels, then R. The table gives a box center x0; the
table is data to be checked, not assumed accurate. For a rational matrix
B generated below, integer interval arithmetic verifies on the box X:

  ||I - B DF(X)||_infinity < 10^-25,
  ||B F(x0)||_infinity < half the box radius.

Thus x -> x-B F(x) is a contraction from the closed box to itself.
B is nonsingular, so the unique fixed point is a true simultaneous zero.
Every core contact therefore holds exactly. Complete the packing using
EXTRA. A one-parent rule normalizes an integer direction. A two-parent
rule is the exact intersection of equal-radius loci about the two
parents. All other pairs are checked to have a strictly positive gap.
All tangencies with radius difference exactly one are counted, including
those arising from the defining equations.

Why no sufficiently small perturbation improves R
--------------------------------------------------
All labels descend from the root over the required contacts. In a
nearby valid packing of the same disks, the root must still have its
same three children: no other pair can newly become tangent with radius
difference one, by continuity and finiteness. Repeat down every level.
Thus the radii must still be R-l, and the designated contacts must hold.

Allow completely asymmetric motions of all three copies of the core.
Translate the root to zero. Write the center of copy s in its fixed
local frame W^(-s). Rotate the whole configuration so the three local
y-coordinates of label 1 sum to zero. This gauge is possible near the
given solution. The root contacts determine the three corresponding
x-coordinates by positive square roots. At the solution their derivatives
are 2 dR. There are now 297 scalar variables and 297 core contact rows.

Under cyclic shifts the differential splits into two parts. Its mean
part is DF above. The deviations sum to zero. For these use two sets
of 99 variables (the 49 coordinate pairs and the local y of label 1).
The third set is minus their sum, and dR=0 in this part. The first two
sets of contact rows suffice, as the third is minus their sum. The
198 by 198 block is also certified nonsingular below. By the inverse
function theorem the 297 contact values are local coordinates.

The R-row of DF^(-1) is strictly negative in every column for a contact
that is not a required parent-child equality. Indeed, the inverse error
is bounded by ||I-B DF|| ||B|| / (1 - ||I-B DF||). In the full map each
of these derivatives is divided by three: dR depends only on the mean
of the three sets of contact values. Every such contact may only open,
giving a nonnegative coordinate; required contacts are fixed at zero.
By continuity the negative derivatives persist in a neighborhood. On
the segment from zero to any sufficiently close feasible contact vector,
R cannot increase, and decreases strictly if any core contact opens.
This proves local maximality even without threefold symmetry. The
additional disks may have freedom at fixed R. Other, distant arrangements
are not excluded.
"""
from collections import Counter
from itertools import combinations
from math import isqrt


# All interval endpoints (a,b) represent [a/Q,b/Q]. DIVISOR is used
# only for the input table. BOX is the half-width, in units of 1/Q.
Q = 10**72
DIVISOR = 10**52
BOX = Q // 10**44
GAP = Q // 10000

R0 = 64032421846800390898975906174170124109062561763681756

# Label: depth, scaled x, scaled y for the representative center.
CORE = {
    2: (2, 177486048798987603841491789318281214536685746310052454, -78011755219799433118478491194354701033448180514834883),
    3: (2, 216051707689168298753651033712995972711204328247506935, 3909993985226479979171048915699118232756135464341689),
    4: (2, 170592211809503040407060563465855561246232269425761002, 82810561931838427967714241651900501197421237275284714),
    5: (3, 99887163330064081515026319390821391919754786890516337, -86528373967119966255040120616359599516626895545522218),
    6: (3, 189152287226354624729460334661870029850212892036726675, -155199958346068325502877878728889436384999876197446066),
    7: (3, 254308212815584968046959461806246631625776601889177689, -64138221541845035246905191923964717911023920713446486),
    8: (3, 293850524256261591977186244193380471907677773736506360, -2529257653441780847678253101797964534413753351310959),
    9: (3, 248267105828641091624403859832635707660845043473301672, 75017574056703913629587525170773882107558989888850949),
    10: (3, 198614774691593368427491044547107220661539909527830588, 155672457257348696781096007800572195958698581508352664),
    11: (3, 130789553729793886687715577705868990379609616994430583, 149966114425255421493550086353460813820643742127977276),
    12: (4, 42596608982668286938121249205449347237223239660890386, -77077529786287266546621147894902864658938996036841370),
    13: (4, 135885560845339550185968116865851595088269616890202308, -132087582141697577585457701088578316326551679357788035),
    16: (4, 252877251210484811350695506794558158070097312200458179, -122185430105625427113346803588534538765685043025366474),
    17: (4, 297108956251143611569155219240131840459922872702841901, -103376244358059592380683977697769563939598292722413895),
    18: (4, 312012836119916367336602367510312380793369189151204804, -57680472517029649788545272989420566890376908135565329),
    19: (4, 351907512062468894597919951985289521181921339704373365, -1574145077780118046805948735501243301570672425777902),
    20: (4, 302718660498250150395419901716840902212422964554371354, 54854383157819223777822516639987606450559045538463677),
    21: (4, 297511856320083700634796440160154319752560569596786163, 105782499250792284742429668122992397561018516637575998),
    22: (4, 252052770854682755234818474329526413142345116316130179, 132958878956342612144737506340199932656144598932482352),
    23: (4, 226365646438789840533276142513487951885585097800718283, 206676527589361838026215552381189594429618575899341903),
    24: (4, 160757980403042357084365509781421026729851696378246800, 199699598878814676383704323881948683033883471268500185),
    25: (4, 113013890516930534665099266054272859168175298929059831, 205243160931966930257572609420393508397329308931557328),
    26: (4, 81961658071363268810786417788465311379696226803342480, 118543786714983814402572552469535318261341006026637006),
    27: (5, 4541371253461773176206820988252208186972616162926347, -77932636090694075762178014113035819661529794708415813),
    30: (5, 98574292005538843682939487720276840722094033683601875, -139624261979820996876026586548139344275948615187877751),
    31: (5, 113880804060577001750751097192486420713446593237571900, -163147572551575456367006469085968247530311726691236254),
    32: (5, 143243602846398464880635794051630258886741039733387219, -169434490224280694296190154125924601456490547671435388),
    38: (5, 237188225323292658579825402535220014290465447355285513, -156866646810482736550375887977712453436137046268031244),
    39: (5, 265221708507988658581798967239533181589048565448664063, -158193022352932983254385248010908154098148536377275603),
    40: (5, 286544780152376126282221679208873055111503334997690282, -139945774144105365431172338008740680110134599910133359),
    42: (5, 332624990890395729018462217420706319390885120391934285, -89681588140333536433620937975728660169603996951280346),
    43: (5, 348955022729179715813523905694345134850753080493409842, -66856919211945005350543234551552885314581457651107194),
    44: (5, 345203388005176935954031240360414929359041049536581483, -39043960209999524495000154275445761697421170428215049),
    46: (5, 332535718044886707048921971088046423777528770742568829, 31192696728512812781651091420951770530311461506797661),
    47: (5, 340648332931713295899262706443994027388810341989262862, 58059422082457293555888828057242096334470275589883997),
    48: (5, 328142486797244089797536568835800701555120714969351519, 83183897480109384396504355729478614384182226878234738),
    50: (5, 288812747894853795491783076925437192384752611127926551, 142839992933235965198999204821703074105509234857029934),
    51: (5, 272049287356151017134381151429806947479390858118497547, 165348254578987249844975284118160966457570877098219345),
    52: (5, 244415777866446081262865561447963174175649956358125802, 170249744641063355640491571461878503794295915265741205),
    55: (5, 191553536072986754769122247129026907046520892773800901, 222072932926238512856947820798637478303644885865561676),
    56: (5, 167849489204319195851492350526128117581791412764948375, 237098032379961116006705705787142981176955828473467532),
    57: (5, 140290518514260954663834837768459561437375070859587194, 231793450770563975033317987256261749945333595149465179),
    59: (6, 260219462284881709738261863785204033711904900973644860, 179000866653509694979615315802860255539748853452101805),
    60: (6, 254836304044631309561192572041753032435628791681162280, 185006140266146884026654355454683005222147866258840264),
    61: (6, 247376257494163062050213017928301827858717580226306649, 188070354564635013900168662280340499848696595596530287),
    62: (6, 314559095335955194378729965658020581937270927759950242, 29409549607561829698645520276434208638185237649285802),
    68: (6, 146001948161169647747037316096356872953076703910129850, -187287504221886471138763639300930641050902668730420606),
    69: (6, 153496239563441481691473870281926571193182839810521705, -184308024371300673059279999493550488504948052950711460),
    70: (6, 158947104272816193439665024538595068047129488315885334, -178364138628597871065263924675865287170681463599197109),
}

# (first label, second label, sector offset on second label).
LINKS = [
    (0, 12, 0), (0, 27, 0), (1, 2, 0), (1, 3, 0), (1, 4, 0),
    (2, 5, 0), (2, 6, 0), (2, 7, 0), (3, 7, 0), (3, 8, 0),
    (3, 9, 0), (4, 9, 0), (4, 10, 0), (4, 11, 0), (5, 12, 0),
    (5, 13, 0), (6, 13, 0), (6, 32, 0), (6, 38, 0), (6, 70, 0),
    (7, 16, 0), (7, 17, 0), (7, 18, 0), (8, 18, 0), (8, 19, 0),
    (8, 20, 0), (8, 62, 0), (9, 20, 0), (9, 21, 0), (9, 22, 0),
    (10, 11, 0), (10, 22, 0), (10, 23, 0), (10, 24, 0), (10, 52, 0),
    (11, 24, 0), (11, 25, 0), (11, 26, 0), (12, 27, 0), (13, 30, 0),
    (13, 31, 0), (13, 32, 0), (16, 17, 0), (16, 38, 0), (16, 39, 0),
    (16, 40, 0), (17, 18, 0), (17, 40, 0), (17, 42, 0), (18, 42, 0),
    (18, 43, 0), (18, 44, 0), (19, 44, 0), (19, 46, 0), (20, 46, 0),
    (20, 47, 0), (20, 48, 0), (20, 62, 0), (21, 48, 0), (21, 50, 0),
    (22, 50, 0), (22, 51, 0), (22, 52, 0), (23, 55, 0), (23, 61, 0),
    (24, 25, 0), (24, 55, 0), (24, 56, 0), (24, 57, 0), (25, 57, 0),
    (30, 31, 0), (32, 68, 0), (32, 69, 0), (32, 70, 0), (38, 39, 0),
    (39, 40, 0), (42, 43, 0), (43, 44, 0), (46, 47, 0), (46, 62, 0),
    (47, 48, 0), (50, 51, 0), (51, 52, 0), (51, 59, 0), (52, 59, 0),
    (52, 60, 0), (52, 61, 0), (55, 56, 0), (56, 57, 0), (59, 60, 0),
    (60, 61, 0), (68, 69, 0), (69, 70, 0), (1, 27, 1), (25, 31, 1),
    (25, 32, 1), (25, 68, 1), (26, 5, 1), (26, 30, 1),
]

# Label: (parent, sector, dx, dy) or (parent, sector, parent, sector, sign).
EXTRA = {
    14: (6, 0, -1320987385959634, -9912365627141460),
    15: (6, 0, 6745227063084046, -7382541016983148),
    28: (12, 0, 26, 2, -1),
    29: (12, 0, 6384891316986279, 7696308392357547),
    33: (14, 0, -5379258127889109, -8429921826063334),
    34: (14, 0, 2043433324239942, -9788992810774034),
    35: (14, 0, 15, 0, -1),
    36: (15, 0, 9921581200757822, -1249890585919020),
    37: (15, 0, 5276246296046723, -8494776337458995),
    41: (17, 0, 5366497852022043, -8438050770423392),
    45: (19, 0, 9558758569770904, -2937709074233066),
    49: (21, 0, 9371999407801860, 3487925902332439),
    53: (23, 0, 9876532424415876, -1566559053933754),
    54: (23, 0, 7316960547972319, 6816310463837210),
    58: (26, 0, 7466612672782212, -6652044437212372),
    63: (46, 0, 9999150416339050, -130349343790392),
    64: (46, 0, 8853075371644020, 4650059834452681),
    65: (31, 0, -9622940707908200, 2720112521952584),
    66: (31, 0, -9833689345543182, -1816192130626736),
    67: (31, 0, -5862201414943955, -8101518041122237),
    71: (57, 0, -7675489482410798, 6409903369427747),
    72: (57, 0, -9728355842547112, 2314971403879426),
    73: (57, 0, 5488281611604098, 8359351945679063),
    74: (29, 0, -69619356622252, 9999757654322602),
    75: (29, 0, -9988606841535970, -477214171227976),
    76: (29, 0, 9824665566998502, -1864389041116158),
    77: (38, 0, -3588356676656334, 9334007518804336),
    78: (38, 0, 3579458761986145, -9337423358252566),
    79: (38, 0, 7362431274257346, -6767171176484114),
    80: (27, 0, -2509557733149352, -9679985536352328),
    81: (27, 0, 2609961438823808, -9653398432047274),
    82: (27, 0, 6979761282970278, -7161210263129346),
    83: (40, 0, 325006445674890, -9994717145085686),
    84: (40, 0, 5385867621198980, -8425700562381767),
    85: (40, 0, 8734729843903046, -4868726173654612),
    86: (30, 0, -7408675172379227, -6716511906501142),
    87: (30, 0, 5440423584171886, 8390577526296169),
    88: (30, 0, -4926626384990928, 8702203885379337),
    89: (28, 0, -9078339209964168, 4193299081728747),
    90: (28, 0, -9842538433311772, -1767607758746446),
    91: (28, 0, -7132547524912437, -7009048851653517),
    92: (48, 0, 9687709889541598, -2479571958237536),
    93: (48, 0, 9253378636637080, 3791435586559333),
    94: (48, 0, 5502358915880444, 8350092595943530),
    95: (51, 0, 9999664307840468, 81937357178575),
    96: (51, 0, 8302130629777271, 5574462037373118),
    97: (58, 0, 6405872262909347, 7678854117072982),
    98: (58, 0, 817245718346898, 9966549525078560),
    99: (58, 0, 353619965683496, -9993745690173930),
    100: (33, 0, -6168495705612622, -7870810678058432),
    101: (33, 0, -448198331375416, -9989950863530424),
    102: (33, 0, 5396697657761410, -8418767985323773),
    103: (39, 0, -1687881356935212, -9856523551684466),
    104: (39, 0, 4607092861313193, -8875510991894328),
    105: (39, 0, 8773221010556629, -4799020014537104),
    106: (47, 0, 8387230042013820, -5445582817508228),
    107: (47, 0, 9898161003661742, 1423519843764023),
    108: (47, 0, 6780960503342854, 7349732964680022),
    109: (35, 0, -1551616981831391, -9878890865967314),
    110: (35, 0, 4572395528677115, -8893435732568912),
    111: (35, 0, 9036459640030238, -4282802490671800),
    112: (34, 0, -4382979899637275, -8988297235815892),
    113: (34, 0, 2184234289934355, -9758540903571342),
    114: (34, 0, 7798274152292345, -6259945706289241),
    115: (50, 0, 9490302272909596, -3151850689484984),
    116: (50, 0, 9436011481959774, 3310843897305231),
    117: (50, 0, 5779647596304536, 8160617235389195),
    118: (53, 0, 9705366885544582, -2409533900358048),
    119: (53, 0, 8896184773260287, 4567044611125649),
    120: (53, 0, 2810551193974064, 9596916274827604),
    121: (55, 0, 1927928394704036, -9812394820067828),
    122: (55, 0, 8040524949736311, 5945583111240469),
    123: (55, 0, 3053019348988620, 9522556004282732),
    124: (56, 0, 8605187538439460, 5094187612199438),
    125: (56, 0, 4068109391286338, 9135123752885228),
    126: (56, 0, -2095433229484370, 9777993637795676),
    127: (44, 0, -6830601336606571, 7303621388075132),
    128: (44, 0, 9578472359500940, -2872780405509012),
    129: (44, 0, 9093832397887096, 4159592806890960),
    130: (43, 0, 5102786690213262, -8600091161969294),
    131: (43, 0, 9713125200252936, -2378066198450192),
    132: (43, 0, 8908622546237681, 4542735335529207),
    133: (42, 0, -597232942833434, -9982149708955206),
    134: (42, 0, 6556859818595466, -7550337033489846),
    135: (42, 0, 9868103102062106, -1618808564059460),
    136: (36, 0, 2705300306362120, -9627115365071566),
    137: (36, 0, 8785315504386463, -4776843255580703),
    138: (36, 0, 9609308860138112, 2767884251639000),
    139: (37, 0, -3304601906318305, -9438199311349460),
    140: (37, 0, 4174690334570232, -9086911500088790),
    141: (37, 0, 9272396043757604, -3744685782239720),
    142: (41, 0, 174118405577697, -9998484024132812),
    143: (41, 0, 7294098991352027, -6840768955633375),
    144: (41, 0, 9983898191848520, 567253818677185),
    145: (45, 0, -5955171395152337, -8033426022212401),
    146: (45, 0, 1890199744127933, -9819732426461460),
    147: (45, 0, 8469814275313721, -5316224801651254),
    148: (49, 0, 8521442251380580, -5233070031672218),
    149: (49, 0, 9509669548043738, 3092925005073612),
    150: (49, 0, 3841862878451158, 9232555963717684),
    151: (54, 0, 9822020495877454, -1878274042455780),
    152: (54, 0, 8400604250689838, 5424928407204266),
    153: (54, 0, 2489791410032841, 9685088473242084),
}


def require(condition, problem):
    if not condition:
        raise ArithmeticError(problem)


def fixed(n):
    return n, n


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def sub(a,b):
    return a[0]-b[1], a[1]-b[0]


def times(a,b):
    products = [x*y for x in a for y in b]
    return min(products)//Q, -((-max(products))//Q)


def divide(a,b):
    require(b[0]>0, "nonpositive denominator")
    return (min(x*Q//y for x in a for y in b),
            max(-((-x*Q)//y) for x in a for y in b))


def sqrt_iv(a):
    require(a[0]>0, "nonpositive radicand")
    return isqrt(a[0]*Q), 1+isqrt(a[1]*Q)


def plus(p,q):
    return add(p[0],q[0]), add(p[1],q[1])


def minus(p,q):
    return sub(p[0],q[0]), sub(p[1],q[1])


def scale(p,t):
    return times(p[0],t), times(p[1],t)


def norm2(p):
    return add(times(p[0],p[0]),times(p[1],p[1]))


def quarter(p):
    return neg(p[1]),p[0]


ZERO, HALF = fixed(0), fixed(Q//2)
SINE = times(HALF,sqrt_iv(fixed(3*Q)))


def turn(p,k):
    k %= 3
    if not k:
        return p
    sine = SINE if k==1 else neg(SINE)
    return plus(scale(p,neg(HALF)),scale(quarter(p),sine))


def preconditioner(jac):
    """Produce a candidate inverse, stored as integers divided by Q.

    Rounding in this routine does not require any error assumption. The
    returned matrix is subsequently checked by an independent residual.
    """
    n = len(jac)
    a = []
    for i, row in enumerate(jac):
        r = {j:(lo+hi)//2 for j,(lo,hi) in row.items()}
        r[n+i] = Q
        a.append(r)
    for k in range(n):
        p = max(range(k,n), key=lambda i:abs(a[i].get(k,0)))
        a[p], a[k] = a[k], a[p]
        pivot = a[k].pop(k,0)
        require(pivot, ("zero pivot",k))
        z = a[k] = {j:v*Q//pivot for j,v in a[k].items() if v}
        for i in range(n):
            if i==k:
                continue
            row = a[i]
            w = row.pop(k,0)
            if w:
                for j,v in z.items():
                    row[j] = row.get(j,0) - w*v//Q
    return [[row.get(n+j,0) for j in range(n)] for row in a]


def certify_inverse(jac):
    """Bound the maximum absolute row sum of I-B*jac on the entire box."""
    n = len(jac)
    b = preconditioner(jac)
    for i,row in enumerate(b):
        require(sum(abs(t) for t in row)<1000*Q, ("large inverse",i))
        lo,hi = [0]*n,[0]*n
        for t,r in zip(row,jac):
            if not t:
                continue
            for j,(a,z) in r.items():
                lo[j] += t*(a if t>0 else z)
                hi[j] += t*(z if t>0 else a)
        lo[i] -= Q*Q
        hi[i] -= Q*Q
        row_sum = sum(max(abs(a),abs(z)) for a,z in zip(lo,hi))
        require(row_sum*10**25<Q*Q, ("inverse test",n,i))
    return b


def put(row,j,v):
    row[j] = add(row.get(j,ZERO),v)


def evaluate(x,h):
    """Interval residuals and mean / zero-sum derivatives at x +/- h."""
    labels = sorted(CORE)
    n = len(LINKS)
    require(n==2*len(labels)+1==len(x), "inconsistent dimensions")
    index = {i:2*t for t,i in enumerate(labels)}
    depth = {0:0,1:1}
    depth.update({i:CORE[i][0] for i in labels})
    def box(a):
        return a-h,a+h
    radius = box(x[-1])
    centers = {0:(ZERO,ZERO),1:(sub(add(radius,radius),fixed(Q)),ZERO)}
    for i,t in index.items():
        centers[i] = box(x[t]),box(x[t+1])
    f,mean,diff = [],[],[{} for _ in range(2*n)]
    for m,(i,j,k) in enumerate(LINKS):
        require(k in (0,1,2), "bad sector")
        g = minus(centers[i],turn(centers[j],k))
        # Gradient of F in the two local coordinate frames.
        other = minus(centers[j],turn(centers[i],-k))
        d = sub(add(radius,radius),fixed(Q*(depth[i]+depth[j])))
        f.append(times(HALF,sub(norm2(g),times(d,d))))
        row = {n-1:neg(add(d,d))}
        for p,off,v in ((i,0,g),(j,k,other)):
            if not p:
                continue
            if p==1:
                put(row,n-1,add(v[0],v[0]))
                terms = [(n-1,v[1])]
            else:
                terms = [(index[p],v[0]),(index[p]+1,v[1])]
                for col,t in terms:
                    put(row,col,t)
            for s in (0,1):
                u = (s+off)%3
                dest = diff[s*n+m]
                for col,t in terms:
                    if u==2:
                        put(dest,col,neg(t))
                        put(dest,col+n,neg(t))
                    else:
                        put(dest,col+u*n,t)
        mean.append(row)
    return f,mean,diff,centers,depth,radius


def certify_core():
    require(Q % DIVISOR==0 and set(CORE).isdisjoint({0,1}), "bad table")
    x = [v*(Q//DIVISOR) for i in sorted(CORE) for v in CORE[i][1:]]
    x.append(R0*(Q//DIVISOR))
    residual = evaluate(x,0)[0]
    _,mean,diff,c,depth,r = evaluate(x,BOX)
    require(len(mean)==99 and len(diff)==198, "wrong dimensions")
    b = certify_inverse(mean)
    for row in b:
        lo = sum(t*(a if t>=0 else z) for t,(a,z) in zip(row,residual))
        hi = sum(t*(z if t>=0 else a) for t,(a,z) in zip(row,residual))
        require(2*max(abs(lo),abs(hi))<Q*BOX, "fixed-point test")
    certify_inverse(diff)
    opens = 0
    for m,(i,j,k) in enumerate(LINKS):
        if abs(depth[i]-depth[j])!=1:
            # The inverse error is < 1000*10^-25/(1-10^-25) < 10^-20.
            require(b[-1][m]*10**7 < -Q, ("wrong derivative sign",i,j,k))
            opens += 1
    require(opens==30, "wrong number of inequality rows")
    require(6*Q<r[0] and r[1]<7*Q, "wrong depth range")
    print("PASS: core zero, 99 + 198 derivative dimensions, 30 strict signs.")
    return c,depth,r


def disk(i,s):
    return i,s%3 if i else 0


def pair(a,b):
    return (a,b) if a<b else (b,a)


def construct():
    c,depth,r = certify_core()
    contacts = set()
    def link(i,j,k):
        for s in range(3):
            a,b = disk(i,s),disk(j,s+k)
            require(a!=b and pair(a,b) not in contacts, ("duplicate link",a,b))
            contacts.add(pair(a,b))
    link(0,1,0)
    for row in LINKS:
        link(*row)
    for i,rule in sorted(EXTRA.items()):
        require(i not in c, ("repeated label",i))
        a,k = rule[:2]
        p = turn(c[a],k)
        depth[i] = depth[a]+1
        d = sub(add(r,r),fixed((2*depth[i]-1)*Q))
        if len(rule)==4:
            # Normalize an exact integer direction.
            x,y = rule[2:]
            v = fixed(x*Q),fixed(y*Q)
            c[i] = plus(p,scale(v,divide(d,sqrt_iv(norm2(v)))))
        else:
            # The perpendicular term makes both squared distances d^2.
            _,_,j,t,sign = rule
            require(sign in (-1,1) and depth[a]==depth[j], ("bad parents",i))
            v = minus(turn(c[j],t),p)
            h = sqrt_iv(sub(divide(times(d,d),norm2(v)),fixed(Q//4)))
            c[i] = plus(plus(p,scale(v,HALF)),
                        scale(quarter(v),h if sign==1 else neg(h)))
            link(j,i,-t)
        link(a,i,-k)
    centers = {}
    for i,p in c.items():
        require(0<=depth[i]<=6, ("bad depth",i))
        for s in range(3 if i else 1):
            centers[disk(i,s)] = turn(p,s)
    return centers,depth,r,contacts


def decimal(n,places):
    whole,frac = divmod(n,10**places)
    return str(whole)+"."+str(frac).zfill(places)


def verify():
    centers,depth,r,contacts = construct()
    require(len(centers)==460 and len(contacts)==615, "wrong packing size")
    children = Counter()
    ancestors = Counter()
    seen = set()
    free = 0
    for a,b in combinations(centers,2):
        u,v = depth[a[0]],depth[b[0]]
        d = sub(add(r,r),fixed((u+v)*Q))
        q = norm2(minus(centers[a],centers[b]))
        edge = pair(a,b)
        if edge in contacts:
            # Identity follows from the core equations or construction;
            # interval intersection here is only a consistency check.
            dd = times(d,d)
            require(q[0]<=dd[1] and dd[0]<=q[1], ("contact mismatch",a,b))
            seen.add(edge)
            if abs(u-v)==1:
                parent,child = (a,b) if u<v else (b,a)
                children[parent] += 1
                ancestors[child] += 1
        else:
            require(q[0]*Q>(d[1]+GAP)**2, ("noncontact too close",a,b))
            free += 1
    require(seen==contacts, "unverified edge")
    counts = [0]*7
    for a in centers:
        level = depth[a[0]]
        require(children[a]==(3 if level<6 else 0), ("wrong child count",a))
        require(level==0 or ancestors[a]>0, ("unreachable label",a))
        counts[level] += 1
    require(counts==[1,3,9,21,45,96,285], "wrong depth counts")
    print("Depth counts:",counts)
    print("Required contacts:",sum(children.values()))
    print("Other exact tangencies:",len(contacts)-sum(children.values()))
    print("Noncontacts (gap > 1/10000):",free)
    print("Total pairs:",free+len(contacts))
    places = 40
    lo = r[0]*10**places//Q
    hi = -((-r[1]*10**places)//Q)
    require(hi==lo+1 and r[0]*10**6>6403242*Q, "radius bound")
    print(decimal(lo,places),"< R <",decimal(hi,places))
    print("PASS: 460 disks, local maximum only; global maximum not asserted.")


if __name__=="__main__":
    verify()
