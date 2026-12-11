#!/usr/bin/env python3
"""Exact rational certificates for the residual bounds in the accompanying manuscript. Python standard library only."""
from fractions import Fraction as F
from math import isqrt

# Rows of the internal stage matrix followed by the output weights, in millionths.
TEN_ROWS = [
    [813614],
    [433734, 735396],
    [321717, 394297, 862151],
    [278408, 364180, 426445, 889628],
    [252277, 320156, 379915, 418285, 883531],
    [239718, 287470, 333987, 347006, 422455, 890642],
    [222722, 256978, 294965, 307421, 359905, 408101, 903470],
    [205492, 239390, 270842, 288534, 333712, 364693, 304073, 957387],
    [35921, 40971, 45732, 48046, 51746, 53447, 62116, 65303, 146269],
]
# Consecutive (monotonicity, Lipschitz) multipliers, in millionths, row i then j<i.
TEN_MULTIPLIERS = [
    [0, 11221],
    [0, 4780, 0, 15332],
    [0, 348, 2841, 0, 0, 31436],
    [0, 0, 0, 0, 3477, 0, 0, 51745],
    [3291, 0, 349, 0, 627, 0, 153, 0, 0, 78211],
    [115, 0, 2516, 0, 4361, 0, 9943, 0, 0, 323, 0, 142656],
    [839, 0, 7121, 0, 7508, 0, 15352, 0, 10884, 0, 0, 0, 0, 228710],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [19269, 0, 30522, 0, 43941, 0, 51923, 0, 106291, 0, 157562, 0, 265309, 0, 648611, 295562, 39144, 704658],
]

# Values are (bound numerator over 10000, multiplier denominator,
# strict lower-triangular H in units of 1e-5, flattened nonnegative multipliers).
FINITE_PEP = {
    2: (7502, 100000,
        [70708, 0, 70708],
        [2, 11174, 109824, 1, 1, 38830, 1, 13833, 86515, 3, 5, 61178]),
    3: (6071, 10000,
        [50983, 20563, 80986, 9947, 0, 98616],
        [0, 2688, 0, 0, 0, 5435, 2446, 0, 9484, 0, 0, 6948, 0, 0, 0, 0, 11267, 0, 1800, 5772]),
    4: (4706, 10000,
        [55638, 21488, 84255, 27036, 32905, 89932, 11264, 0, 37430, 106996],
        [0, 2400, 0, 1, 0, 2675, 0, 0, 0, 0, 0, 8158, 1498, 0, 8361, 0, 0, 130, 0, 8597, 0, 0, 0, 0, 4549, 0, 8080, 0, 1885, 4423]),
    5: (3488, 100000,
        [73988, 24681, 88737, 21447, 40866, 87389, 21079, 36875, 34946, 87003, 20537, 29795, 32934, 24801, 91568],
        [0, 16905, 0, 3, 0, 22646, 0, 0, 4, 0, 0, 40602, 0, 0, 0, 0, 4, 0, 0, 18452, 8348, 0, 35553, 0, 50495, 0, 117264, 32052, 0, 117222, 0, 2, 0, 0, 11, 0, 9162, 0, 35411, 0, 79077, 7174]),
    6: (2529, 100000,
        [75771, 26655, 92130, 23952, 44321, 89204, 21967, 37087, 40374, 88282, 20730, 34308, 36425, 33971, 90557, 20933, 31238, 31419, 34973, 28989, 85690],
        [0, 11407, 0, 2, 0, 14034, 0, 5, 0, 0, 0, 24309, 7, 0, 1398, 0, 0, 0, 0, 37764, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7977, 6845, 0, 22385, 0, 29775, 0, 52634, 0, 120622, 41740, 0, 111678, 0, 0, 9, 0, 291, 0, 298, 0, 3551, 0, 26597, 0, 73492, 0]),
    7: (1911, 100000,
        [75017, 28093, 92946, 25189, 46018, 89270, 22799, 39282, 42494, 88673, 20701, 34284, 36439, 40066, 88889, 19431, 32245, 33421, 35616, 34214, 89284, 19679, 30664, 30102, 29876, 37183, 29158, 82539],
        [0, 7245, 0, 45, 0, 9075, 0, 4, 0, 5, 0, 14009, 74, 1, 338, 0, 0, 0, 0, 23095, 781, 0, 1253, 0, 0, 0, 0, 0, 0, 37053, 3, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 278, 4996, 0, 14679, 0, 21408, 0, 31200, 0, 48794, 0, 131530, 46815, 27, 115024, 0, 0, 7, 0, 125, 0, 15, 0, 1431, 0, 28, 0, 19579, 0, 68735, 0]),
    8: (1497, 100000,
        [75110, 28480, 94196, 25823, 47556, 91119, 23776, 41201, 44056, 89779, 21652, 35761, 38272, 42580, 89554, 19233, 32014, 34042, 36546, 41044, 88478, 18374, 30951, 32256, 33855, 37142, 35078, 87000, 18871, 30201, 30143, 30137, 31250, 36104, 28653, 81981],
        [0, 5321, 0, 30, 0, 6432, 3, 0, 0, 0, 34, 9431, 0, 0, 116, 0, 0, 0, 0, 14160, 0, 0, 627, 0, 0, 0, 0, 3, 0, 23224, 1663, 0, 1386, 0, 0, 0, 0, 2, 0, 0, 0, 35810, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 152, 3013, 0, 10058, 0, 15331, 0, 21644, 0, 30340, 0, 51548, 0, 130561, 44866, 3609, 116324, 0, 0, 0, 0, 16, 0, 153, 0, 472, 0, 578, 0, 330, 0, 17442, 0, 60476, 0]),
    10: (1008, 100000,
        [72473, 28510, 92405, 24518, 40191, 97438, 18139, 34967, 45174, 96554, 18204, 27735, 39822, 47865, 95727, 14445, 25769, 34669, 42546, 48264, 95301, 12444, 23769, 32404, 37996, 45173, 48654, 92847, 11663, 21827, 28903, 36827, 42139, 44125, 46954, 85819, 11761, 21280, 29388, 36233, 40360, 41029, 41937, 34264, 82641, 12305, 22010, 29541, 34590, 37157, 35699, 33705, 30427, 27008, 87296],
        [0, 3564, 12, 0, 0, 5270, 4, 0, 723, 0, 0, 7605, 1864, 0, 13, 0, 24, 118, 0, 9507, 427, 0, 2907, 0, 68, 0, 0, 0, 0, 12846, 781, 0, 1924, 0, 2339, 0, 228, 0, 0, 0, 0, 16864, 69, 0, 286, 0, 1571, 0, 2507, 0, 0, 0, 0, 0, 0, 21819, 114, 0, 101, 0, 1685, 0, 0, 0, 64, 0, 24, 0, 0, 0, 0, 30263, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5370, 123, 0, 1766, 0, 3880, 0, 10971, 0, 17456, 0, 25009, 0, 35530, 0, 55218, 0, 108096, 36440, 0, 116634, 0, 0, 0, 0, 0, 0, 178, 0, 640, 0, 121, 0, 132, 0, 0, 0, 4072, 0, 14209, 0, 46135, 0]),
}

# Each triple a,b,r is a planar multiplication block (a+i*b)/4096, with
# initial error (r,0). Semicolons separate blocks within one horizon.
NORMAL_DATA = """
0,4096,10000
0,4096,7654;4096,0,6436
0,4096,284;3221,2529,5378;3218,2533,5734;0,4096,6174
0,2720,6789;0,4096,2913;4096,0,4128;2323,3372,5328
0,2298,8180;0,4096,2358;3771,1598,1782;3769,1602,4001;1490,3815,299;1487,3816,2873
0,2119,8593;0,4096,2394;4096,0,2792;3149,2618,3554
0,1920,8558;0,4096,103;3899,1254,2261;3897,1259,2801;2382,3331,3156;0,4096,1958
0,1714,8642;0,4096,1751;4096,0,2315;3466,2181,2578;3464,2185,1699;1599,3770,2713
0,1546,8654;0,4096,46;3963,1033,2967;2941,2849,2706;1023,3966,2464;0,4096,1706
0,1405,8708;0,3554,1785;0,4096,1355;4096,0,1917;3664,1829,457;3662,1833,2560;2437,3292,2295;720,4032,1854
0,1298,8791;0,3429,2436;0,4096,1244;4004,859,1259;4003,864,2072;3294,2434,1422;3291,2438,1729;1978,3586,1886;472,4068,889
0,1210,8810;0,3341,2534;0,4096,1156;4096,0,1626;3781,1574,2206;3779,1579,288;2880,2911,2013;1507,3808,1728
0,1127,8825;0,3178,1478;0,3181,2092;0,4096,85;4026,750,2139;3485,2151,2023;2471,3266,1806;1068,3954,1609;0,4096,1019
0,1056,8851;0,2983,2618;0,4096,984;4096,0,1420;3855,1382,738;3853,1387,1815;3159,2607,1814;2085,3525,1590;673,4040,1472
0,992,8863;0,2818,2609;0,3821,481;0,4096,960;4042,662,1886;3621,1914,797;3618,1918,1619;2819,2971,1651;1719,3717,1455;460,4070,1353
0,935,8880;0,2666,2652;0,3781,1072;0,4096,851;4096,0,1259;3905,1234,1746;3353,2352,1644;2495,3248,1433;2491,3250,375;1402,3848,1290;349,4081,1017
0,888,8894;0,2541,1242;0,2544,2409;0,3738,1282;0,3741,422;0,4096,808;4053,588,1420;4052,594,886;3717,1719,924;3715,1724,1323;3073,2707,1496;2182,3466,1026;2178,3468,845;1110,3942,840;1107,3943,787;269,4087,589
0,842,8905;0,2432,2726;0,3690,1104;0,3693,930;0,4096,763;4096,0,1131;3942,1109,1083;3941,1114,1141;3492,2139,1498;2786,3002,1377;1877,3640,1222;832,4010,1100
0,802,8911;0,2319,1332;0,2322,2399;0,3581,1464;0,4096,85;4061,531,581;4060,536,1406;3785,1564,1147;3783,1569,932;3253,2488,1199;3250,2491,705;2505,3240,1267;1595,3772,1126;582,4054,1065;0,4096,693
0,765,8922;0,2221,2768;0,3437,1031;0,3440,1068;0,4096,691;4096,0,1026;3968,1013,1432;3597,1958,1187;3595,1962,694;3005,2783,1280;2237,3430,516;2234,3432,1036;1338,3870,613;1335,3872,823;367,4079,1010
0,733,8923;0,2127,2789;0,3312,1473;0,3901,488;0,4096,667;4066,488,1388;3836,1435,1354;3391,2296,475;3389,2300,1197;2756,3029,1192;1978,3586,1075;1101,3945,964;272,4086,903
0,701,8933;0,2045,2801;0,3197,1498;0,3888,765;0,4096,623;4096,0,942;3989,926,1012;3988,931,843;3676,1806,1271;3174,2588,1198;2515,3232,1102;1739,3708,988;895,3996,888;218,4090,705
0,672,8943;0,1968,2813;0,3096,1527;0,3864,256;0,3866,885;0,4096,597;4071,446,1066;4070,451,693;3876,1323,1244;3498,2130,1130;3495,2135,378;2957,2833,564;2954,2836,961;2282,3401,1017;1514,3805,910;704,4034,822;182,4091,463
0,647,8941;0,1895,2834;0,3000,1547;0,3834,784;0,3837,632;0,4096,572;4096,0,869;4005,854,669;4004,859,1018;3738,1673,744;3736,1677,920;3308,2415,1005;3305,2418,505;2737,3047,1046;2057,3541,952;1302,3883,855;528,4061,242;525,4062,770;174,4092,120
0,624,8945;0,1826,2846;0,2904,1557;0,3754,379;0,3757,951;0,4096,29;4074,414,1180;3908,1224,432;3907,1229,1075;3580,1989,1118;3113,2661,549;3110,2664,904;2522,3227,979;1843,3657,889;1107,3943,514;1104,3944,618;369,4079,359;367,4079,714;0,4096,532
0,600,8954;0,1765,2849;0,2813,1573;0,3653,1027;0,4096,533;4096,0,804;4017,797,1129;3787,1560,975;3785,1564,512;3413,2263,1053;2916,2876,812;2913,2879,563;2313,3380,911;1640,3753,827;927,3989,637;923,3990,401;235,4089,772
0,578,8959;0,1706,2855;0,2725,1582;0,3557,1009;0,3952,422;0,4096,514;4078,383,562;4077,388,942;3932,1144,1080;3649,1860,1046;3239,2507,995;2720,3062,929;2116,3506,240;2113,3508,819;1449,3830,777;766,4023,685;763,4024,215;185,4091,676
0,560,8960;0,1650,2868;0,2645,1596;0,3469,1027;0,3943,592;0,4096,490;4096,0,751;4028,740,522;4027,745,917;3827,1459,841;3825,1464,598;3500,2126,774;3498,2130,622;3061,2721,941;2529,3221,875;1926,3614,567;1922,3616,566;1275,3892,728;622,4048,676;154,4093,545
0,541,8966;0,1597,2396;0,1600,1586;0,2570,1606;0,3386,154;0,3389,1036;0,3930,699;0,4096,474;4079,361,1023;3954,1069,498;3952,1074,879;3704,1747,910;3702,1751,368;3342,2367,940;2884,2908,779;2880,2911,425;2344,3358,367;2341,3361,736;1743,3706,753;1110,3942,685;493,4066,509;490,4066,389;135,4093,386
0,525,8964;0,1549,2886;0,2498,1618;0,3309,790;0,3312,705;0,3906,162;0,3909,747;0,4096,457;4096,0,704;4036,693,292;4035,698,946;3859,1372,943;3857,1377,231;3570,2006,938;3182,2577,631;3179,2581,634;2707,3073,840;2161,3479,777;1568,3783,712;955,3982,656;369,4079,636;132,4093,169;129,4093,66
""".strip()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def unit(i):
    return {i: F(1)}


def add(*terms):
    out = {}
    for scale, obj in terms:
        if scale:
            for k, x in obj.items():
                out[k] = out.get(k, 0) + scale*x
    return {k: v for k, v in out.items() if v}


def dot(u, v):
    """Coefficient of <e_i,e_j> for i<=j, with off-diagonals collected."""
    out = {}
    for i, a in u.items():
        for j, b in v.items():
            key = (min(i,j), max(i,j))
            out[key] = out.get(key, 0) + a*b
    return {k: v for k, v in out.items() if v}


def norm(v):
    return dot(v, v)


def minus(u,v):
    return add((1,u),(-1,v))


def stage_data(m):
    if m == 2:
        return F(1), [[F(1)]], [F(0), F(1)]
    if m == 3:
        return F(31,20), [[F(2,3)], [F(1,7), F(4,7)]], [
            F(i,100) for i in (0,47,23,0,76,101)]
    check(m == 10, 'unknown block')
    return (F(28,5), [[F(x,10**6) for x in row] for row in TEN_ROWS],
            [F(x,10**6) for row in TEN_MULTIPLIERS for x in row])


def combination(row, values):
    check(len(row) == len(values), 'incorrect number of stage values')
    return add(*zip(row,values))


def local_forms(xs,gs,v,multipliers):
    target = add((2,dot(gs[-1],v)),(-1,norm(gs[-1])))
    terms = []
    at = 0
    for i in range(len(xs)):
        for j in range(i):
            dx, dg = minus(xs[i],xs[j]), minus(gs[i],gs[j])
            terms.extend([(multipliers[at],dot(dx,dg)),
                          (multipliers[at+1],minus(norm(dx),norm(dg)))])
            at += 2
    check(at == len(multipliers), 'incorrect number of local constraints')
    return target, add(*terms)


def factor_local(m):
    s,rows,lam = stage_data(m)
    check(all(x >= 0 for x in lam), 'negative multiplier')
    g = [unit(i) for i in range(m)]
    xs = [{}] + [add((-1,combination(row,g[:i]))) for i,row in enumerate(rows[:-1],1)]
    v = combination(rows[-1],g[:-1])
    xs.append(add((-s,v)))
    lhs, used = local_forms(xs,g,v,lam)
    q = minus(lhs, used)
    if m == 2:
        check(not q, 'FEG local identity')
        return []
    return positive_factors(q,m)


def positive_factors(q,m):
    a = [[F(q.get((min(i,j),max(i,j)),0), 1 if i==j else 2)
          for j in range(m)] for i in range(m)]
    factors = []
    for j in range(m):
        d = a[j][j]
        check(d > 0, 'nonpositive LDL pivot')
        col = {i:a[i][j]/d for i in range(j,m)}
        factors.append((d,col))
        for i in range(j+1,m):
            for k in range(j+1,m):
                a[i][k] -= d*col[i]*col[k]
    check(q == add(*[(d,norm(col)) for d,col in factors]), 'local Gram reconstruction')
    return factors


def polynomial_identity():
    # The cleared identity has degree <=2 in a and <=1 in s. Recover all
    # six monomial coefficients from its values, using exact interpolation.
    x,g,gp,h = map(unit,range(4))
    in_s = []
    for s in (0,1):
        samples = []
        for a in (0,1,2):
            xp = add((a,x),(-s,h))
            lhs = add((s*a*a,norm(g)),(2*a*(1-a),dot(g,x)),
                      (-s,norm(gp)),(-2*(1-a),dot(gp,xp)))
            rhs = add((2*a,dot(minus(g,gp),minus(x,xp))),
                      (s,norm(add((1,h),(-a,g)))),(-s,norm(minus(gp,h))))
            samples.append(minus(lhs,rhs))
        c2 = add((F(1,2),samples[2]),(-1,samples[1]),(F(1,2),samples[0]))
        in_s.append([samples[0],add((1,samples[1]),(-1,samples[0]),(-1,c2)),c2])
    check(all(not c for c in in_s[0]), 'constant in s')
    check(all(not minus(c,b) for c,b in zip(in_s[1],in_s[0])), 'linear in s')


def schedule(n):
    large, rem = divmod(n+1,10)
    if rem == 1:
        large -= 1
        rem += 10
    small = {0:[],2:[2],3:[3],4:[2,2],5:[3,2],6:[3,3],
             7:[3,2,2],8:[3,3,2],9:[3,3,3],11:[3,3,3,2]}
    check(large >= 0, 'invalid horizon')
    return [10]*large + small[rem]


def finite_upper(n,factors):
    origin = unit(0)  # z_0-z_star
    x = origin
    g = unit(1)       # at the very first anchor its coefficient is zero
    next_id = 1
    time = F(0)
    positive = {}
    for m in schedule(n):
        s,rows,lam = stage_data(m)
        if time:
            g = unit(next_id)
            next_id += 1
        tp = time+s
        a = time/tp
        base = add((a,x),(1-a,origin),(-s*a,g))
        xs = [base]
        gs = []
        for i in range(m-1):
            if i:
                xs.append(minus(base,combination(rows[i-1],gs)))
            gs.append(add((1,unit(next_id)),(-a,g)))
            next_id += 1
        v = combination(rows[-1],gs)
        xp = add((1,base),(-s,v))
        gp = unit(next_id)  # also the first call of the next block when there is one
        xs.append(xp)
        gs.append(add((1,gp),(-a,g)))
        lhs, interp = local_forms(xs,gs,v,lam)
        squares = [(d,norm(combination([col.get(i,0) for i in range(m)],gs)))
                   for d,col in factors[m]]
        local = add((1,interp),*squares)
        check(local == lhs, 'embedded local Gram identity')
        positive = add((1,positive),(tp*tp/2,local),
                       (time*tp/s,dot(minus(g,gp),minus(x,xp))))
        x,g,time = xp,gp,tp
    check(next_id == n+1, 'query accounting')
    check(time >= F(14,25)*n, 'time versus query budget')
    lhs = add((1,norm(origin)),(-time*time/4,norm(g)))
    rhs = add((1,positive),(time,dot(g,x)),
              (1,norm(add((1,origin),(-time/2,g)))))
    check(lhs == rhs, 'full-horizon Gram identity')


def short_budget():
    e,g,h,u = map(unit,range(4))
    y = add((1,e),(-F(1,2),g))
    x = add((1,e),(-F(1,2),h))
    dh,du = minus(h,g),minus(u,g)
    lip_h = minus(norm(minus(e,y)),norm(dh))
    lip_u = minus(norm(minus(e,x)),norm(du))
    lip_root = minus(norm(x),norm(u))
    fejer = add((1,lip_root),(1,dot(h,y)),(F(1,4),lip_h))
    young_h = add((3,lip_h),(F(1,2),norm(add((1,g),(-2,dh)))))
    young_u = add((F(7,3),lip_u),(F(7,12),young_h),
                  (F(1,12),norm(add((3,g),(-4,du)))))
    check(add((49,fejer),(3,young_u)) == add((49,norm(e)),(-52,norm(u))),
          'two-query extragradient Gram certificate')
    for n in (1,2,3):
        bound = F(1) if n==1 else F(49,52)
        check(bound*n*n <= F(625,49) and bound*(n+1)**2 <= F(78400,5041),
              'short-budget upper bounds')
    for n in range(4,22):
        check(sum(stage_data(m)[0] for m in schedule(n)) >= F(71,140)*(n+1),
              'shortest representative of shifted budget')
    check(stage_data(10)[0] >= 10*F(71,140),'shifted bound increment')


def finite_design(n):
    top,den,rows,weights = FINITE_PEP[n]
    origin = unit(0)
    gradients = [unit(i+1) for i in range(n+1)]+[{}]
    xs = [origin]
    at = 0
    for i in range(1,n+1):
        xs.append(minus(origin,combination([F(a,100000) for a in rows[at:at+i]],
                                            gradients[:i])))
        at += i
    xs.append({})
    check(at==len(rows),'finite design shape')
    target = add((F(top,10000),norm(origin)),(-1,norm(gradients[n])))
    terms = []
    at = 0
    for i in range(n+2):
        for j in range(i):
            dx, dg = minus(xs[i],xs[j]),minus(gradients[i],gradients[j])
            lm,mu = weights[at:at+2]
            check(lm>=0 and mu>=0, 'finite design multiplier signs')
            terms.extend([(F(lm,den),dot(dx,dg)),(F(mu,den),minus(norm(dx),norm(dg)))])
            at+=2
    check(at==len(weights),'finite multiplier count')
    positive_factors(minus(target,add(*terms)),n+2)
    check(F(top,10000)*(n+1)**2<=14 and F(top,10000)*n*n<=F(625,49),
          'combined horizon bounds')


def two_query_algebraic():
    # Evaluation followed by coefficient reduction modulo s^2-1/2.
    e,g,h,u = map(unit,range(4))
    values=[]
    for s in (0,1,2):
        y,x=add((1,e),(-s,g)),add((1,e),(-s,h))
        def lip(a,b,c,d):
            return minus(norm(minus(a,b)),norm(minus(c,d)))
        rhs=add((F(1,4),lip(e,y,g,h)),(s,dot(minus(x,e),minus(u,g))),
                (F(1,4),lip(x,y,u,h)),(F(3,2)*s,dot(y,h)),
                (F(3,4),minus(norm(x),norm(u))))
        values.append(minus(add((F(3,4),norm(e)),(-1,norm(u))),rhs))
    c2=add((F(1,2),values[2]),(-1,values[1]),(F(1,2),values[0]))
    c1=add((1,values[1]),(-1,values[0]),(-1,c2))
    check(not c1 and not add((1,values[0]),(F(1,2),c2)),
          'two-query EG over the positive square root of one half')


def shift(x,k):
    k %= len(x)
    return x[-k:]+x[:-k] if k else x[:]


def cycle_h(x):
    return [(a+b)*F(1,2) for a,b in zip(shift(x,1),shift(x,-1))]


def inner(x,y):
    return sum(a*b for a,b in zip(x,y))


def chebyshev(d):
    prev, cur = [1], [0,1]
    for _ in range(1,d):
        out = [0]+[2*x for x in cur]
        for i,c in enumerate(prev):
            out[i] -= c
        prev, cur = cur,out
    return cur


def check_cycle(n):
    d = 2*(n//2)+1
    b = [1]+[0]*(2*d-1)
    r = [0 if j%2==0 else (-1)**(j//2) for j in range(2*d)]
    check(cycle_h(r)==b, 'cycle saddle point')
    hb = cycle_h(b)
    check(hb == [hb[-j] for j in range(len(b))], 'transpose symmetry')
    # I-H^T H = D^T D, D=(P-P^T)/2. Circulant matrices agree iff
    # their first columns agree. The two off-diagonal saddle blocks cancel.
    dt_d = [(2*a-c-e)*F(1,4) for a,c,e in zip(b,shift(b,2),shift(b,-2))]
    check([a-c for a,c in zip(b,cycle_h(hb))]==dt_d, 'cycle norm factorization')
    t = chebyshev(d)
    check(t[0]==0 and t[1]==(-1)**(d//2)*d, 'Chebyshev normalization')
    p = [F(c,t[1]) for c in t[1:]]
    u = [F(0)]*len(b)
    for c in reversed(p):
        u = cycle_h(u)
        u[0] += c
    check([v*t[1] for v in u]==shift(r,d), 'Chebyshev residual')
    power = b
    for _ in range(n):
        power = cycle_h(power)
        check(not inner(u,power), 'cycle residual normal equation')
    check(inner(u,u)/inner(r,r)==F(1,d*d), 'sharp saddle ratio')


def complex_powers(a,b,degree):
    x,y = 1,0
    powers = []
    for _ in range(degree):
        x,y = a*x-b*y, b*x+a*y
        powers.append((x,y))
    return powers


def last_schur_ratio(matrix):
    # Bareiss elimination. Last two consecutive leading minors give the
    # final Schur complement, with no division rounding.
    a = [row[:] for row in matrix]
    prev = 1
    for j in range(len(a)-1):
        pivot = a[j][j]
        check(pivot>0, 'nonpositive spectral moment minor')
        for i in range(j+1,len(a)):
            for k in range(i,len(a)):
                value,rem = divmod(pivot*a[i][k]-a[i][j]*a[j][k],prev)
                check(rem==0, 'nonexact Bareiss division')
                a[i][k] = a[k][i] = value
        prev = pivot
    check(a[-1][-1]>0, 'singular spectral witness')
    return F(a[-1][-1],prev)


def normal_witness(n,line):
    entries = [tuple(map(int,block.split(','))) for block in line.split(';')]
    m = n+1
    den = 4096
    mat = [[0]*m for _ in range(m)]
    mass = 0
    for a,b,r in entries:
        check(a>=0 and a*a+b*b<=den*den and r>0, 'block monotonicity or norm')
        # Exact 2x2 products for A=[[a,-b],[b,a]]/den.
        block = ((a,-b),(b,a))
        sym_part = [[block[i][j]+block[j][i] for j in range(2)] for i in range(2)]
        gram = [[sum(block[k][i]*block[k][j] for k in range(2))
                 for j in range(2)] for i in range(2)]
        check(sym_part==[[2*a,0],[0,2*a]], 'symmetric part')
        radius2 = a*a+b*b
        check(gram==[[radius2,0],[0,radius2]], 'block norm Gram')
        powers = complex_powers(a,b,m)
        powers = powers[1:]+powers[:1]  # all free coefficients first
        mass += r*r
        for i,(x,y) in enumerate(powers):
            for j in range(i,m):
                z,w = powers[j]
                mat[i][j] += r*r*(x*z+y*w)
    for i in range(m):
        for j in range(i):
            mat[i][j]=mat[j][i]
    return last_schur_ratio(mat)/(den*den*mass)


def closed_bound(n):
    m=n+1
    root=isqrt((4*m*m)//27)
    root+=int(27*root*root < 4*m*m)
    h=isqrt(m)
    h+=int(h*h<m)
    check(27*(root-1)**2 < 4*m*m <= 27*root*root and (h-1)**2<m<=h*h,
          'rational rounding of analytic bound')
    return F(1,(root+256*h)**2)


def normal_two_query():
    # Coordinates in Q[sqrt(2)]. The arc objective is convex in cos(theta).
    def square(pair):
        a,b=pair
        return a*a+2*b*b,2*a*b
    def plus(pair,other):
        return pair[0]+other[0],pair[1]+other[1]
    alpha,beta=(2,-1),(-1,1)
    at_i=plus(square(alpha),square((1-beta[0],-beta[1])))
    at_one=square((1-alpha[0]+beta[0],-alpha[1]+beta[1]))
    check(at_i==at_one==square((-2,2))==(12,-8),'two-query normal endpoints')
    linear_term=plus(square(alpha),(-2*beta[0],-2*beta[1]))
    slope=(1+2*linear_term[0],2*linear_term[1])
    check(slope==(17,-12) and 17**2>2*12**2,'positive diameter derivative')


def nonlinear_examples():
    # Positive 2x2 Gram test. The determinant identity has degree at most
    # four in c and two in j. The Cartesian sample checks all coefficients.
    for c in range(5):
        for j in range(3):
            a=((0,-c),(c,j))
            gap=[[(1 if u==v else 0)-sum(a[t][u]*a[t][v] for t in range(2))
                  for v in range(2)] for u in range(2)]
            check(gap[0][0]==1-c*c and
                  gap[0][0]*gap[1][1]-gap[0][1]*gap[1][0]==(1-c*c)**2-j*j,
                  'symbolic hinge norm certificate')
    # Define the three-point example over Q, check every supplied constraint
    # and the forced (0,0) midpoint obstruction.
    xs=[(-1,0),(1,0),(0,1)]
    gs=[(-1,0),(1,0),(0,-1)]
    for i in range(3):
        for j in range(i):
            dx=[x-y for x,y in zip(xs[i],xs[j])]
            dg=[x-y for x,y in zip(gs[i],gs[j])]
            check(inner(dx,dx)==inner(dg,dg) and inner(dx,dg)>=0,'partial data')
    check(inner(xs[2],gs[2])==-1,'failed midpoint monotonicity')
    # The scalar plateau sends the Horner implementation into [a,1].
    a=F(17,20)
    check(0<4*a-1 and (4*a-1)**2<=2*(2*a)**2 and 9>8,
          'plateau membership over Q(sqrt(2))')
    check((12-a*a)**2 < 128 and a*a==F(289,400),'strict normal/hinge separation')


def main():
    polynomial_identity()
    short_budget()
    two_query_algebraic()
    normal_two_query()
    nonlinear_examples()
    for n in FINITE_PEP:
        finite_design(n)
    for n in [9]+list(range(11,21)):
        T=sum(stage_data(m)[0] for m in schedule(n))
        check(4*(n+1)**2<=14*T*T,'all-residue shifted bound')
    check(4*10**2<=14*stage_data(10)[0]**2,'shifted induction slope')
    factors = {m:factor_local(m) for m in (2,3,10)}
    for m in (3,10):
        print('Block',m,'positive LDL pivots in units of 1e-9 (rounded down):',
              ' '.join(str((10**9*d)//1) for d,_ in factors[m]))
    for rem in (0,2,3,4,5,6,7,8,9,11):
        n = (rem if rem>=2 else 10)-1
        cost=sum(stage_data(m)[0] for m in schedule(n))
        check(sum(schedule(n))==n+1 and cost>=F(14,25)*n,'symbolic residue class base')
    check(stage_data(10)[0]==10*F(14,25),'ten-query induction increment')
    lines = NORMAL_DATA.splitlines()
    check(len(lines)==30,'expected thirty half-disk instances')
    bounds=[]
    for n,line in enumerate(lines,1):
        finite_upper(n,factors)
        check_cycle(n)
        ratio = normal_witness(n,line)
        check(ratio>=closed_bound(n),'finite normal witness and analytic lower bound')
        bounds.append(str((ratio*10**6)//1))
    # In the exterior chart |w'|^2=(2/3)^2*4, |u-ubar|^2=3,
    # and |1+u|^2=(1+1/2)^2+3/4.
    wp2=F(2,3)**2*4
    dist2=(1+F(1,2))**2+F(3,4)
    slope2=wp2*3/dist2**2
    check(slope2==F(16,27) and 4/slope2==F(27,4),'conformal slope constant')
    check(4/F(14,25)**2==F(625,49),'upper constant')
    print('Exact projected normal residual ratios, rounded down in millionths:')
    print(' '.join(bounds))
    print('Symbolic potential and all full Gram identities passed for N=1..30.')
    print('Finite-horizon SOS, algebraic extragradient and nonlinear examples passed.')
    print('Cycle equality, rational normal witnesses and constant arithmetic passed.')
    print('General upper 625/49, shifted numerator 14, affine limit 27/4, split quadratic limit 1.')


if __name__=='__main__':
    main()
