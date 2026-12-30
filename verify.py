#!/usr/bin/env python3
"""Exact finite checks for moving centers and hard spectral windows.

Runs with Python 3.9+ and the standard library. No network, files, or random
inputs. These are finite algebra and examples, not the continuum proof.
"""
from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement
from math import ceil, factorial
from collections import Counter


counts = Counter()


def check(name, condition, *data):
    if not condition:
        raise AssertionError((name, data))
    counts[name] += 1


def ceil_pow2(x):
    k = 0
    while 2**k < x:
        k += 1
    return k


def constants():
    # Taking powers of 1/c at the least possible value checks the worst
    # end of the monotone majorants used in sections 4 and 5.
    c0 = Q(1, 1024)
    for tag, lhs, rhs in (
        ("density_start", 40*c0**21, c0**7),
        ("direction_difference", 40*c0**21, c0**8/32),
        ("ratio_exponent", 30000*16*c0**2, 1),
        ("digit_gap", 24*c0**2+c0**5+Q(1, 16), Q(1, 2)),
        ("coefficient_cost", 9+10**5*33*c0**3, 10),
        ("cover_cost", 3*c0*(10+1000*c0**11), 1),
        ("digit_count_loss", 120*c0**13+c0, Q(1, 2)),
        ("parent_separation", 100*c0**21, 1),
        ("projection_slack", 184*c0, 1),
        ("phase_error", 100*c0**22, 3),
        ("directions_fit", 150*c0, 1),
    ):
        check("uniform power majorants", lhs < rhs, tag, lhs, rhs)
    for q in sorted({Q(j, 100) for j in range(1, 101)} |
                    {Q(1, 2**j) for j in range(1, 45)}):
        # Revised proof: the exponent is fixed. The grid step and
        # the two sampling intervals shrink with the surplus q.
        c, horizon, S = c0, q/8, 1+q
        ell = q*c/16
        dstar = ell*c**22
        G = (1-80*c)*(c/16)*c**22/4
        Gq = 2*G*q**2/S
        check("paired scale and grid", 2*ell == c*horizon and
              dstar < c*horizon and
              16*c*horizon-dstar-10*ell > 8*c*horizon and
              8*ell >= 4*(2*ell), q)
        check("two sampled intervals", q/2+horizon <= Q(5, 8) and
              4*16*c*(q/2+horizon) == 40*c*q and
              dstar*(q-80*c*q)/S == 2*Gq <= q*q/(4*S), q)
        check("universal entropy gain", G == Q(59, 16*2**238)
              and Gq >= q*q*G > 0, q)

        # Retain the earlier parameter choices as regression cases
        # for the projection argument and compare the resulting gains.
        c = q / 1024
        ell = Q(1, 8*ceil(2/c))
        dstar = ell*c**22
        gain = q*dstar/16
        S = 1+q
        check("earlier gain comparison", Gq >= gain and c/24 <= ell <= c/16 and
              (Q(1, 8)/ell).denominator == 1 and
              16*c*(S+Q(4, 8)) <= 40*c and
              (q/2-40*c)*dstar/S >= 2*gain > 0, q)
        check("early and late step", min(2*c-8*ell, 2*c-dstar-8*ell) >
              8*c*(Q(1, 8)-8*ell), q)
        check("two step minimizer", (8*c-2*c)*ell > 0 and
              8*c*ell >= 2*c*ell and 16*c < 1, q)
        if q == 1:
            check("earlier explicit gain", ell == Q(1, 2**14) and
                  dstar == Q(1, 2**234) and gain == Q(1, 2**238))
        H = ceil_pow2(c**-2)
        b = c**6
        m = ceil(2/c)
        J = ceil((1-c/2)/b)
        check("ratio packing", 2**H*c > 2*(H+1) and
              c**-2 <= 2**H < 2*c**-2, q)
        check("density and denominator", 40*c**21 < b*c and
              40*c**21 < b*c*c/32 and m*c >= 2, q)
        expo, loss = 10000, Q(0)
        for j in range(H):
            check("denominator recurrence", loss == 2*b*(2**(j+1)-j-2)
                  and loss+2*b*(j+1) <= 2**(H+2)*b, q, j)
            # Numerator recurrence in (23)-(24). Add eQ only if needed.
            plus = lambda x, y: x+y+1000
            mult = lambda x, y: x+y+min(x, y)+1000
            f = plus(expo, expo)
            two_f = plus(f, f)
            new_num = plus(mult(two_f, expo), mult(plus(f, f), expo))
            new_den = mult(plus(two_f, two_f), expo)
            check("cover recurrence", max(new_num, new_den) <= 16*expo)
            expo *= 16
            loss = 2*loss+2*b*(j+1)
        check("polynomial complexity", 3*expo <= c**-10 and
              3*m*c**-10 + 10**5*33*c**-2*J <= 10*c**-11 and
              1+(10*c**-11+1000)*m*J <= c**-19, q)
        check("digit string separation", m*2**(H+2)*b+b+
              b*(1+c/16)*(J-1) < 1 and J <= c**-6, q)
        check("digit string growth", b*J-40*m*J*c**21 > 1-c+c**2)
        check("all angular losses fit", 184 < 1/c and
              100*c**21 <= 1 and 16*c*100/c > 6+28)
    # Bookkeeping in powers K^e, and in powers B^e from section 5.
    for need, budget in (
        (2+2-32, -28), (-28+18, -4), (32+7, 40), (3+40, 48),
        (2*48+6, 120), (2*120+48+2*40, 400),
        (400+48+6, 600), (120+4, 124),
        (14-1, 15), (1+4+15, 20), (20+3*50, 180),
        (2*20+50, 91), (6+100+32, 150), (180+1, 184)
    ):
        check("loss ledger", need <= budget, need, budget)


def geometry():
    # Upper half-plane. B=log(y)-log((u-b)^2+y^2).
    for u, b, y in product(range(-3, 4), range(-4, 5),
                           (Q(1, 3), Q(1), Q(2), Q(7, 2))):
        a = u-b
        d = a*a+y*y
        Bu, By = -2*a/d, 1/y-2*y/d
        Buu, Byy = -2/d+4*a*a/d**2, -1/y**2-2/d+4*y*y/d**2
        check("Busemann equations", y*y*(Bu**2+By**2) == 1 and
              y*y*(Buu+Byy) == -1)
        tang_u, tang_y = y*(2/d-4*a*a/d**2), -4*y*y*a/d**2
        check("angular density", abs(y*Bu*tang_y-y*By*tang_u) == 2*y/d)
    for x, z, y in product(range(1, 9), range(1, 9), range(-7, 1)):
        if x == z:
            continue
        X, Z, Y = Q(x), Q(z), Q(y)
        kx = 2/(X-Y)**2
        kz = 2/(Z-Y)**2
        ratio = ((X-Y)/(Z-Y))**2
        deriv = -2*(X-Y)/(Z-Y)**2+2*(X-Y)**2/(Z-Y)**3
        check("log phase direction", kz/kx == ratio and
              deriv == 2*(X-Y)*(X-Z)/(Z-Y)**3 and deriv != 0)
    # Normal point over height Y on the axis with endpoints 0, infinity.
    for j in range(1, 12):
        t = Q(j, 12)
        th, sh = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        for Y in (Q(1), Q(2, 3), Q(4)):
            u, y = Y*th, Y*sh
            check("common normal factor", y/Y == sh == y*Y/(u*u+y*y))


def grid(E):
    return {x//1 for x in E}


def dif(A, B):
    return {x-y for x in A for y in B}


def graph_checks():
    # Normalize cardinalities by N and edge counts by N^2. Include the
    # least admissible row count as well as larger neighborhoods.
    for K in (Q(j, 4) for j in range(16, 129)):
        for rows in (K**-3, K**-2, Q(1), K):
            sent = rows/(2*K**2)
            outside = K*K**-7
            cols = (sent-outside)/rows
            check("row and column lower bounds",
                  rows-K**-9 >= K**-4 and
                  cols >= 1/(2*K**2)-K**-3 >= K**-6, K, rows)
    # Borderline degree example. Each row has N/(2K^2) neighbors:
    # shared columns followed by disjoint private columns. The latter
    # lie strictly below the column threshold N/K^7 = 2.
    K, N = 4, 32768
    for m in (N//K**3, 2*N//K**3, 3*N//K**3):
        private = (K*N-N//(2*K**2))//m
        shared = N//(2*K**2)-private
        degrees = Counter()
        for i in range(m):
            degrees.update(range(shared))
            start = shared+i*private
            degrees.update(range(start, start+private))
        inside = [d for d in degrees.values() if d*K**7 >= N]
        outside = sum(degrees.values())-sum(inside)
        check("bipartite degree sums", len(degrees) <= K*N and
              0 < outside <= Q(N*N, K**6) and
              m*len(inside) >= Q(m*N, 2*K**2)-outside and
              len(inside) >= Q(N, K**6), m)
    universe = [Q(-5, 3), Q(-1, 3), Q(0), Q(2, 3), Q(5, 3)]
    sets = [set(z) for n in (1, 2, 3) for z in combinations(universe, n)]
    pairs = {(i, j): dif(a, b) for i, a in enumerate(sets)
             for j, b in enumerate(sets)}
    bins = {k: len(grid(v)) for k, v in pairs.items()}
    for i, j, k in product(range(len(sets)), repeat=3):
        check("exact Ruzsa triangle", len(pairs[i, k])*len(sets[j])
              <= len(pairs[i, j])*len(pairs[j, k]))
        check("mesh triangle", bins[i, k]*len(grid(sets[j]))
              <= 16*bins[i, j]*bins[j, k])
    for slope in (Q(2, 3), Q(3, 2), Q(-1), Q(5, 4)):
        for a, v, u, b in product(range(-2, 3), repeat=4):
            triple = (a-slope*v, u-slope*v, u-slope*b)
            x, y, z = triple
            target = a-slope*b
            check("three-edge record", x-y+z == target and
                  -1 <= target//1 - (x//1-y//1+z//1) <= 1)
    for P1, P2, P3, P4 in product(range(-2, 3), repeat=4):
        if P3 == P4:
            continue
        R = Q(P1-P2, P3-P4)
        if not 0 <= R <= 1:
            continue
        for e, den in product((0, 1), (3, -5)):
            D = P3-P4
            compound = Q(2*D*P2+(P1-P2+e*D)*P3, 4*D*den)
            check("common denominator update", compound ==
                  (Q(P2, den)+(R+e)/2*Q(P3, den))/2)
    # Check the constructive squaring step with a gap in the ratios.
    for data in ((0, 1, 5), (0, 2, 8, 10), (1, 7, 20), (2, 5)):
        ratios = {Q(x-y, v-w) for x, y, v, w in product(data, repeat=4)
                  if v != w and 0 <= Q(x-y, v-w) <= 1}
        for r, e in product(ratios, (0, 1)):
            t = (r+e)/2
            gap = min(abs(t-y) for y in ratios)
            if gap:
                Y = sorted((x+t*y)/2 for x, y in product(data, repeat=2))
                check("separated squaring", len(set(Y)) == len(data)**2 and
                      min(v-u for u, v in zip(Y, Y[1:])) >= gap/2)


def fourth_moment():
    # Fourth roots of unity give a finite exact model of (31)-(32).
    # All sums and squared magnitudes here are Gaussian integers.
    char = (1+0j, 1j, -1+0j, -1j)
    sq = lambda z: int(z.real)**2+int(z.imag)**2
    for U, V in product(combinations_with_replacement(range(4), 3), repeat=2):
        freqs = [k*(u-v) for k in (1, 2, 3) for u, v in product(U, repeat=2)]
        hat = lambda z: sum(char[(z*x) % 4] for x in V)
        mean = sum(sq(hat(z)) for z in freqs)
        lhs = sum(sq(hat(z-t)) for z, t in product(freqs, repeat=2))
        rhs = sum(sq(sum(char[((x-y)*z) % 4] for z in freqs))
                  for x, y in product(V, repeat=2))
        check("shared-law covariance", lhs == rhs and
              lhs*len(V)**2 >= mean*mean)


def translated_integral(rates, sign):
    # Seven cells of length 1/16 and heights rates[i]/2. Integrate
    # p(t) times the square of its one-sided 1/8-window integral.
    # Work in half-cells for the overlap calculation. Simpson's rule
    # is exact on each open cell, where the integrand is quadratic.
    total = 0
    for i in (range(5) if sign == 1 else range(2, 7)):
        for offset, weight in ((0, 1), (1, 4), (2, 1)):
            x = 2*i+offset
            lo, hi = sorted((x, x+sign*4))
            mass = sum(a*max(0, min(hi, 2*j+2)-max(lo, 2*j))
                       for j, a in enumerate(rates))
            total += weight*rates[i]*mass**2
    return Q(total, 3*64**3)


def path_integral(rates):
    # Stieltjes form in (40). The increment F(t+1/8)-F(t)
    # interpolates linearly between successive knot values x and y.
    knots = [0]
    for a in rates:
        knots.append(knots[-1]+a)
    increments = [b-a for a, b in zip(knots, knots[2:])]
    total = sum((knots[i+1]-knots[i])*(x*x+x*y+y*y)
                for i, (x, y) in enumerate(zip(increments, increments[1:])))
    return Q(total, 3*32**3)


def exceptional_starts(rates, level):
    # H has slopes 2*rates[i]-level on unit cells. Compute the full
    # future-minimum set E backwards, allowing a partial cell at entry.
    H = [0]
    for a in rates:
        H.append(H[-1]+2*a-level)
    future = H[-1]
    lengths = []
    for i in reversed(range(7)):
        if H[i] > future:
            length = Q(1)
        elif H[i+1] <= future:
            length = Q(0)
        else:
            length = Q(H[i+1]-future, H[i+1]-H[i])
        lengths.append(length)
        future = min(future, H[i])
    lengths.reverse()

    # Independent forward search, including the actual two-cell
    # bad-start horizon. Crossings with knot levels and with H(t+2)
    # have denominators dividing 12 (integer slopes of size <= 4).
    # Midpoints of twelfths therefore give exact lengths. All values
    # below are scaled by 24 to avoid rounding at equality.
    mass = bad_mass = 0
    for i, a in enumerate(rates):
        count = 0
        for u in range(1, 24, 2):
            val = 24*H[i]+u*(2*a-level)
            in_E = any(24*y < val for y in H[i+1:])
            count += in_E
            if i < 5:
                end = 24*H[i+2]+u*(2*rates[i+2]-level)
                bad = min(24*H[i+1], 24*H[i+2], end) < val
                if bad and not in_E:
                    raise AssertionError((rates, level, i, u))
                bad_mass += a*bad
        check("exceptional cell length", Q(count, 12) == lengths[i],
              rates, level, i)
        mass += a*count
    check("one-sided exceptional mass", 2*bad_mass <= 2*mass <= 12*7*level,
          rates, level)


def path_tests():
    # f and g have reversed complementary increments, the equality case.
    for rates in product(range(3), repeat=7):
        f, g = [0], [0]
        for a, b in zip(rates, reversed(rates)):
            f.append(f[-1]+a)
            g.append(g[-1]+2-b)
        check("complementary prefix", all(
            f[t]+g[-1]-g[7-t] == 2*t and g[t]+f[-1]-f[7-t] == 2*t
            for t in range(8)))
        for sign in (1, -1):
            check("translated Stieltjes integral",
                  translated_integral(rates, sign) == path_integral(rates[::sign]),
                  rates, sign)
        # Model threshold slopes 1/4, 1/2 and 3/4.
        for level in (1, 2, 3):
            exceptional_starts(rates, level)
    # Layer-cake inequality (37) for equal mass transports with a shifted
    # threshold. Atom endpoints are handled by exact truncated lengths.
    for i, j, D in product(range(11), range(11), range(1, 11)):
        if i+j >= D:
            check("cutoff integration", min(i, D)+min(j, D) >= D and
                  all(int(i <= r)+int(j < D-r) <= 1 for r in range(D)))
    # The middle row of the scalar inequality. Prescribe the forward
    # increments and add arbitrary surplus to the reversed complementary
    # increments. Check the backward indexing and every prefix length.
    for rates in product(range(3), repeat=5):
        for mask in product(range(2), repeat=5):
            backward = [2-x*(1-y) for x, y in zip(rates[::-1], mask)]
            for i in range(6):
                check("paired interval cost",
                      sum(rates[:i])+sum(backward[5-i:]) ==
                      2*i+sum(x*y for x, y in zip(rates[:i], mask[::-1]))
                      >= 2*i, rates, mask, i)
    for S in range(9, 17):
        for left in range(17-S):
            for right in range(17-S-left):
                if left+right != 16-S:
                    continue
                for cost in range(17):
                    if cost+left+right >= 8:
                        check("moving center mass", cost >= S-8)
    for a, b in product(range(1, 21), range(11, 20)):
        if a+b >= 20:
            continue
        alpha, beta = Q(a, 20), Q(b, 20)
        mid = (alpha-beta)/2
        for j in range(-10, 11):
            t = mid+Q(j, 20)
            check("packet intersection", t-1 <= -beta < alpha <= t+1 and
                  1-beta > alpha and 2*beta > 1)
    # Regression for the former fixed longitudinal cutoff.
    check("fixed cutoff band filtering", 1-16*Q(2, 100)**2 > Q(98, 100))
    check("filtered packet interior", Q(-3, 20)-Q(2, 5) > -Q(3, 5) and
          Q(-3, 20)+Q(2, 5) < Q(3, 10))



def spectral_tests():
    # u is b squared. Retain the strict margin before rounding.
    G = Q(59, 16*2**238)
    for j in range(121):
        u = Q(j, 120)
        if u <= Q(1, 2):
            check("window quadratic loss",
                  1-(Q(1, 2)-G)/(1-2*u/3) >= Q(1, 2)+G-u/2)
        check("subband quadratic loss", (2*G-u/3)/(1-u/3) >= 2*G-u/2)
        u *= 2*G
        check("strict exponent at endpoint",
              (2*G-u/3)/(1-u/3) >= (4*G/3)/(1-2*G/3) > G)
    # Mixing the two complementary time weights in Section 9.
    previous = Q(0)
    for j in range(1, 121):
        t = Q(j, 240)
        F = 1-(1-(t/(1-t))**2)/(1+(t/(1+t))**2)
        check("interval distribution", previous < F <= 1 and (F == 1) == (j == 120))
        previous = F
        left, right = (1-t)**-2, (1-F)/(1+t)**2
        W = F/t**2
        den = (1-t)**2*(1+2*t+2*t*t)
        check("time weight balance", W == left+right and
              right == (1-2*t)/den and 0 < den == 1-t*t-2*t**3+2*t**4 < 1)
        for a, d, e in product(range(5), repeat=3):
            if a+d >= 4 and a+e >= 4:
                check("complementary time readings", W*a+left*d+right*e >= 4*W)
    check("integrated weight minorant", 1+Q(1, 2)-Q(1, 2)**2 == Q(5, 4))
    check("triangular density constant", 2*(Q(1, 4)+Q(8, 27)) == Q(59, 54))
    for j in range(241):
        t = Q(j, 120)
        check("triangular envelope", t*t*(2-t)/4 <=
              (Q(1, 4) if t <= 1 else Q(8, 27)))
        # k^2=1/4-s^2. Compare squares for |s| <= 1/2.
        s = t/4
        check("difference filter core", Q(1, 4)-s*s >=
              (Q(1, 2)-2*s*s)**2 and Q(1, 2)-2*s*s >= 0)
    # 1/4 times the mean of 1-x^2 on [-1,1].
    check("filter integral coefficient", (1-Q(1, 3))/4 == Q(1, 6))
    # Center and observation moments for the overlap bounds.
    moment = lambda j: Q(0) if j % 2 else Q(1, j+1)
    check("symmetric time moments", moment(2) == Q(1, 3) and
          2*moment(2)+2*moment(1)**2 == Q(2, 3))
    for b in [Q(i, 10) for i in range(501)]+[Q(1, 10**103), Q(100)]:
        # The older, coarser interpolation bound is a regression case.
        n = ceil(8*(1+b))
        N = 16*n
        A = Q((2*N)**(n-1), factorial(n-1))
        check("Lagrange exponent", A <= 128**(n-1) and N <= 2**n and
              8*N*A**2 <= 2**(15*n) and 15*n <= 135*(1+b))
        check("interpolation tail", b/N <= Q(1, 128) and
              Q(n, 4)*Q(3, 8)**n < Q(1, 16) and
              2*(1+b*b)*(b**n/factorial(n))**2 < Q(1, 16)**2)
        check("hit threshold", Q(1, 4)-b/N > Q(3, 16) and
              Q(3, 16)-Q(n, N) == Q(1, 8) and
              Q(1, 8) > (Q(1, 16)+Q(1, 4))**2)
        # Current finite alternative (55), plus the older midpoint
        # error margins, which the shifted grid no longer needs.
        n = ceil(4*(1+b))
        N = 8*n
        A = Q((2*N)**(n-1), factorial(n-1))
        check("shifted grid interpolation",
              Q(1, 2)-Q(n, N) == Q(3, 8) > (Q(1, 128)+Q(1, 2))**2 and
              2*(1+b*b)*(b**n/factorial(n))**2 < Q(1, 128)**2, b)
        check("refined interpolation", Q(1, 4)-b/N-Q(n, N) > Q(3, 32)
              and 2*(1+b*b)*(b**n/factorial(n))**2 < Q(1, 128)**2
              and Q(3, 32) > (Q(1, 128)+Q(1, 4))**2
              and 8*N*A**2 <= 2**(13*n-8) and 13*n-8 <= 57*(1+b), b)
    # Put x=L(p-R), t=h/L. The scaled energy is x(2+tx).
    # Include both endpoints and the bottom of the frequency spectrum.
    for t, b in product((Q(1, 8), Q(1, 32), Q(1, 128)),
                        (Q(1, 2), Q(1), Q(2), Q(5, 2))):
        xs = [-1/t, -2*b, -b, -b/2, Q(0), b/2, b, 2*b, 1/t]
        energy = [((1+t*x)**2-1)/t for x in xs]
        check("energy window inclusion",
              all(abs(D) <= 2*b+1 if abs(x) <= b
                  else abs(D) >= 2*b-t*b*b
                  for x, D in zip(xs, energy)))
        for weights in (range(1, 10), range(9, 0, -1), (0, 1, 2, 3, 4, 3, 2, 1, 0)):
            tail = sum(w for w, x in zip(weights, xs) if abs(x) > b)
            check("frequency tail", tail*b*b <=
                  sum(w*x*x for w, x in zip(weights, xs)))
            for k in range(1, 5):
                check("energy tail", tail*(2*b-t*b*b)**(2*k) <=
                      sum(w*D**(2*k) for w, D in zip(weights, energy)))
    for n in range(1, 151):
        check("sinc bound", (1-Q(1, 6*n))**(2*n) >= Q(2, 3) and
              n <= (2*n-1)**2)
    # Exact interpolation on many subsets. Scaling the denominator grid
    # does not affect the Lagrange coefficients at the origin.
    for n in range(1, 8):
        N = 16*n
        indices = sorted(set([1, 2, 3, 5, N//3, N//2, N-4, N-2, N-1, N]))
        for chosen in combinations(indices, n):
            nodes = [Q(2*j-1, 2*N) for j in chosen]
            weights = []
            for k, x in enumerate(nodes):
                coef = Q(1)
                for y in nodes:
                    if x != y:
                        coef *= -y/(x-y)
                weights.append(coef)
                check("coefficient bound", abs(coef) <=
                      Q(N**(n-1), factorial(k)*factorial(n-1-k)))
            check("coefficient sum", sum(abs(x) for x in weights) <=
                  Q((2*N)**(n-1), factorial(n-1)))
            for r in range(n):
                check("interpolation exactness", sum(
                    w*x**r for w, x in zip(weights, nodes)) == int(r == 0))
    # A common interior offset does not affect the spacing estimate.
    for n in (2, 3, 4):
        N = 8*n
        for offset in (Q(1, 100), Q(1, 2), Q(99, 100)):
            for chosen in combinations([0, 1, 2, N//2, N-3, N-2, N-1], n):
                nodes = [Q(i+offset, N) for i in chosen]
                coeffs = []
                for x in nodes:
                    c = Q(1)
                    for y in nodes:
                        if x != y:
                            c *= -y/(x-y)
                    coeffs.append(c)
                check("shifted nodes", sum(coeffs) == 1 and
                      sum(map(abs, coeffs)) <= Q((2*N)**(n-1), factorial(n-1)))
    # Binary simultaneous readings form a probability and preserve the
    # individual expectations. Endpoint probabilities 0 and 1 are included.
    for ps in product((Q(0), Q(1, 3), Q(1, 2), Q(1)), repeat=4):
        weights = {}
        for omega in product((0, 1), repeat=len(ps)):
            mass = Q(1)
            for p, bit in zip(ps, omega):
                mass *= p if bit else 1-p
            weights[omega] = mass
        check("binary readout norm", sum(weights.values()) == 1)
        for j, p in enumerate(ps):
            check("binary readout marginal", sum(
                v for k, v in weights.items() if k[j]) == p)
    # Fourier projection on Z/4Z, including repeated frequencies.
    roots = (1+0j, 1j, -1+0j, -1j)
    sq = lambda z: int(z.real)**2 + int(z.imag)**2
    for spec in combinations_with_replacement(range(4), 3):
        for chi in product(range(3), repeat=4):
            if not any(chi):
                continue
            coeff = (1+2j, -1+1j, 2-3j)
            # Arbitrary linear readout of filtered coordinates. The roots
            # have coordinates 0, 1, -1 and all intermediate coordinates
            # are small integers exactly represented by Python complex.
            lhs = sum(sq(sum(z*chi[(p-r) % 4] for p, z in zip(spec, coeff)))
                      for r in range(4))
            rhs = 0
            for s in range(4):
                fhat = sum(x*roots[(-s*t) % 4] for t, x in enumerate(chi))
                wave = sum(z*roots[(s*p) % 4] for p, z in zip(spec, coeff))
                rhs += sq(fhat)*sq(wave)
            check("spectral Plancherel", 4*lhs == rhs)
    # The order of compressing and exponentiating matters.
    for r in range(2, 101):
        check("compression order", Q(1, r) < (1+Q(1, r*r))/2)


def span_tests():
    # Independent description of the convolution by interval overlap.
    def kernel(S, t):
        if S == 0:
            return int(abs(t) <= Q(1, 2))
        lo = max(-S/2, t-Q(1, 2))
        hi = min(S/2, t+Q(1, 2))
        return max(0, hi-lo)/S

    for j in range(25):
        S = Q(j, 12)
        x, y = max(S-1, Q(0)), max(1-S, Q(0))
        for k in range(49):
            t = Q(k, 24)
            if S >= 1:
                check("long span kernel", 2*kernel(S, t) >= kernel(Q(1), t))
            if S > 0:
                # Integrate the two positive parts by their primitives.
                missed = sum(max(0, (S-1)/2+u)**2-max(0, (-S-1)/2+u)**2
                             for u in (t, -t))/(2*S)
            else:
                missed = max(0, t-Q(1, 2))
            check("averaged missed length", 0 <= missed <=
                  4*(x*x+t*t)*int(t >= y/2))
            if S >= 1:
                check("cosine filter moment bound", missed <= (x*x/4+t*t)/S)
            if S == 1:
                check("critical span moment bound", missed <= t*t/2)
            if t == 0 and S >= 1:
                check("quadratic onset", missed == x*x/(4*S))
        if S > 1:
            continue
        for b in (Q(0), Q(1, 2), Q(1), Q(7), Q(8), Q(25), Q(96), Q(150)):
            r = max(y, 1/(1+b))
            check("edge scale", 0 < r <= 1 and b*r <= 1+b*y and
                  r*r >= (1+b)**-2)
            n = int(b*y/8)
            check("sinc tail argument", n == 0 or b*y/(4*n) >= 2)
            for k in range(13):
                u = Q(k, 12)
                t = u*(1-r)
                check("inner kernel", kernel(1+r, t) <= 3*kernel(S, t))
                edge = 1-r+u*3*r/2
                inside = 1-r+u*r/4
                check("edge transport", kernel(1+r, edge) <= 3*r/2 and
                      kernel(S, inside) >= r/4 and
                      max(abs(inside-(1-r)), abs(inside-(1+r/2))) <= 2*r)
    check("edge divergence factor", 2*2**2*4 == 32 and Q(2, 9) > Q(1, 6))
    check("filter core lower bound", (1-Q(1, 96))**4*(1-Q(1, 24))**2 > Q(1, 2))
    for j in range(2, 61):
        # Choose L*d_R=j^2. Then T/L=1/j and T*d_R=j.
        for L in (Q(j*j), Q(j**3), Q(j**4)):
            d, T = j*j/L, L/j
            check("packet width scaling", d <= 1 and T*T*d == L and
                  T*d == j and 1/(T*d) == T/L)
    for j in range(2, 301):
        S = 1+Q(j, 2)
        check("subdivision coverage", S/2 <= 2*int(S/2) <= S)


def measured_returns():
    # Test (48a) on exact noncommuting rotations and rank-two cutoffs.
    # The two generators rotate (0,2) and (1,2); all three coordinates
    # have different roles before the final projection.
    for a, d in ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13))):
        I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        P = I[:2]+((0, 0, 0),)
        rots = [((a, 0, s*d), (0, 1, 0), (-s*d, 0, a)) for s in (-1, 1)]
        rots += [((1, 0, 0), (0, a, s*d), (0, -s*d, a)) for s in (-1, 1)]

        def tr(A):
            return tuple(zip(*A))

        def mm(A, B):
            return tuple(tuple(sum(x*y for x, y in zip(row, col))
                               for col in tr(B)) for row in A)

        def avg(mats):
            return tuple(tuple(sum(Q(t[i][j]) for t in mats)/len(mats)
                               for j in range(3)) for i in range(3))

        def trace(A):
            return sum(A[i][i] for i in range(3))

        check("noncommuting tests", mm(rots[0], rots[2]) !=
              mm(rots[2], rots[0]) and all(mm(tr(u), u) == I for u in rots))
        loss = avg([mm(mm(tr(u), P), u) for u in rots])
        rho = (1+a*a)/2
        check("average projection", loss ==
              ((rho, 0, 0), (0, rho, 0), (0, 0, d*d)))
        # rho may be smaller than d^2. The conditional inequality on the
        # full space uses max(rho,d^2), even when the vectors lie in ran P.
        H = P
        for m in range(1, 20):
            H = avg([mm(mm(P, mm(mm(u, H), tr(u))), P) for u in rots])
            check("iterated trace", trace(H) == 2*rho**m <=
                  2*max(rho, d*d)**m)
        for m in range(1, 5):
            total = Q(0)
            for word in product(rots, repeat=m):
                Z = P
                for U in word:
                    Z = mm(P, mm(U, Z))
                total += trace(mm(tr(Z), Z))
            check("explicit word trace", total/len(rots)**m == 2*rho**m)
    # Squared triangle bound for positive B0 in the proof of (48).
    for a, b, c, d, e in product(range(-2, 3), repeat=5):
        check("positive block comparison", (a*c+b*d+e)**2 <=
              2*(a*c+b*d)**2+2*e**2)
    check("grid margin", (2-Q(1, 8)-1)/2 > Q(1, 4))


def main():
    constants()
    geometry()
    graph_checks()
    fourth_moment()
    path_tests()
    spectral_tests()
    span_tests()
    measured_returns()
    for title, count in counts.items():
        print(f"{title:34s} {count:7d}")
    print(f"PASS: {sum(counts.values()):,} exact finite checks in {len(counts)} groups")
    print("No analytic estimate or eigenfunction limit was machine-certified.")


if __name__ == "__main__":
    main()

