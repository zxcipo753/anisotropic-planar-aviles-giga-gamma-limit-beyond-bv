#!/usr/bin/env python3
"""Offline checks for the anisotropic Aviles-Giga cell formula. Python 3.9+, standard library only.

Exact rational identities and finite combinatorial tests are separated from
floating point quadrature. No numerical test certifies a continuum limit.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import acos, atan2, cos, fsum, hypot, pi, sin, sqrt


def check(ok, item):
    if not ok:
        raise AssertionError(item)


def close(x, y, tol=2e-10):
    check(abs(x - y) <= tol * max(1, abs(x), abs(y)), (x, y, tol))


def atan_bounds(m):
    # Alternating series, strict bracket for atan(1/m).
    s = sum(Q((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(16))
    return s, s + Q(1, 33*m**33)


def exact_lattice():
    # Machin identity. (5+i)^4/(239+i) lies on the positive diagonal.
    a, b = 5, 1
    for _ in range(2):
        a, b = a*a-b*b, 2*a*b
    check(239*a+b == 239*b-a > 0, 'Machin angle')
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    lo, hi = 16*lo5-4*hi239, 16*hi5-4*lo239
    check(Q(31415926, 10**7) < lo < hi < Q(31415927, 10**7), 'pi')
    # The constant in int theta*cos^3 theta follows from
    # int sin=1, int sin^3=int_0^1 (1-t^2) dt.
    sin3 = 1-Q(1, 3)
    moment = -(1-sin3/3)
    check(moment == -Q(7, 9), 'angular moment')
    # Integral of the constant and linear terms of (26).
    check(8*Q(1, 3) == Q(8, 3), 'flat price')
    first = 8*(Q(1, 5)-Q(1, 6))
    second = -4*(Q(1, 3)+Q(1, 10)) + 6*moment
    check(first+second == -Q(92, 15) and 6*Q(1, 3) == 2, 'first variation')
    # Derivative from the moving seam Jacobian in (25).
    jac = Q(2, 3)*(-2+Q(9, 3)-Q(6, 5))
    check(jac == -Q(2, 15) and -6+jac == first+second, 'seam derivative')
    k = -Q(1, 10000)
    delta = k/(8-k)
    check(delta == -Q(1, 80001) and 8*delta/(1+delta) == k, 'delta')
    # Verify uniform rational majorants on |k|<=.01.
    h = Q(1, 100)
    check(-h/(8+h) == -Q(1, 801), 'quartic interval endpoint')
    den = 1-h/4
    ell2 = h/4*(2/den+h/4/den**2)
    check(ell2 < 1, 'positive curvature')
    check(Q(9, 16) < den**5, 'Taylor second derivative < 1')
    r1 = Q(1, 4)/(1-h/2)
    r2 = (1+h/2)*Q(1, 32)+Q(1, 16)
    check(max(r1, r2) < 1, 'geometric and square root remainders')
    remainder = Q(8, 3)*(2+(Q(1, 2)+h)**2+Q(1, 4)+Q(1, 4))
    majorant = Q(7361, 1000)
    check(remainder == Q(27601, 3750) < majorant, 'integrated remainder')
    diff_lo, diff_hi = 2*lo-Q(92, 15), 2*hi-Q(92, 15)
    slope = Q(149, 1000)
    check(diff_lo > slope, 'positive derivative')
    # The affine lower bound for the saving divided by |k| decreases
    # with |k|. Its minimum on the stated interval is at |k|=h.
    check(slope-majorant*h > Q(3, 40), 'uniform strict improvement')
    gap = -k*slope-majorant*k*k
    check(gap == Q(1482639, 10**11) > Q(147, 10**7), 'strict improvement')
    # Logarithmic slopes, Jacobian differentiation, rationalization and
    # the primitive of u^4/(1+u^2)^2 used in the B^2 integral.
    for j in range(1, 36):
        u = Q(j, 13)
        den = 1+u*u
        deriv = 1-Q(3, 2)/den+(1-u*u)/(2*den**2)
        check(deriv == u**4/den**2, 'primitive B^2')
        t = Q(j, 36)
        check(2*(1-t)**2-4*t*(1-t)-t == 2-9*t+6*t*t, 'seam Hessian')
        for s in (-h, k, Q(0), h):
            y = u*u
            A = y/(y+t)
            check((1-s*A/2)/(1-s*(1-A)/2) ==
                  (2*(y+t)-s*y)/(2*(y+t)-s*t), 'implicit ratio')
            check((1-s*t*t+s*s*t*t/4)-(1-s/2)**2*t*t == 1-t*t,
                  'rationalized graph')
            check(t/(2*(y+t)-s*t) < 1, 'log derivative')
            check(0 <= A*(1-A) <= Q(1, 4), 'angular fraction')
    # H=e^(-1/2), each tuple is e^i H^j after integrating in height.
    exps = [(1, -3), (-1, -3), (1, -1), (3, -3), (0, -1), (0, -3)]
    check(all(i-Q(j, 2) > 0 for i, j in exps), 'cutoff errors')
    check(1-Q(1, 2) > 0, 'scaled height')
    print('Exact lattice: derivative in (%.12f, %.12f)' %
          (float(diff_lo)-1e-12, float(diff_hi)+1e-12))
    print('Exact interval: (flat - competitor)/R > 3|k|/40 for -1/100 <= k < 0')
    print('Exact bound: (flat - competitor)/R > 0.0000147 for delta=-1/80001')


def exact_local_identities():
    # In two dimensions tr(H)^2 - |H|_Fr^2 = 2 det(H) for H symmetric.
    # Include both signs, singular matrices, and the full-rank example -I.
    matrices = 0
    for a, b, c in product(range(-4, 5), repeat=3):
        det = a*c-b*b
        trace_sq = (a+c)**2
        norm_sq = a*a+2*b*b+c*c
        check(trace_sq-norm_sq == 2*det, 'symmetric trace identity')
        if det >= 0:
            matrices += 1
            check(norm_sq <= trace_sq, 'semidefinite trace bound')
            check((norm_sq == trace_sq) == (det == 0), 'equality case')
        if (a, b, c) == (-1, 0, -1):
            check(norm_sq == 2 < trace_sq == 4, 'negative identity')
    check(matrices == 177, 'semidefinite matrix count')
    print('Exact trace bound: 177 semidefinite matrices including -I')
    # Vanishing diffuse entropy contraction with a symmetric Hessian,
    # the null direction of a cone and the smoothed min/max Hessian split.
    for a, b, c, x, y in product(range(-2, 3), repeat=5):
        mat = ((a, b), (b, c))
        skew = ((0, -x), (x, 0))
        check(sum(mat[i][j]*skew[j][i] for i in range(2) for j in range(2)) == 0,
              'skew derivative')
        # |H|^2 for rank-one Hessian (x,y) tensor (x,y).
        check(x**4+2*x*x*y*y+y**4 == (x*x+y*y)**2, 'rank one')
        check(x*(y*y)+y*(-x*y) == 0 and x*(-x*y)+y*x*x == 0, 'cone')
        # Frobenius norm of a rank-one joining term.
        l = Q(c+2, 4)
        check(l*a*a+(1-l)*b*b-(l*a+(1-l)*b)**2 == l*(1-l)*(a-b)**2,
              'mixing error')
    # Positive-part representation for piecewise linear quadrature in angle.
    rays = [(3, 1), (1, 2), (-1, 3), (-3, -1), (-1, -2), (1, -3)]
    for x, y, h in product(range(-3, 4), range(-3, 4), range(1, 4)):
        v, w = Q(x, h), Q(y, h)
        L = sum(max(0, a*v+b*w-1) for a, b in rays)
        charge = sum(max(0, a*x+b*y-h) for a, b in rays)
        check(h*L == charge, 'perspective')
        check(charge == sum(max(0, -a*x-b*y-h) for a, b in rays), 'opposite')
    # Half-open interval overlap for the squared increment formula.
    for i, j, h in product(range(7), range(7), range(1, 7)):
        length = len(set(range(i-h, i)) & set(range(j-h, j)))
        check(length == max(0, h-abs(i-j)), 'BV overlap')
    print('Exact local algebra: Hessian, mixing, perspective, symmetry, overlap')


@lru_cache(None)
def noncrossing(start, end):
    if start == end:
        return ((),)
    return tuple(((start, j),)+left+right
                 for j in range(start+1, end, 2)
                 for left in noncrossing(start+1, j)
                 for right in noncrossing(j+1, end))


def boundary_counts():
    examples = 0
    for n in range(1, 9):
        # A boundary arc i follows crossing i. Across a level chord (a,b)
        # the two sides glue the arcs (a,b-1) and (a-1,b).
        for matching in noncrossing(0, 2*n):
            par = list(range(2*n))

            def root(i):
                i %= 2*n
                while par[i] != i:
                    i = par[i]
                return i

            for a, b in matching:
                for i, j in ((a, b-1), (a-1, b)):
                    check((i-j) % 2 == 0, 'sign of the connected arcs')
                    par[root(i)] = root(j)
            check(len({root(i) for i in par}) == 1+n, 'two-color count')
            examples += 1
    check(examples == 2055, 'Catalan total')
    for n in range(1, 13):
        for bits in product((0, 1), repeat=n):
            crossings = sum(a != b for a, b in zip(bits, bits[1:]))
            # Runs touching either marked endpoint are already counted.
            forced = int(bits[0] != bits[-1])
            runs = [bits[0]] + [b for a, b in zip(bits, bits[1:]) if a != b]
            for sign in (0, 1):
                extra = runs[1:-1].count(sign)
                check(2*extra <= crossings-forced, 'unmarked arcs per sign')
            plus = sum(x == 1 and (not i or not bits[i-1]) for i, x in enumerate(bits))
            minus = crossings+1-plus
            check(max(plus-1, 0)+max(minus-1, 0) <= crossings, 'hole losses')
    print('Finite topology: 2055 noncrossing pairings; binary traces through length 12')


def gauss(n):
    # Build Gauss-Legendre nodes on [0,1], independently of the integrands.
    result = []
    for i in range(n):
        x = cos(pi*(i+0.75)/(n+0.5))
        for _ in range(16):
            p0, p1 = 1., x
            for j in range(2, n+1):
                p0, p1 = p1, ((2*j-1)*x*p1-(j-1)*p0)/j
            der = n*(x*p1-p0)/(x*x-1)
            step = p1/der
            x -= step
            if abs(step) < 2e-16:
                break
        result.append(((1+x)/2, 1/((1-x*x)*der*der)))
    close(fsum(w for t, w in result), 1.)
    return result


RULE = gauss(96)


def integrate(f, a, b):
    return (b-a)*fsum(w*f(a+(b-a)*t) for t, w in RULE)


def lattice(k):
    # Formula (26) and, independently, the wall price times the seam Jacobian
    # from differentiating the implicit quartic twice. b=sin(theta) makes
    # the square-root endpoint harmless.
    def sample(t):
        b, X = sin(t), cos(t)
        root = sqrt(1-k*b**4+k*k*b**4/4)
        x = X*sqrt((1+b*b)/(root+(1-k/2)*b*b))
        y = x*x+b*b
        close(y*y-k*x*x*b*b, 1)
        fx = 4*x*y-2*k*x*b*b
        fb = 4*b*y-2*k*b*x*x
        dx = -fb/fx
        d2x = -((4*y+8*x*x-2*k*b*b)*dx*dx
                 +2*(8-4*k)*x*b*dx+4*y+8*b*b-2*k*x*x)/fx
        check(d2x < 0, 'normal parameter is increasing')
        A = x*x/y
        ratio = (1-k*A/2)/(1-k*(1-A)/2)
        close(-x*dx, b*ratio)

        def wall(z):
            s = z*x
            f = sqrt((s*s+b*b)**2-k*s*s*b*b)
            # Factor 1-f to avoid loss of significance near the top.
            return (x*x-s*s)*(x*x+s*s+(2-k)*b*b)/(1+f)

        def reduced(z):
            B = (z*x)**2/((z*x)**2+b*b)
            return (1-k*B/2)/sqrt(1-k*B*(1-B))

        return (-4*x*d2x*X*integrate(wall, 0, 1),
                8*b*b*X*ratio*integrate(reduced, 0, 1))

    vals = [(w, sample(t*pi/2)) for t, w in RULE]
    return tuple(pi/2*fsum(w*v[j] for w, v in vals) for j in (0, 1))


def numerical_lattice():
    vals = {}
    for k in (0, -0.0001, 0.0001, -0.01, 0.01):
        a, b = lattice(k)
        close(a, b, 5e-9)
        vals[k] = a
    close(vals[0], 8/3)
    derivative = (vals[.0001]-vals[-.0001])/.0002
    close(derivative, 2*pi-92/15, 2e-8)

    def differentiated_wall(t):
        # First derivative at fixed seam projection, b=cos(t).
        return 2*cos(t)**2*(sin(t)-t*cos(t))/sin(t)**2

    wall_term = integrate(differentiated_wall, 0, pi/2)
    close(wall_term, 2*pi-6)
    close(wall_term-2/15, derivative, 2e-8)
    print('Quadrature: (25) and (26) agree; I/R=%.12f, d(I/R)/dk=%.10f' %
          (vals[-.0001], derivative))


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def unit(t):
    return cos(t), sin(t)


def neg(p):
    return -p[0], -p[1]


def rotate(p):
    return -p[1], p[0]


def turning_and_collar():
    # Tilted ellipses p^T A p=1 test ray vs polar angle, including b=0.
    count = 0
    for a, c, b in [(1., 0., 1.), (1.4, .48, .8), (.7, -.4, 2.1)]:
        def matrix(p):
            return a*p[0]+c*p[1], c*p[0]+b*p[1]

        def state(t):
            v = unit(t)
            r = 1/sqrt(dot(v, matrix(v)))
            return r*v[0], r*v[1]

        def V(t):
            return tuple(-.5*integrate(lambda s: rotate(state(s))[j], t, t+pi)
                         for j in (0, 1))

        def boundary(normal, p, v):
            phi = acos(max(-1, min(1, dot(normal, p)/hypot(*p))))
            return dot(normal, v)+phi*abs(dot(rotate(normal), p))

        def roots(p, l):
            aa, bb, cc = dot(l, matrix(l)), dot(l, matrix(p)), dot(p, matrix(p))-1
            d = sqrt(bb*bb-aa*cc)
            return (-bb-d)/aa, (-bb+d)/aa

        extent = sqrt(b/(a*b-c*c))
        Bvals = []
        for j in range(-39, 40):
            s = extent*j/40
            bot, top = [(s, r) for r in roots((s, 0), (0, 1))]
            Bt = boundary((0, 1), top, V(atan2(top[1], s)))
            Bb = boundary((0, 1), bot, V(atan2(bot[1], s)))
            check(Bt >= Bb-1e-12, 'outgoing branch dominates')
            Bvals.append(Bt)
        check(all(x+z >= 2*y-1e-12 for x, y, z in zip(Bvals, Bvals[1:], Bvals[2:])),
              'outgoing convexity')
        for s in (0., .24*extent, .8*extent):
            lo, hi = roots((s, 0), (0, 1))
            p, q = (s, lo), (s, hi)
            left = atan2(lo, s)
            right = atan2(hi, s)
            v, w = V(left), V(right)
            cap = integrate(lambda t: state(t)[0]-s, left, right)
            close(w[1]-v[1]-s*(right-left), cap)
            check(cap > 0, 'cap sign')
            for sign, grad in ((-1, p), (1, q)):
                ray = matrix(grad)
                k = min(.1, abs(ray[1])/(2+2*abs(ray[0])))
                tan = rotate(ray)
                for j in (-1, 1):
                    eta = 1e-6
                    base = (s+j*eta*k, grad[1]-sign*eta)
                    r1, r2 = roots(base, tan)
                    check(r1 < 0 < r2, 'two zigzag slopes')
                    for r in (r1, r2):
                        gg = (base[0]+r*tan[0], base[1]+r*tan[1])
                        close(dot(gg, matrix(gg)), 1.)
                    duty = r2/(r2-r1)
                    check(0 < duty < 1, 'period fractions')
                    close(duty*r1+(1-duty)*r2, 0.)
                    # If corrugated in the x direction when the ray is
                    # oblique, a root can escape the small neighborhood.
                    if abs(ray[0]) > .1:
                        hor = roots(base, (1, 0))
                        check(max(map(abs, hor)) > .1, 'oblique horizontal root')
            # Integrate formula (10) on the unit disk. Split at all
            # nonsmooth angular points of the boundary integrand.
            for convex in (True, False):
                total = 0.
                for i in range(2):
                    g, z = ((q, w) if (i == 0) == convex else (p, v))
                    t0 = atan2(g[1], g[0]) % pi
                    cuts = [i*pi, i*pi+t0, (i+1)*pi]

                    def integrand(t):
                        n = unit(t)
                        return dot(n, g)-boundary(n, g, z)

                    total += sum(integrate(integrand, x, y)
                                 for x, y in zip(cuts, cuts[1:]))
                nearest = hypot(s, max(lo, min(0, hi)))
                euler = nearest if convex else hypot(*p)+hypot(*q)-nearest
                close(2*pi*euler+total, (-2 if convex else 2)*cap, 3e-9)
                count += 1
    print('Geometry: %d signed disk turning integrals, cap, collar, top convexity' % count)



def tail_and_blocks():
    # The Euclidean comparison seam has jump 2*l/sqrt(l*l+4*t*t).
    # A primitive for its cube is 8*l*t/sqrt(l*l+4*t*t).
    for j in range(1, 33):
        size = 2**j
        length = Q(1, 8*j*j*size)
        check(size*length == Q(1, 8*j*j), 'summable cubic mass')
        check(size*length*j == Q(1, 8*j), 'harmonic variation lower bound')
        check(1/length >= 2**j, 'logarithmic factor')
        for t in (Q(0), length/2, length, Q(1, 2)):
            den2 = length**2+4*t*t
            check(8*length*(den2-4*t*t) == (2*length)**3, 'cube primitive')
            u = 4*length*length/den2
            v = min(1, (length/t)**2) if t else 1
            check(Q(4, 5)*v <= u <= 4*v, 'seam comparison')
    # At an extremal tangency p0 only the quadratic error in the
    # tangential component and first-order normal error enter the well.
    # r=1/H, q=(a*r,1+b*r^2) in dimensionless variables.
    for a, b, j in product(range(-3, 4), range(-3, 4), range(1, 6)):
        k, r = -Q(1, 10000), Q(1, 2**j)
        x, y = a*r, 1+b*r*r
        d = (a*a+2*b)+b*b*r*r
        quartic = (x*x+y*y)**2-k*x*x*y*y
        check(quartic-1 == r*r*(2*d+r*r*d*d-k*a*a*y*y), 'end correction')
    print('Exact tail and blocks: cutoff expansion, cubic and variation weights')


if __name__ == '__main__':
    exact_lattice()
    exact_local_identities()
    boundary_counts()
    numerical_lattice()
    turning_and_collar()
    tail_and_blocks()
    print('PASS. Analytic compactness, covering and recovery arguments require proof review.')
