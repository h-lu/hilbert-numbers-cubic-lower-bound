"""Rational certificates for the degrees, radial ordering and finite example."""

from math import comb

from sympy import Poly, Rational, chebyshevt, expand, im, prod, re, symbols


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


w, x, s, v = symbols("w x s v", real=True)


def factors(variable, radii):
    a = prod(variable**2 - 10*r*variable + 4*r**2 for r in radii)
    b = prod(variable**2 - r*variable + r**2 for r in radii)
    return a, b


def local_quadratic():
    a, b = factors(w, [1])
    p = Poly(s*b - a, w)
    require(p.all_coeffs() == [s - 1, 10 - s, s - 4], "local pencil")
    require(p.discriminant().expand() == 84 - 3*s**2, "discriminant")
    q = (s - 1)*(s - 4)
    require(expand(2*q - (s-10)*q.diff(s)) == 15*s - 42, "phase derivative numerator")
    # theta(6)-theta(9) >= 7/(4 sqrt(10)) > 11/21 > pi/6.
    require(147**2 > 44**2 * 10, "phase sweep")


def limiting_phase_36():
    # The roots (s-1)u of the limiting quadratic have sum s-10
    # and product (s-1)(s-4). Their power sums have integral coefficients.
    total, product = Poly(s-10, s), Poly((s-1)*(s-4), s)
    previous, current = Poly(2, s), total
    for _ in range(2, 37):
        previous, current = current, total*current - product*previous
    require(current.eval(6) != 0 and current.eval(9) != 0, "phase endpoints")
    require(current.gcd(current.diff()).degree() == 0, "simple limiting zeros")
    require(current.count_roots(6, 9) == 7, "limiting phase at d=36")


def rescaled_products():
    n = 3
    tau, u = symbols("tau u")
    radii = [tau**(n+1-k) for k in range(1, n+1)]
    a, b = factors(w, radii)
    a0, b0 = factors(u, [1])
    for k, radius in enumerate(radii, start=1):
        order = 2*k*(n+1-k) + 2*sum(range(1, n-k+1))
        for j in range(1, n+1):
            t = 4**(n-j)*s
            polynomial = Poly((a-t*b).subs(w, radius*u), tau)
            require(min(power for (power,) in polynomial.monoms()) == order, "scale order")
            expected = u**(2*k-2)*(4**(n-k)*a0 - t*b0)
            require(expand(polynomial.nth(order)-expected) == 0, "scale limit")


def polar_equations():
    y, speed, eps, real_c, imag_c, nu = symbols("y S eps a b nu", real=True)
    h = x*x + y*y
    e = speed*(2*x - eps*(imag_c-nu*y))
    g = speed*(2*y - eps*(real_c+nu*x))
    q = x*real_c - y*imag_c + nu*h
    require(expand(-2*x*g + 2*y*e - 2*eps*speed*q) == 0, "energy equation")
    angular = speed*(2*h - eps*(x*imag_c + y*real_c))
    require(expand(x*e + y*g - angular) == 0, "angular equation")


def field_degree(n, extra):
    d = 12*n + extra
    a, b = (Poly(p, x) for p in factors(x - 1, [Rational(1, 9**k)
                                                 for k in range(1, n + 1)]))
    upper = 10*4**(n - 1)
    t = Poly((upper + 5)/Rational(2) + (upper - 5)/Rational(2)
             * chebyshevt(n, 5*(x**2 - 1)), x)
    require(t.LC() == (upper-5)*Rational(2)**(n-2)*5**n, "Chebyshev leading coefficient")
    p = a - t*b
    v = a.diff() - t*b.diff()
    clock = p**2 + Poly(1, x)
    # On y=0 the coefficient of dy, up to -epsilon, with nu=delta=1.
    coefficient = Poly((x - 1)**d, x)*v*p + Poly(x, x)*clock
    require(clock.degree() == 8*n, "clock degree")
    require(coefficient.degree() == 20*n + extra - 1, "field degree")
    require(coefficient.LC() == 2*n*t.LC()**2, "top coefficient")


def root_boxes(pencil, tolerance):
    """All roots of a rational polynomial, in certified rational boxes."""
    real_boxes, complex_boxes = pencil.intervals(all=True, eps=tolerance)
    for (left, right), multiplicity in real_boxes:
        yield (left, right, 0, 0), multiplicity
    for (corner, opposite), multiplicity in complex_boxes:
        left, right = sorted((re(corner), re(opposite)))
        bottom, top = sorted((im(corner), im(opposite)))
        yield (left, right, bottom, top), multiplicity


def real_power_bounds(box, d):
    left, right, bottom, top = box
    cx = (left + right)*Rational(1, 2)
    cy = (bottom + top)*Rational(1, 2)
    radius = (right - left + top - bottom)*Rational(1, 2)
    center_value = sum((-1)**(k//2)*comb(d, k)*cx**(d-k)*cy**k
                       for k in range(0, d + 1, 2))
    error = d * (abs(cx) + abs(cy) + radius)**(d - 1) * radius
    return center_value - error, center_value + error


def sample_margin(pencil, t, d, eta, delta, bias_cap, expected, inside_count):
    # The polynomial variable here is w=z-1. Test the full circle in z.
    degree = pencil.degree()
    mu = abs(1 - t)
    lower = upper = 0
    total = inside = 0
    for box, multiplicity in root_boxes(pencil, Rational(1, 10**42)):
        left, right, bottom, top = box
        bound = max(abs(left), abs(right)) + max(abs(bottom), abs(top))
        require(bound < 1, "root too far for the circle gap bound")
        # 2*Re(w) + |w|^2 is |z|^2-1.
        if 2*right + bound**2 < -eta:
            gap = -eta - (2*right + bound**2)
            term_lower, term_upper = real_power_bounds(box, d)
            lower += multiplicity * term_lower
            upper += multiplicity * term_upper
            inside += multiplicity
        else:
            gap = 2*left - eta
        require(gap > 0, "could not classify a root on the full radial band")
        # |z_root|+sqrt(h) < 4, hence |z-z_root| >= gap/4 on the circle.
        mu *= (gap/4)**multiplicity
        total += multiplicity
    require(total == degree and inside == inside_count, "root accounting")
    require(pencil.LC() == 1 - t, "leading factor of the pencil")
    # Integral normalized by 2*pi. Relative to delta=0, the pointwise
    # integrand error is at most |U P_z| delta^2 / mu^3 before the arc length.
    smoothing = 2 * 3**d * abs(1-t) * degree * 4**(degree-1) * delta**2 / mu**3
    signed_lower = lower if expected > 0 else -upper
    return signed_lower - smoothing - 2*bias_cap


def finite_field():
    n, d = 3, 36
    tau = Rational(1, 10**8)
    eta = Rational(1, 10**32)
    delta = Rational(1, 10**800)
    bias_cap = Rational(1, 10**1000)
    a, b = (Poly(p, w) for p in factors(w, [tau**k for k in range(n, 0, -1)]))
    samples = [6, Rational(25, 4), Rational(13, 2), Rational(27, 4),
               7, Rational(15, 2), 8, 9]
    upper = 10*4**(n - 1)
    fold = Poly(Rational(upper + 5, 2) + Rational(upper - 5, 2)*chebyshevt(n, v), v)
    edges = [-1, Rational(-1, 2), Rational(1, 2), 1]
    branches = [[] for _ in range(n)]
    for j in range(1, n + 1):
        for index, sample in enumerate(samples):
            t = 4**(n - j)*sample
            require(5 < t < upper, "Chebyshev range")
            margin = sample_margin(a - t*b, t, d, eta, delta, bias_cap,
                                   (-1)**index, 2 + int(j > 1))
            require(margin > Rational(1, 10**7) * tau**((n+1-j)*d),
                    "regularized endpoint sign and normalized margin")
            # Isolate the actual normalized energies v=(h-1)/eta as well.
            energies = (fold - t).intervals(eps=Rational(1, 10**12))
            require(len(energies) == n, "radial covering count")
            for branch, ((left, right), multiplicity) in enumerate(energies):
                require(multiplicity == 1 and edges[branch] < left <= right < edges[branch+1],
                        "sample must be inside a monotone branch")
                branches[branch].append((left, right, j, t, (-1)**index))
    within = across = 0
    for branch_samples in branches:
        ordered = sorted(branch_samples)
        require(len(ordered) == 24, "complete branch")
        within_branch = 0
        gaps = []
        for previous, following in zip(ordered, ordered[1:]):
            _, right, group0, t0, sign0 = previous
            left, _, group1, t1, sign1 = following
            require(right < left, "radial sample separation")
            require(sign0*sign1 == -1, "opposite certified signs")
            if group0 == group1:
                within_branch += 1
            else:
                gaps.append(tuple(sorted((t0, t1))))
        require(within_branch == 21 and sorted(gaps) == [(9, 24), (36, 96)],
                "within-window and between-window brackets on this branch")
        within += within_branch
        across += len(gaps)
    require((within, across, within+across) == (63, 6, 69), "disjoint bracket count")
    print(f"degree 59: 24 full pencil root isolations, 72 radial samples, "
          f"{within} within-window + {across} between-window = {within+across} brackets")
    print("each signed integral divided by r_j^36 exceeds 10^-7 "
          "after smoothing and any allowed bias")


def degree_comparisons():
    D = 59
    counts = ((D+1)*(D+3)//8-1, (D-1)**2//2, (D+2)*(D-1)//2,
              (D*D+5*D-26)//2, D*D-2)
    require(counts == (464, 1682, 1769, 1875, 3479), "degree-59 historical counts")
    # Bound each degree block at its upper endpoint. Positive coefficients
    # after a shift prove the inequalities for every larger block.
    n = 103+x
    top = 20*n+18
    require(all(c > 0 for c in Poly(4*n**3 - (top**2+5*top-14), x).all_coeffs()),
            "integer comparison with the first four bounds for D>=2059")
    n = 202+x
    top = 20*n+18
    require(all(c > 0 for c in Poly(2*n**3 - top**2 + 2, x).all_coeffs()),
            "integer comparison with the logarithmic-center bound for D>=4039")
    require(2*((2058+1)//20)**3 <= (2058**2+5*2058-14)//2, "last even Otrokov exception")
    require(2*((4038+1)//20)**3 <= 4038**2-2, "last logarithmic-center exception")
    print("degree 59 historical counts:", *counts)
    print("uniform strict integer comparisons at D>=2059 and D>=4039 verified")


if __name__ == "__main__":
    local_quadratic()
    degree_comparisons()
    limiting_phase_36()
    rescaled_products()
    polar_equations()
    for size in (1, 2, 3):
        for remainder in (0, 1, 19):
            field_degree(size, remainder)
    print("local limits, phase derivative, seven simple limiting zeros at d=36, "
          "polar equations and nine exact field degrees verified")
    finite_field()
