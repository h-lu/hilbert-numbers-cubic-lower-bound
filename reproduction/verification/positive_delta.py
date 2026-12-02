"""Independent contour evaluation at positive delta, using FLINT complex balls.

The polynomial p uses the variable w=z-1. On the physical circle,
conjugate(w)=(h-1-w)/(1+w). Reflecting p across this circle gives the
regularized rational differential used below. All comparisons are strict
interval comparisons, including those that classify its poles.
"""

from flint import acb, acb_poly, arb, ctx, fmpq


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def energy_residual(v, t):
    return 155*(4*v**3 - 3*v) + 165 - 2*t


def circle_integral(w, p, h_offset, delta_squared):
    reflected = sum((p[k]*(h_offset-w)**k*(1+w)**(6-k) for k in range(7)),
                    acb_poly([]))
    denominator = p*reflected + delta_squared*(1+w)**6
    derivative = denominator.derivative()
    dp = p.derivative()
    poles = denominator.roots(tol=arb(2)**-3600, maxprec=7000)
    require(len(poles) == denominator.degree() == 12, "incomplete set of poles")
    enclosed = []
    for index, root in enumerate(poles):
        require(all(not root.overlaps(other) for other in poles[:index]),
                "overlapping isolated poles")
        slope = derivative(root)
        require(not slope.contains(0), "pole simplicity")
        # At a zero of K away from -1 the identity for K forces p^sharp != 0.
        require(not (1+root).contains(0) and not root.contains(0)
                and not dp(root).contains(0), "numerator at a denominator root")
        x, y = root.real, root.imag
        gap = 2*x + x*x + y*y - h_offset
        require(gap < 0 or gap > 0, "pole enclosure touches the circle")
        if gap < 0:
            enclosed.append(root**36 * dp(root) * reflected(root) / slope)
    require(len(enclosed) == 6, "enclosed pole count")
    return sum(enclosed, acb(0)).real


def main():
    ctx.prec = 7000
    phase_6 = 36*(-2/arb(10).sqrt()).acos()/arb.pi()
    phase_9 = 36*(-1/(4*arb(10).sqrt())).acos()/arb.pi()
    require(arb("25.84") < phase_6 < arb("25.85") and
            arb("18.90") < phase_9 < arb("18.91"), "limiting phase endpoints")
    w = acb_poly([0, 1])
    radii = [arb(10)**(-k) for k in (24, 16, 8)]
    eta = arb(10)**-32
    delta_squared = arb(10)**-1600
    bias_cap = arb(10)**-1000
    a, b = acb_poly([1]), acb_poly([1])
    for r in radii:
        a *= w*w - 10*r*w + 4*r*r
        b *= w*w - r*w + r*r
    samples = [6, fmpq(25, 4), fmpq(13, 2), fmpq(27, 4), 7, fmpq(15, 2), 8, 9]
    inputs = sorted(4**k * fmpq(sample) for k in range(3) for sample in samples)
    edges = [-1, arb(-1)/2, arb(1)/2, 1]
    radial_branches = [[], [], []]
    for j, radius in enumerate(radii, start=1):
        for index, sample in enumerate(samples):
            t = 4**(3-j)*fmpq(sample)
            angle = arb((2*t-165)/155).acos()
            pencil = a - arb(t)*b
            for branch in range(3):
                v = ((angle + 2*branch*arb.pi())/3).cos()
                # Exact dyadic endpoints bracket a root, even when interval
                # evaluation of the polynomial itself would be inconclusive.
                mid, rad = v.mid().fmpq(), v.rad().fmpq()
                require(energy_residual(mid-rad, t)*energy_residual(mid+rad, t) < 0,
                        "energy endpoints must straddle a Chebyshev root")
                integral = circle_integral(w, pencil, eta*v, delta_squared)
                require((-1)**index * integral - 2*bias_cap > arb("1e-7") * radius**36,
                        f"regularized integral at group {j}, sample {index}, branch {branch}")
                where = [k for k in range(3) if edges[k] < v < edges[k+1]]
                require(len(where) == 1, "preimage strictly inside one monotonicity interval")
                radial_branches[where[0]].append((v, t, 1 if integral > 0 else -1))
        print(f"group {j}: 24 positive-delta integrals, signed margin > 10^-7 r_j^36")
    for entries in radial_branches:
        ordered = sorted(entries, key=lambda entry: entry[0].mid())
        require(sorted(t for _, t, _ in ordered) == inputs, "one preimage per sampled input")
        for (v0, _, sign0), (v1, _, sign1) in zip(ordered, ordered[1:]):
            require(v0 < v1 and sign0*sign1 == -1, "ordered opposite-sign enclosures")
    print("72 positive-delta energies, 23 disjoint open brackets per branch, 69 in all")


if __name__ == "__main__":
    main()
