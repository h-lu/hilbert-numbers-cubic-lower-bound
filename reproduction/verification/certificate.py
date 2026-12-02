"""Verify the degree-59 certificate with exact rational arithmetic (standard library)."""

import argparse
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path


DATA = Path(__file__).with_name("disks.tsv")
GRID = 10**60
RHO = Fraction(1, 10**42)
ETA = Fraction(1, 10**32)
DELTA = Fraction(1, 10**800)
BIAS = Fraction(1, 10**1000)
RADII = [Fraction(1, 10**k) for k in (24, 16, 8)]
SAMPLES = list(map(Fraction, ("6", "25/4", "13/2", "27/4", "7", "15/2", "8", "9")))
HEADER = "j\ti\tt\tk\tsign\tre_times_10^60\tim_times_10^60"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def powers(z, degree):
    """Successive powers of a Gaussian rational z, starting with 1."""
    x, y = z
    result = [(Fraction(1), Fraction(0))]
    for _ in range(degree):
        a, b = result[-1]
        result.append((a*x - b*y, a*y + b*x))
    return result


def pencil(t):
    def product(linear, constant):
        factors = [Fraction(1)]
        for radius in RADII:
            expanded = [Fraction(0)] * (len(factors) + 2)
            for i, a in enumerate(factors):
                expanded[i] += a * constant * radius**2
                expanded[i+1] += a * linear * radius
                expanded[i+2] += a
            factors = expanded
        return factors

    return [a - t*b for a, b in zip(product(-10, 4), product(-1, 1))]


def taylor(p, z):
    """Coefficients of p(z+v) in ascending order, as Gaussian rationals."""
    zp = powers(z, len(p) - 1)
    coefficients = []
    for k in range(len(p)):
        re = im = Fraction(0)
        for m in range(k, len(p)):
            factor = comb(m, k) * p[m]
            re += factor * zp[m-k][0]
            im += factor * zp[m-k][1]
        coefficients.append((re, im))
    return coefficients


def snap(z):
    return tuple(Fraction(round(a * GRID), GRID) for a in z)


def newton_center(p, radius, lam, sign):
    discriminant = 84 - 3*lam**2
    length = abs(discriminant)
    root = Fraction(isqrt(length.numerator * GRID**2 // length.denominator), GRID)
    factor = radius / (2 * (lam - 1))
    real = lam - 10 + (sign * root if discriminant > 0 else 0)
    imag = sign * root if discriminant < 0 else 0
    z = snap((factor * real, factor * imag))
    for _ in range(6):
        (a, b), (c, d) = taylor(p, z)[:2]
        norm = c*c + d*d
        require(norm > 0, "zero Newton divisor")
        z = snap((z[0] - (a*c + b*d)/norm, z[1] - (b*c - a*d)/norm))
    return z


def generate():
    lines = [HEADER]
    for j in range(1, 4):
        for i, s in enumerate(SAMPLES):
            t = 4**(3-j) * s
            p = pencil(t)
            for k, radius in enumerate(RADII, start=1):
                for sign in (-1, 1):
                    x, y = newton_center(p, radius, t / 4**(3-k), sign)
                    fields = (j, i, t, k, sign, int(GRID*x), int(GRID*y))
                    lines.append("\t".join(map(str, fields)))
    return "\n".join(lines) + "\n"


def read_disks(data):
    header, *rows = data.splitlines()
    require(header == HEADER, "disk header")
    disks = {}
    for row in rows:
        j, i, t, k, sign, x, y = row.split("\t")
        j, i, k, sign = map(int, (j, i, k, sign))
        require(1 <= j <= 3 and 0 <= i < 8 and 1 <= k <= 3 and sign in (-1, 1),
                "disk label")
        require(Fraction(t) == 4**(3-j) * SAMPLES[i], "unexpected pencil parameter")
        key = (j, i, k, sign)
        require(key not in disks, "duplicate disk label")
        disks[key] = (Fraction(int(x), GRID), Fraction(int(y), GRID))
    require(len(disks) == 144, "incomplete disk table")
    return disks


def l1(z):
    return abs(z[0]) + abs(z[1])


def sample(j, i, t, centers):
    """Verify six Rouché disks and bound the signed integral on the energy band."""
    p = pencil(t)
    require(len(p) == 7 and p[-1] == 1-t != 0, "sextic leading coefficient")
    mu = abs(1-t)
    trace = error = Fraction(0)
    inside = 0
    for index, z in enumerate(centers):
        x, y = z
        for a, b in centers[:index]:
            require(max(abs(x-a), abs(y-b)) > 2*RHO, "overlapping disks")
        coeff = taylor(p, z)
        rest = l1(coeff[0]) + sum(l1(coeff[m]) * RHO**m for m in range(2, 7))
        require(max(map(abs, coeff[1])) * RHO > rest, "one-root Rouche inequality")
        require(l1(z) + RHO < 1, "circle radius bound")
        offset = 2*x + x*x + y*y
        gap = abs(offset) - ETA - 2*(1 + l1(z))*RHO - RHO**2
        require(gap > 0, "disk can meet a sampled circle")
        mu *= gap / 4
        if offset < 0:
            inside += 1
            trace += powers(z, 36)[36][0]
            error += 36 * RHO * (l1(z) + RHO)**35
    require(inside == 2 + int(j > 1), "enclosed pencil root count")
    smoothing = 2 * 3**36 * 6 * abs(1-t) * 4**5 * DELTA**2 / mu**3
    scale = RADII[j-1]**36
    margin = ((-1)**i * trace - error - smoothing - 2*BIAS) / scale
    require(margin > Fraction(1, 10**7), "regularized endpoint margin")
    return margin, smoothing / scale


def energy_box(t, left, right):
    """Bisect the energy cubic in the variable v=(h-1)/eta on one branch."""
    def residual(v):
        return 165 + 155*(4*v**3 - 3*v) - 2*t

    sign_left = residual(left)
    require(sign_left * residual(right) < 0, "Chebyshev branch endpoints")
    for _ in range(80):
        mid = (left + right) / 2
        value = residual(mid)
        if value == 0:
            return mid, mid
        if value * sign_left > 0:
            left = mid
        else:
            right = mid
    return left, right


def verify(data):
    disks = read_disks(data)
    edges = list(map(Fraction, ("-1", "-1/2", "1/2", "1")))
    branches = [[], [], []]
    for j in range(1, 4):
        margins, smoothing = [], []
        for i, s in enumerate(SAMPLES):
            t = 4**(3-j) * s
            centers = [disks[j, i, k, sign] for k in range(1, 4) for sign in (-1, 1)]
            lower, allowance = sample(j, i, t, centers)
            margins.append(lower)
            smoothing.append(allowance)
            for branch, (a, b) in enumerate(zip(edges, edges[1:])):
                left, right = energy_box(t, a, b)
                require(a < left <= right < b, "energy strictly inside a monotone branch")
                branches[branch].append((left, right, t, j, (-1)**i))
        table_entry = (10**12 * min(margins)) // 1
        require(table_entry == (121726, 121725, 121724)[j-1], "manuscript margin table")
        require(max(smoothing) < Fraction(2, 10**414), "normalized smoothing allowance")
        print(f"j={j}: {2 + int(j > 1)} roots inside; floor(10^12 min margin) = {table_entry}")
    for branch in branches:
        ordered = sorted(branch)
        within, gaps = 0, []
        for previous, following in zip(ordered, ordered[1:]):
            _, right, t0, j0, sign0 = previous
            left, _, t1, j1, sign1 = following
            require(right < left and sign0*sign1 == -1, "energy order or sign alternation")
            if j0 == j1:
                within += 1
            else:
                gaps.append(tuple(sorted((t0, t1))))
        require(len(ordered) == 24 and within == 21 and sorted(gaps) == [(9, 24), (36, 96)],
                "branch bracket count")
    print("144 disjoint-per-pencil root disks; 72 energies; 63 + 6 = 69 open brackets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate, verify and write the disk table")
    mode.add_argument("--regenerate", action="store_true", help="recompute the centers and check the saved table")
    args = parser.parse_args()
    data = generate() if args.write or args.regenerate else DATA.read_text(encoding="ascii")
    verify(data)
    if args.write:
        DATA.write_bytes(data.encode("ascii"))
    elif args.regenerate:
        require(DATA.read_bytes() == data.encode("ascii"), "stored disk centers differ")
        print("Newton centers reproduced byte for byte")
