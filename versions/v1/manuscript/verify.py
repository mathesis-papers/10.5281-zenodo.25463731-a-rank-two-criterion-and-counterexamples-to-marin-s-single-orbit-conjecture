#!/usr/bin/env python3
from collections import Counter
from itertools import combinations, permutations, product


SEED = (10, 9, 5, 4, 2, 1, 0)
DELTA = tuple(range(6, -1, -1))


def sign(sequence):
    inversions = sum(left > right for left, right in combinations(sequence, 2))
    return (-1) ** inversions


def alternant(exponents, t=3):
    """Return the Laurent coefficients after division by the frozen Fourier determinant."""
    coefficients = Counter()
    for frozen in combinations(range(len(exponents)), t):
        residues = tuple(exponents[column] % t for column in frozen)
        if len(set(residues)) != t:
            continue
        remaining = tuple(column for column in range(len(exponents)) if column not in frozen)
        for free in permutations(remaining):
            first, inverse_first, second, inverse_second = (exponents[col] for col in free)
            point = (first - inverse_first, second - inverse_second)
            coefficients[point] += sign(frozen + free) * sign(residues)
    return {point: coeff for point, coeff in coefficients.items() if coeff}


def convolve(first, second):
    coefficients = Counter()
    for (left_x, left_y), left_coeff in first.items():
        for (right_x, right_y), right_coeff in second.items():
            coefficients[left_x + right_x, left_y + right_y] += left_coeff * right_coeff
    return {point: coeff for point, coeff in coefficients.items() if coeff}


def orbit(point):
    return {
        (first_sign * first, second_sign * second)
        for first, second in permutations(point)
        for first_sign, second_sign in product((-1, 1), repeat=2)
    }


def hull(points):
    def half(ordered):
        chain = []
        for point in ordered:
            while len(chain) > 1:
                start, end = chain[-2:]
                cross = ((end[0] - start[0]) * (point[1] - start[1])
                         - (end[1] - start[1]) * (point[0] - start[0]))
                if cross > 0:
                    break
                chain.pop()
            chain.append(point)
        return chain[:-1]

    ordered = sorted(points)
    return set(half(ordered) + half(reversed(ordered)))


def support(points, direction):
    return max(sum(coordinate * weight for coordinate, weight in zip(point, direction))
               for point in points)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def test_hulls(t, limit):
    count = examples = 0
    for seq in combinations(range(1, limit + 1), t + 3):
        beta = seq[::-1] + (0,)
        groups = [[b for b in beta if b % t == a] for a in range(t)]
        pairs = [p for g in groups for p in zip(g, g[1:])]
        if not all(groups) or len(set(map(sum, pairs))) != 4:
            continue
        choices = {}
        for pos in combinations(range(4), 2):
            hi = sorted((pairs[i][0] for i in pos), reverse=True)
            lo = sorted(pairs[i][1] for i in range(4) if i not in pos)
            choices[pos] = tuple(x - y for x, y in zip(hi, lo))
        # Only assignments with positives before negatives in each residue
        # give actual free columns. Use all valid deletions for the raw hull.
        raw = set()
        for frozen in product(*groups):
            a, b, c, d = (e for e in beta if e not in frozen)
            raw.update(orbit((a-d, b-c)))
        coeff = alternant(beta, t)
        vertices = hull(coeff)
        require(hull(raw) == vertices, "Numerator hull")
        require(all(abs(coeff[x]) == 1 for x in vertices), "Vertex coefficients")
        top = max(choices.values(), key=sum)
        single = max(p[0] for p in choices.values()) == top[0]
        require(single == (vertices == orbit(top)), "Orbit criterion")
        examples += int(not single)
        count += 1
    print(f"t={t}, beta_1 <= {limit}, all classes present and sums distinct, "
          f"{count} hulls verified, {examples} with multiple vertex orbits.")


def main():
    for t in range(2, 6):
        test_hulls(t, 12)
    expected_table = (
        ((4, 1), (5, 3), (10, 1), (10, 4), (10, 2), (10, 1)),
        ((8, 2), (8, 1), (9, 7), (9, 4), (8, 5), (6, 4)),
    )
    for deleted_zero, row in zip((9, 0), expected_table):
        for (deleted_one, deleted_two), expected in zip(product((10, 4, 1), (5, 2)), row):
            outer_hi, inner_hi, inner_lo, outer_lo = (
                exponent for exponent in SEED
                if exponent not in (deleted_zero, deleted_one, deleted_two)
            )
            require((outer_hi - outer_lo, inner_hi - inner_lo) == expected, "Table entry")
    print("All 12 entries of the residue-triple table agree.")

    numerator = alternant(SEED)
    denominator = alternant(DELTA)
    seed_quotient = {
        point: coefficient
        for representative, coefficient in (
            ((4, 0), 1), ((3, 3), 1), ((3, 1), 2), ((3, 0), 1),
            ((2, 2), 3), ((2, 0), 4), ((1, 1), 6), ((0, 0), 10),
        )
        for point in orbit(representative)
    }
    require(convolve(seed_quotient, denominator) == numerator, "Seed alternant identity")
    require(len(seed_quotient) == 33, "Seed support size")
    require(hull(seed_quotient) == orbit((4, 0)) | orbit((3, 3)), "Seed quotient hull")
    require(hull(denominator) == orbit((6, 4)), "Denominator hull")
    require(hull(numerator) == orbit((10, 4)) | orbit((9, 7)), "Seed numerator hull")
    print("Seed quotient: 33 nonzero coefficients; exact alternant identity and all three hulls agree.")

    directions = ((1, 0), (4, 1), (3, 1), (2, 1), (1, 1))
    for scale in (1, 2, 3, 4, 7):
        scaled = alternant(tuple(scale * exponent for exponent in SEED))
        if scale % 3 == 0:
            require(scaled == {}, "Zero numerator")
            print(f"s={scale}: numerator is zero.")
            continue
        factor = 1 if scale % 3 == 1 else -1
        require(scaled == {(scale * x, scale * y): factor * c for (x, y), c in numerator.items()},
                "Numerator dilation")
        first = (10 * scale - 6, 4 * scale - 4)
        second = (9 * scale - 6, 7 * scale - 4)
        for direction in directions:
            actual = support(scaled, direction) - support(denominator, direction)
            require(actual == support((first, second), direction), "Sampled support value")
        print(f"s={scale}: exact numerator dilation and 5 support values agree with {first}, {second}.")
    print("The uniform family is covered by the written proof in the scaling corollary.")


if __name__ == "__main__":
    main()
