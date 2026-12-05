"""Interpolate Table IV of Pachucki, Phys. Rev. A 82, 032509 (2010).

Ground-state clamped-nuclei H2 total energies in hartree versus separation
in bohr. Source: https://arxiv.org/pdf/1007.0322#page=12 .
"""

from math import fsum, prod


# Local subsets of Table IV, rounded to 12 decimal places.
CURVE = [
    (1.32, -1.173138736333),
    (1.34, -1.173734874958),
    (1.36, -1.174148498570),
    (1.38, -1.174391683632),
    (1.39, -1.174452917278),
    (1.40, -1.174475714220),
    (1.41, -1.174461370871),
    (1.42, -1.174411141239),
    (1.44, -1.174207836585),
    (1.46, -1.173875042749),
    (1.48, -1.173421418292),
    (1.50, -1.172855079579),
    (2.40, -1.102422606011),
    (2.50, -1.093938129956),
    (2.60, -1.085791237396),
    (2.70, -1.078028484184),
    (2.80, -1.070683233481),
    (2.90, -1.063778008806),
    (3.00, -1.057326268873),
    (3.10, -1.051333772268),
    (3.20, -1.045799661432),
    (3.30, -1.040717365351),
]


def interpolate(r, count, points):
    nodes = sorted(points, key=lambda pair: abs(pair[0] - r))[:count]
    return fsum(
        energy * prod((r - s) / (t - s) for s, _ in nodes if s != t)
        for t, energy in nodes
    )


if __name__ == "__main__":
    # Match the Angstrom-to-bohr convention of the PySCF 2.10 sweep.
    radii = [distance / 0.52917721092 for distance in (0.75, 1.50)]
    print("nodes,E_0.75_Eh,E_1.50_Eh,stretch_Eh,max_neighbor_holdout_error_Eh")
    for count in (4, 6, 8):
        a, b = (interpolate(r, count, CURVE) for r in radii)
        # Predict each of the two bracketing tabulated energies at each
        # geometry with its own value withheld.
        errors = []
        for r in radii:
            lower = max(point for point in CURVE if point[0] < r)
            upper = min(point for point in CURVE if point[0] > r)
            for point in (lower, upper):
                others = [other for other in CURVE if other != point]
                errors.append(abs(interpolate(point[0], count, others) - point[1]))
        print(f"{count},{a:.12f},{b:.12f},{b - a:.12f},{max(errors):.3e}")
