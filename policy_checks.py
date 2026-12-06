"""Independent rational checks of the Table 2 clocks and two strict bounds.

This deliberately does not import the original verifier or duplicate its
incidence calculation, inverse allowances, or whole-ray argument.
"""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def log_upper(x):
    """Rational upper bound for log(1+x), using 32 positive atanh terms."""
    require(x >= 0, "Negative logarithm argument increment")
    v = x / (2 + x)
    power, total = v, Q(0)
    for k in range(32):
        total += 2 * power / (2 * k + 1)
        power *= v * v
    # power is now v**65; each remaining denominator is at least 65.
    return total + 2 * power / (65 * (1 - v * v))


def check(path):
    data = json.loads(path.read_text())
    require(data['parameters'] == ['175', '6', '4', '2', '11', '0'],
            "This post-check covers only the published four-region policy")
    require(len(data['rows']) == 4, "Expected four regions")
    T, A, C, m, _, _ = map(Q, data['parameters'])
    K, phi, tau = C - 1, 1 + (C - 1) / T, 1 - m / T
    charge = Q(data['exception_charge'])
    require(charge == Q(1619, 1000), "Unexpected exceptional-set charge")
    expected_floors = (103434, 40121, 128707, 325132)
    for region, (row, expected) in enumerate(zip(data['rows'], expected_floors), 1):
        L, U, b0, b1 = map(Q, row['rectangle'])
        z, e, omega = map(Q, row['policy'])
        qp, qm = 1 + max(0, -b0) / T, 1 - max(0, b1) / T
        P = 1 + (U + b1) / T
        credit = (qm + (1 - U / T) / 2) / phi
        ell = 1 + Q(1, row['sd'])
        E = (1 - ((A - credit) * ell - C) / T) / ell - Q(1, 2)
        D = min(Q(998, 1000), E * (T + 2*K) / (row['sd'] + P + (T + K)*E)
                - Q(1, 50000))
        bad, f = charge * e, z - charge * e
        beta = 1 - f + omega * (D / qp - (1 - f))
        require(0 < D < qm < 1 and 1-f <= beta < D/qp,
                f"Region {region}: strict D or beta bound failed")

        a, X, Y = qm * (1-f), tau * (K+L), tau * (K + e*T + (1-e)*b0)
        require(X > qp and Y > 0 and len(row['allowances']) == 2,
                f"Region {region}: invalid clock domain")
        rho = qp / (X-qp)
        slacks = []
        for i, (_, ceiling, theta) in enumerate(row['allowances']):
            u = bad + Q(theta) * f
            slope = tau * rho / (1 + rho*u)
            missed = max(0, Q(ceiling) - i*a)
            require(0 <= missed < Y, f"Region {region}: invalid missed mass")
            Jz = (3/T + tau*log_upper(rho*u) + slope*(z-u)
                  + tau*log_upper(missed/(Y-missed)))
            slacks.append(Q(1, 3) - Jz)
        least = min(slacks)
        scaled = least * 10**9
        floor = scaled.numerator // scaled.denominator
        require(least > 0 and floor == expected and scaled > floor,
                f"Region {region}: Table 2 clock floor mismatch")
        print(f"Region {region}: D < qminus; beta < D/qplus; "
              f"clock slack > {floor}/10^9 (floor checked exactly).", flush=True)


if __name__ == '__main__':
    check(Path(sys.argv[1]))
