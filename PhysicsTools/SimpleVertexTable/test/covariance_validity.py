"""Exact PSD contract for serialized float32 symmetric 3x3 covariance values."""

import math
import struct
from fractions import Fraction


def _sum_sign(terms):
    total = Fraction(0)
    for sign, factors, coefficient in terms:
        product = Fraction(coefficient)
        for value in factors:
            product *= Fraction.from_float(float(value))
        total += sign * product
    return (total > 0) - (total < 0)


def covariance_is_psd(values):
    """Check xx,xy,xz,yy,yz,zz exactly as the float values ROOT persists."""
    if len(values) != 6:
        return False
    xx, xy, xz, yy, yz, zz = (float(value) for value in values)
    if not all(math.isfinite(value) for value in (xx, xy, xz, yy, yz, zz)):
        return False
    if xx < 0.0 or yy < 0.0 or zz < 0.0:
        return False
    if (_sum_sign(((+1, (xx, yy), 1), (-1, (xy, xy), 1))) < 0 or
            _sum_sign(((+1, (xx, zz), 1), (-1, (xz, xz), 1))) < 0 or
            _sum_sign(((+1, (yy, zz), 1), (-1, (yz, yz), 1))) < 0):
        return False
    return _sum_sign(((+1, (xx, yy, zz), 1),
                      (+1, (xy, xz, yz), 2),
                      (-1, (xx, yz, yz), 1),
                      (-1, (yy, xz, xz), 1),
                      (-1, (zz, xy, xy), 1))) >= 0


def _float32(value):
    return struct.unpack("=f", struct.pack("=f", value))[0]


def _previous_scale_tolerant_predicate(values):
    xx, xy, xz, yy, yz, zz = values
    scale = max(abs(xx), abs(yy), abs(zz), 1.0e-30)
    tolerance2 = 1.0e-10 * scale * scale
    tolerance3 = tolerance2 * scale
    minors = (xx * yy - xy * xy, xx * zz - xz * xz, yy * zz - yz * yz)
    determinant = (xx * yy * zz + 2.0 * xy * xz * yz - xx * yz * yz -
                   yy * xz * xz - zz * xy * xy)
    return (xx >= 0.0 and yy >= 0.0 and zz >= 0.0 and
            all(value >= -tolerance2 for value in minors) and determinant >= -tolerance3)


def run_regression_cases():
    # Nearly singular but positive definite: (1-rho)(1+rho) is small and
    # positive, with a separate small positive z eigenvalue.
    rho = _float32(1.0 - 2.0 ** -20)
    nearly_singular = (1.0, rho, 0.0, 1.0, 0.0, _float32(2.0 ** -40))
    assert covariance_is_psd(nearly_singular)

    # Rotated float32 covariance with eigenvalues approximately
    # (-1.57e-6, 2, 1170). The old scale^3 determinant tolerance accepted it.
    old_tolerance_false_positive = tuple(map(_float32, (
        10.93214035, 9.56068802, 110.98691559,
        9.20686626, 92.45802307, 1151.86096191)))
    assert _previous_scale_tolerant_predicate(old_tolerance_false_positive)
    assert not covariance_is_psd(old_tolerance_false_positive)

    indefinite_2d = (2.0, 3.0, 0.0, 2.0, 0.0, 1.0)
    assert not covariance_is_psd(indefinite_2d)

    well_conditioned = (4.0, 0.25, -0.125, 3.0, 0.2, 2.0)
    assert covariance_is_psd(well_conditioned)


if __name__ == "__main__":
    run_regression_cases()
    print("Covariance PSD regression cases passed")
