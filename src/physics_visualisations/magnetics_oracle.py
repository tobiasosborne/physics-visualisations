"""Independent high-precision oracles for analytic annular current sources."""

from __future__ import annotations

from functools import lru_cache
from typing import Any

import mpmath


def _mp(value: float) -> mpmath.mpf:
    """Convert through decimal text instead of inheriting binary64 roundoff."""
    return mpmath.mpf(str(value))


def compact_midpoint_current_density_a_per_m2(source: dict[str, Any]) -> float:
    """Evaluate the frozen compact profile at its cross-section midpoint."""
    radial_width = source["outer_radius_m"] - source["inner_radius_m"]
    axial_width = source["axial_max_m"] - source["axial_min_m"]
    coefficient = source["normalization_coefficient"]
    return coefficient * source["current_a"] / (16.0 * radial_width * axial_width)


@lru_cache(maxsize=32)
def _compact_integrated_current(
    inner_radius_m: float,
    outer_radius_m: float,
    axial_min_m: float,
    axial_max_m: float,
    current_a: float,
    normalization_coefficient: float,
    decimal_digits: int,
) -> mpmath.mpf:
    with mpmath.workdps(decimal_digits):
        inner = _mp(inner_radius_m)
        outer = _mp(outer_radius_m)
        axial_min = _mp(axial_min_m)
        axial_max = _mp(axial_max_m)
        current = _mp(current_a)
        coefficient = _mp(normalization_coefficient)
        radial_width = outer - inner
        axial_width = axial_max - axial_min
        scale = coefficient * current / (radial_width**3 * axial_width**3)

        def magnitude(radius: mpmath.mpf, axial: mpmath.mpf) -> mpmath.mpf:
            return (
                scale
                * (radius - inner)
                * (outer - radius)
                * (axial - axial_min)
                * (axial_max - axial)
            )

        return +mpmath.quadgl(
            lambda axial: mpmath.quadgl(
                lambda radius: magnitude(radius, axial), [inner, outer]
            ),
            [axial_min, axial_max],
        )


@lru_cache(maxsize=32)
def _compact_bz(
    inner_radius_m: float,
    outer_radius_m: float,
    axial_min_m: float,
    axial_max_m: float,
    current_a: float,
    normalization_coefficient: float,
    permeability_h_per_m: float,
    z_m: float,
    decimal_digits: int,
) -> mpmath.mpf:
    with mpmath.workdps(decimal_digits):
        inner = _mp(inner_radius_m)
        outer = _mp(outer_radius_m)
        axial_min = _mp(axial_min_m)
        axial_max = _mp(axial_max_m)
        current = _mp(current_a)
        coefficient = _mp(normalization_coefficient)
        permeability = _mp(permeability_h_per_m)
        probe_z = _mp(z_m)
        radial_width = outer - inner
        axial_width = axial_max - axial_min
        scale = coefficient * current / (radial_width**3 * axial_width**3)

        def integrand(radius: mpmath.mpf, axial: mpmath.mpf) -> mpmath.mpf:
            magnitude = (
                scale
                * (radius - inner)
                * (outer - radius)
                * (axial - axial_min)
                * (axial_max - axial)
            )
            denominator = (radius**2 + (probe_z - axial) ** 2) ** mpmath.mpf("1.5")
            return magnitude * radius**2 / denominator

        integral = mpmath.quadgl(
            lambda axial: mpmath.quadgl(
                lambda radius: integrand(radius, axial), [inner, outer]
            ),
            [axial_min, axial_max],
        )
        return +(permeability / 2) * integral


def compact_source_audit(
    source: dict[str, Any], *, decimal_digits: int
) -> dict[str, Any]:
    """Numerically normalize the compact source without using MFEM or its mesh."""
    integrated = _compact_integrated_current(
        source["inner_radius_m"],
        source["outer_radius_m"],
        source["axial_min_m"],
        source["axial_max_m"],
        source["current_a"],
        source["normalization_coefficient"],
        decimal_digits,
    )
    with mpmath.workdps(decimal_digits):
        expected = _mp(source["current_a"])
        relative_error = abs(integrated - expected) / abs(expected)
        return {
            "profile": source["profile"],
            "normalization_coefficient": source["normalization_coefficient"],
            "oracle": "mpmath two-dimensional Gauss-Legendre quadrature",
            "mpmath_version": mpmath.__version__,
            "decimal_digits": decimal_digits,
            "integrated_current_a_decimal": mpmath.nstr(integrated, n=decimal_digits),
            "analytic_integrated_current_a": float(integrated),
            "integrated_current_relative_error": float(relative_error),
            "midpoint_current_density_a_per_m2": (
                compact_midpoint_current_density_a_per_m2(source)
            ),
            "divergence": (
                "zero analytically and distributionally: axisymmetric J_phi has "
                "no phi dependence and the compact profile vanishes on all four "
                "cross-section interfaces"
            ),
            "upstream_current_ring_used": False,
        }


def compact_analytic_bz_t(
    source: dict[str, Any],
    *,
    permeability_h_per_m: float,
    z_m: float,
    decimal_digits: int,
) -> float:
    """Evaluate the on-axis Biot-Savart integral at arbitrary precision."""
    return float(
        _compact_bz(
            source["inner_radius_m"],
            source["outer_radius_m"],
            source["axial_min_m"],
            source["axial_max_m"],
            source["current_a"],
            source["normalization_coefficient"],
            permeability_h_per_m,
            z_m,
            decimal_digits,
        )
    )


@lru_cache(maxsize=32)
def _compact_bz_segment_average(
    inner_radius_m: float,
    outer_radius_m: float,
    axial_min_m: float,
    axial_max_m: float,
    current_a: float,
    normalization_coefficient: float,
    permeability_h_per_m: float,
    center_z_m: float,
    segment_length_m: float,
    decimal_digits: int,
) -> mpmath.mpf:
    with mpmath.workdps(decimal_digits):
        inner = _mp(inner_radius_m)
        outer = _mp(outer_radius_m)
        axial_min = _mp(axial_min_m)
        axial_max = _mp(axial_max_m)
        current = _mp(current_a)
        coefficient = _mp(normalization_coefficient)
        permeability = _mp(permeability_h_per_m)
        center = _mp(center_z_m)
        length = _mp(segment_length_m)
        segment_min = center - length / 2
        segment_max = center + length / 2
        radial_width = outer - inner
        axial_width = axial_max - axial_min
        scale = coefficient * current / (radial_width**3 * axial_width**3)

        def integrand(radius: mpmath.mpf, axial: mpmath.mpf) -> mpmath.mpf:
            magnitude = (
                scale
                * (radius - inner)
                * (outer - radius)
                * (axial - axial_min)
                * (axial_max - axial)
            )

            def axial_primitive(probe_z: mpmath.mpf) -> mpmath.mpf:
                offset = probe_z - axial
                return offset / mpmath.sqrt(radius**2 + offset**2)

            averaged_kernel = (
                axial_primitive(segment_max) - axial_primitive(segment_min)
            ) / length
            return magnitude * averaged_kernel

        integral = mpmath.quadgl(
            lambda axial: mpmath.quadgl(
                lambda radius: integrand(radius, axial), [inner, outer]
            ),
            [axial_min, axial_max],
        )
        return +(permeability / 2) * integral


def compact_analytic_bz_segment_average_t(
    source: dict[str, Any],
    *,
    permeability_h_per_m: float,
    center_z_m: float,
    segment_length_m: float,
    decimal_digits: int,
) -> float:
    """Average on-axis Bz over a segment using an integrated Biot-Savart kernel."""
    return float(
        _compact_bz_segment_average(
            source["inner_radius_m"],
            source["outer_radius_m"],
            source["axial_min_m"],
            source["axial_max_m"],
            source["current_a"],
            source["normalization_coefficient"],
            permeability_h_per_m,
            center_z_m,
            segment_length_m,
            decimal_digits,
        )
    )
