"""Proper-time integrals and an integer clock reader. Length and time units are r_s."""

from math import exp, fsum, log, sqrt


def shell_time(outer, energy, omega2, panels):
    """Equation (49), integrated from outer/2 to outer using Simpson's rule."""
    def rate(x):
        b = omega2(x)
        return b / sqrt(energy**2 - b * (1 - 1 / x))

    lo = outer / 2
    step = (outer - lo) / panels
    odd = fsum(rate(lo + i * step) for i in range(1, panels, 2))
    even = fsum(rate(lo + i * step) for i in range(2, panels, 2))
    return step * (rate(lo) + rate(outer) + 4 * odd + 2 * even) / 3


def log_shell_time(outer, energy, omega2, panels):
    """Two-point Gauss quadrature in u=log(outer/x), from the timelike norm."""
    step = log(2) / panels

    def rate(u):
        x = outer * exp(-u)
        b = omega2(x)
        radial_speed = sqrt((1 / x - 1) / b + (energy / b)**2)
        return x / radial_speed

    offset = step / (2 * sqrt(3))
    centers = ((i + 0.5) * step for i in range(panels))
    return step / 2 * fsum(rate(u - offset) + rate(u + offset) for u in centers)


def capture(t1, t2, ticks_per_unit, origin):
    """One clock, three readings; quantize cumulative elapsed time only once."""
    return [origin, origin + round(t1 * ticks_per_unit),
            origin + round((t1 + t2) * ticks_per_unit)]


def read_clock(stamps, targets, tolerance):
    """Only three integer readings and fixed bands are visible to the decoder."""
    t1 = stamps[1] - stamps[0]
    t2 = stamps[2] - stamps[1]
    if min(t1, t2) <= 0:
        return None, []
    ratio = t2 / t1
    return ratio, [name for name, target in targets.items() if abs(ratio - target) <= tolerance]
