"""Cross-read complete archived paths at two intervention settings."""
import numpy as np


def left_work(coordinates, forces, thermal_energy):
    """Work per path using the pre-step force and the realized displacement.

    Time and coordinate are the last two axes. Supply every integrator step,
    including the initial position; the caller evaluates forces on the
    archived pre-step states (including memory) and supplies post-reflection
    positions. No counterfactual coordinate or memory update is performed here.
    """
    q = np.asarray(coordinates, dtype=float)
    f = np.asarray(forces, dtype=float)
    if q.ndim < 2 or q.shape[-2] < 2 or q.shape[-1] < 1:
        raise ValueError("expected at least two complete states on each path")
    if f.shape != q[..., :-1, :].shape:
        raise ValueError("expected one vector at the beginning of every step")
    if not np.isfinite(thermal_energy) or thermal_energy <= 0:
        raise ValueError("thermal_energy must be finite and positive")
    if not np.isfinite(q).all() or not np.isfinite(f).all():
        raise ValueError("non-finite force or coordinate")
    return np.sum(f * np.diff(q, axis=-2), axis=(-2, -1)) / thermal_energy


def crossed_response(actions, u_low, u_high):
    """Split a secant into readout and path terms for EACH paired observation.

    actions[i,j,...] uses force setting i on the full path generated at j;
    index 0 is low, 1 is high. Additional axes keep all paired cluster IDs.
    """
    a = np.asarray(actions, dtype=float)
    if a.shape[:2] != (2, 2) or not np.isfinite(a).all():
        raise ValueError("expected four finite matched action arrays")
    gap = u_high - u_low
    if not np.isfinite(gap) or gap <= 0:
        raise ValueError("need two ordered, distinct intervention settings")
    read = ((a[1, 1] - a[0, 1]) + (a[1, 0] - a[0, 0])) / (2 * gap)
    path = ((a[1, 1] - a[1, 0]) + (a[0, 1] - a[0, 0])) / (2 * gap)
    return {"total": (a[1, 1] - a[0, 0]) / gap, "read": read, "path": path}
