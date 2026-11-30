"""Test one complex unitary matrix in Q05 site order. See PROTOCOL.md."""
import argparse
import json
from pathlib import Path

import numpy as np


def sector_frames(packet):
    frames = []
    for name in ('clean_basis', 'bond_basis'):
        basis_b = np.asarray(packet['sudden_bond_change'][name], dtype=float).T
        basis = np.vstack((np.zeros((packet['n_A'], basis_b.shape[1])), basis_b))
        frames.append(np.linalg.qr(basis, mode='reduced')[0])
    return frames


def evaluate(u, v, w, tolerance):
    """Columns of v,w are orthonormal frames obtained from the published Q05 packet."""
    if not np.isfinite(tolerance) or not 0 < tolerance < 1:
        raise ValueError('tolerance must be finite and between zero and one')
    n = v.shape[0]
    if u.shape != (n, n) or u.dtype.kind not in 'ifcu' or not np.isfinite(u).all():
        raise ValueError(f'expected a finite numeric {n} by {n} matrix')
    u = u.astype(np.complex128)
    with np.errstate(over='ignore', invalid='ignore'):
        gram = u.conj().T @ u
    if not np.isfinite(gram).all():
        raise ValueError('nonfinite Gram matrix')
    defect = float(np.linalg.norm(gram - np.eye(n), ord=2))
    if defect > tolerance:
        raise ValueError(f'unitarity residual {defect:.6g} exceeds {tolerance:.6g}')
    image = u @ v
    residual = image - w @ (w.conj().T @ image)
    _, singular, vh = np.linalg.svd(residual, full_matrices=False)
    witness = v @ vh[0].conj()
    return dict(status='within_tolerance' if singular[0] <= tolerance else 'leakage_detected',
                amplitude_tolerance=tolerance, unitarity_residual=defect,
                leakage_amplitudes=singular.tolist(), worst_probability=float(singular[0]**2),
                mixed_probability=float(np.mean(singular**2)),
                worst_input_in_site_order=[[float(z.real), float(z.imag)] for z in witness])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('matrix', type=Path, help='22x22 real or complex .npy array in Q05 site order')
    parser.add_argument('--tol', type=float, default=1e-12)
    args = parser.parse_args()
    packet = Path(__file__).resolve().parents[2] / 'closure/inputs/q05_chiral_sector.json'
    v, w = sector_frames(json.loads(packet.read_bytes()))
    try:
        array = np.load(args.matrix, allow_pickle=False)
        if not isinstance(array, np.ndarray):
            raise ValueError('expected one .npy array')
        result = evaluate(array, v, w, args.tol)
    except (ValueError, OSError, np.linalg.LinAlgError, EOFError) as exc:
        parser.exit(2, f'{exc}\n')
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result['status'] == 'within_tolerance' else 1)
