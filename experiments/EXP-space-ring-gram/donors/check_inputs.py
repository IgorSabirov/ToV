"""Inspect pinned, separately obtained donor inputs. No downloads or fitting."""
import argparse
from collections import Counter, deque
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np


def verify(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected source bytes: {path}")
    return path


def populations(root):
    directory = root / "dgenkina/Thesis/SynDim Figures"
    hashes = {
        "F1": "2d50b63fa75e31bc8a5d7aa7671b67a57aa340d3fa48ae861bb243d341888a20",
        "F2": "075e3d493adc740b72fae021f3284efdf77aeef5ee5f076cdd77a9155067eadf",
    }
    result = {}
    for label, digest in hashes.items():
        with np.load(verify(directory / f"SynDimPulsing{label}.npz", digest), allow_pickle=False) as data:
            levels = sorted(key for key in data if key.startswith("fraction"))
            readings = np.stack([data[key] for key in levels], axis=1)
            time = data["tList"]
            result[label] = {
                "time_points_by_levels": list(readings.shape),
                "fit_levels_by_time": list(data["pops_fitted"].shape),
                "time_range_seconds": [float(time.min()), float(time.max())],
                "max_normalization_residual": float(np.max(np.abs(readings.sum(axis=1) - 1))),
                "min_fraction": float(readings.min()), "negative_entries": int((readings < 0).sum()),
            }
    return result


def slice_observables(root):
    path = root / "JorenB/3d-cdt/example/geometries/sample-g0-T3.cdt"
    verify(path, "696dd940178aab0880df86f40c7ba60139ac02bbd7621fb44fa63f12b08b7ffc")
    tokens = iter(map(int, path.read_text().split()))
    next(tokens)  # tetrahedron ordering flag
    n = next(tokens)
    times = [next(tokens) for _ in range(n)]
    assert next(tokens) == n
    tetrahedra = next(tokens)
    adj = np.zeros((n, n), dtype=int)
    for _ in range(tetrahedra):
        vertices = [next(tokens) for _ in range(4)]
        for _face in range(4):
            next(tokens)  # adjoining tetrahedron index
        for a, b in combinations(vertices, 2):
            if times[a] == times[b]:
                adj[a, b] = adj[b, a] = 1
    assert next(tokens) == tetrahedra and next(tokens, None) is None
    results = []
    for layer in sorted(set(times)):
        ids = np.flatnonzero(np.asarray(times) == layer)
        graph = adj[np.ix_(ids, ids)]
        profiles = []
        for origin in range(len(ids)):
            queue = deque([origin])
            distance = {origin: 0}
            while queue:
                v = queue.popleft()
                for w in np.flatnonzero(graph[v]):
                    if w not in distance:
                        distance[w] = distance[v] + 1
                        queue.append(w)
            assert len(distance) == len(ids)
            profiles.append(np.bincount(list(distance.values()), minlength=len(ids)))
        transition = graph / graph.sum(axis=1)[:, None]
        results.append({
            "slice": layer, "vertices": len(ids),
            "mean_shells_from_r0": np.mean(profiles, axis=0).tolist(),
            "return_probability": {s: float(np.trace(np.linalg.matrix_power(transition, s))/len(ids))
                                   for s in (0, 1, 2, 4, 8)},
        })
    return {"vertices": n, "tetrahedra": tetrahedra, "slices": results}


def crosscheck_signature(root, library):
    sys.path.insert(0, str(root / "IgorSabirov/vm-lab/tools/piecewise_flat_qg"))
    from signature_kernel import SignatureKernel
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from check import twice_gram_from_cycle, exact_inertia
    kernel = SignatureKernel(library)
    result = Counter()
    for n in range(4, 17):
        h = np.stack([twice_gram_from_cycle(n, v) for v in combinations(range(n), 4)])
        data = kernel.classify(h / 2)
        expected = [exact_inertia(x) for x in h]
        assert np.array_equal(data["counts"], expected)
        result.update(expected)
    regular = (np.eye(3) + np.ones((3, 3))) / 2
    assert np.array_equal(kernel.classify(regular)["counts"], [[3, 0, 0]])
    return {str(k): v for k, v in sorted(result.items())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, help="Directory containing donor checkouts as OWNER/REPO")
    parser.add_argument("--signature-library", type=Path, help="Compiled vm-lab libvm_signature.so")
    args = parser.parse_args()
    root = args.root.resolve()
    result = {"pulsing": populations(root), "cdt": slice_observables(root)}
    if args.signature_library:
        result["checked_native_gram_counts"] = crosscheck_signature(root, args.signature_library)
    print(json.dumps(result, indent=2))
