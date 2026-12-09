"""Exploratory spectral coding from the four-site MFPT model into raw R135 ADD.

STATUS: exploratory / not frozen / not part of the registered EXP protocol.

The map is defined on a four-site Liouvillian generator, not on an individual
density matrix. It codes the six positive-frequency modes of the P/Q coherence
block by their dominant Z_3 coherence-grade sector, then embeds the resulting
cyclic word into the pinned ADD initial-state representation.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT = ROOT / "experiments" / "EXP-mfpt-projection-closure"
if str(EXPERIMENT) not in sys.path:
    sys.path.insert(0, str(EXPERIMENT))

from memory_kernel import split_blocks  # noqa: E402
from r135_add_engine import forward, named  # noqa: E402
from r135_counting_scope_audit import graph_invariants, word_observables  # noqa: E402


def _load_registered_builder():
    """Load the exact EXP builder by path, avoiding a bare 'check' import clash."""
    spec = importlib.util.spec_from_file_location(
        "phi_mfpt_add_registered_builder", EXPERIMENT / "check.py"
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load the registered MFPT builder at {EXPERIMENT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module.build


_BUILD = _load_registered_builder()


def _coherence_grade_masses(vector: np.ndarray, coherence_indices: np.ndarray) -> np.ndarray:
    """Normalized mode norm in grades (i-j) mod 3 for |i><j> basis entries."""
    masses = np.zeros(3, dtype=float)
    for basis_index, amplitude in zip(coherence_indices, vector):
        j, i = divmod(int(basis_index), 4)  # column-major vec(|i><j|)
        if i == j:
            continue
        grade = (i - j) % 3
        masses[grade] += float(abs(amplitude) ** 2)
    total = float(masses.sum())
    if not np.isfinite(total) or total <= 0.0:
        raise ValueError("Coherence mode has zero or invalid norm.")
    return masses / total


def bare_bohr_encoding(detunings: tuple[float, float]) -> dict:
    """Zero-hopping oriented site-pair code, sorted by bare Bohr frequency."""
    energies = (0.0, float(detunings[0]), float(detunings[1]), 0.0)
    edges = []
    for i in range(4):
        for j in range(i + 1, 4):
            delta = energies[j] - energies[i]
            if delta >= 0.0:
                lower, upper = i, j
            else:
                lower, upper = j, i
            edges.append({
                "frequency": abs(float(delta)),
                "lower_site": lower,
                "upper_site": upper,
                "symbol": (lower - upper) % 3,
            })
    edges.sort(key=lambda x: (
        x["frequency"], x["lower_site"], x["upper_site"]
    ))
    return {
        "word": "".join(str(x["symbol"]) for x in edges),
        "edges": edges,
        "scope": "bare onsite energies; not the full H spectrum",
    }


def dominant_pair_encodings(detunings: tuple[float, float], gamma: float) -> dict:
    """Compare signed-grade and unsigned-distance coding of dominant Q basis pairs."""
    _, L = _BUILD(detunings, gamma)
    _, _, _, Lqq = split_blocks(L)
    coherence_indices = np.array(
        [idx for idx in range(16) if idx not in {0, 5, 10, 15}],
        dtype=int,
    )
    vals, vecs = np.linalg.eig(Lqq)
    positive = [k for k, value in enumerate(vals) if value.imag > 1e-9]
    positive.sort(key=lambda k: float(vals[k].imag))
    signed, unsigned, pairs = [], [], []
    for k in positive:
        local = int(np.argmax(np.abs(vecs[:, k])))
        flat_index = int(coherence_indices[local])
        j, i = divmod(flat_index, 4)
        signed.append((i - j) % 3)
        unsigned.append(abs(i - j) - 1)
        pairs.append({
            "eigenvalue_real": float(vals[k].real),
            "eigenvalue_imag": float(vals[k].imag),
            "dominant_pair_i_j": [int(i), int(j)],
            "site_distance": abs(i - j),
            "signed_grade": (i - j) % 3,
        })
    return {
        "signed_grade_word": "".join(map(str, signed)),
        "unsigned_site_distance_word": "".join(map(str, unsigned)),
        "dominant_pairs": pairs,
    }


def endpoint_feshbach_diagonal_mismatch(
    detunings: tuple[float, float], J: float = 0.25
) -> float:
    """Magnitude of the E=0 difference between endpoint Feshbach diagonal shifts.

    This is not the endpoint off-diagonal coupling and not an exact Q eigenvalue.
    """
    a, b = map(float, detunings)
    denominator = a * b - J * J
    if abs(denominator) < 1e-15:
        raise ZeroDivisionError("Endpoint Feshbach denominator is singular.")
    return float(J * J * abs(a - b) / abs(denominator))


def spectral_add_encoding(
    detunings: tuple[float, float],
    gamma: float,
    *,
    J: float = 0.25,
    kappa: float = 1.0,
    source: int = 0,
    sink: int = 3,
    confidence_floor: float | None = None,
) -> dict:
    """Construct a partial spectral map from one MFPT generator to an ADD state.

    For each Q eigenmode with positive imaginary part, modes are sorted by
    increasing Im(lambda). Its ADD symbol is argmax_a p[mode,a], where p is the
    mode norm in the three Z_3 coherence-grade sectors.

    The map is undefined when the requested six-mode ordering is absent,
    frequencies are degenerate at the requested tolerance, or (optionally)
    the dominant grade confidence is below confidence_floor.
    """
    _, L = _BUILD(
        detunings, gamma, J=J, kappa=kappa, source=source, sink=sink
    )
    _, _, _, Lqq = split_blocks(L)
    coherence_indices = np.array(
        [idx for idx in range(16) if idx not in {0, 5, 10, 15}],
        dtype=int,
    )

    eigenvalues, eigenvectors = np.linalg.eig(Lqq)
    positive = [k for k, value in enumerate(eigenvalues) if value.imag > 1e-9]
    positive.sort(key=lambda k: float(eigenvalues[k].imag))
    if len(positive) != 6:
        raise ValueError(
            f"Expected six positive-frequency modes for this four-site Q block; got {len(positive)}."
        )

    selected = []
    for k in positive:
        value = eigenvalues[k]
        masses = _coherence_grade_masses(
            eigenvectors[:, k], coherence_indices
        )
        order = np.argsort(masses)[::-1]
        symbol = int(order[0])
        confidence = float(masses[symbol])
        selected.append({
            "eigenvalue_real": float(value.real),
            "eigenvalue_imag": float(value.imag),
            "grade_masses": [float(x) for x in masses],
            "symbol": symbol,
            "confidence": confidence,
            "confidence_margin": float(masses[order[0]] - masses[order[1]]),
        })

    frequencies = [row["eigenvalue_imag"] for row in selected]
    frequency_gaps = np.diff(frequencies)
    min_frequency_gap = float(np.min(frequency_gaps))
    if min_frequency_gap <= 1e-9:
        raise ValueError("Positive-frequency mode ordering is degenerate.")

    word = tuple(row["symbol"] for row in selected)
    counts = word_observables(word)
    graph = graph_invariants(word)
    min_confidence = min(row["confidence"] for row in selected)
    if confidence_floor is not None and min_confidence < confidence_floor:
        raise ValueError(
            f"Dominant-grade confidence {min_confidence:.6g} is below "
            f"the requested floor {confidence_floor:.6g}."
        )

    # This is the exact raw-word embedding used by the pinned R135 engine.
    state = named(word)
    orbit = []
    for step in range(4):
        masks = tuple(int(mask) for _, mask in state)
        orbit.append({
            "step": step,
            "length": len(state),
            "masks": list(masks),
            "word": "".join(str(mask) for mask in masks),
        })
        if step < 3:
            state = forward(state, eps=(1,))

    return {
        "status": "EXPLORATORY_PARTIAL_MAP",
        "detunings": [float(x) for x in detunings],
        "gamma": float(gamma),
        "J": float(J),
        "kappa": float(kappa),
        "source": int(source),
        "sink": int(sink),
        "map_definition": (
            "positive-Im eigenmodes of L_QQ ordered by Im(lambda); "
            "symbol argmax of normalized |v_ij|^2 grouped by (i-j) mod 3"
        ),
        "word": "".join(map(str, word)),
        "word_tuple": list(word),
        "minimum_grade_confidence": float(min_confidence),
        "minimum_adjacent_positive_frequency_gap": min_frequency_gap,
        "modes": selected,
        "initial_M_plus": int(counts["M_plus"]),
        "initial_M_minus": int(counts["M_minus"]),
        "initial_J_w": float(graph["J_w"]),
        "add_orbit": orbit,
        "limitations": [
            "Maps a four-site Liouvillian model generator, not an individual density matrix.",
            "Uses the site basis, a frequency ordering, and a cyclic closure; these are part of the coding convention.",
            "The raw ADD word is independent of gamma because L_QQ(gamma)=L_QQ(0)-gamma*I in this model.",
            "No MFPT-to-ADD dynamical semiconjugacy or shared physical mechanism is established.",
        ],
    }


def run_candidate_audit() -> dict:
    """Recompute the reversed-profile pair, gamma-null control and mirror control."""
    reference = json.loads(
        (EXPERIMENT / "REFERENCE_RESULTS.json").read_text(encoding="utf-8")
    )
    gamma1 = float(reference["roots"]["gamma_1"])
    gamma2 = float(reference["roots"]["gamma_2"])
    gamma_values = [0.0, gamma1, 0.01, gamma2, 1.0, 6.5]

    profile_36 = [
        spectral_add_encoding((3.0, 6.0), gamma, confidence_floor=0.98)
        for gamma in gamma_values
    ]
    profile_63 = [
        spectral_add_encoding((6.0, 3.0), gamma, confidence_floor=0.98)
        for gamma in gamma_values
    ]

    bohr_36 = bare_bohr_encoding((3.0, 6.0))
    bohr_63 = bare_bohr_encoding((6.0, 3.0))
    pair_36 = dominant_pair_encodings((3.0, 6.0), 0.01)
    pair_63 = dominant_pair_encodings((6.0, 3.0), 0.01)

    # A near-resonant control: the dominant-grade code is no longer a reliable
    # single-valued hard assignment and need not equal the bare Bohr word.
    near_resonance = spectral_add_encoding((3.0, 3.01), 0.01)
    near_bohr = bare_bohr_encoding((3.0, 3.01))
    near_pair = dominant_pair_encodings((3.0, 3.01), 0.01)

    # Exact geometric reflection of the full setup: reverse the onsite profile
    # and exchange source/sink, as well as reflecting the site labels.
    reflected_36 = spectral_add_encoding(
        (6.0, 3.0), 0.01, source=3, sink=0, confidence_floor=0.98
    )

    perturbations = [
        (2.9, 6.0), (3.1, 6.0), (3.0, 5.9), (3.0, 6.1),
        (5.9, 3.0), (6.1, 3.0),
    ]
    local_robustness = [
        spectral_add_encoding(pair, 0.01, confidence_floor=0.98)
        for pair in perturbations
    ]

    # Verify the exact gamma-shift identity on the registered builder.
    _, L_zero = _BUILD((3.0, 6.0), 0.0)
    Q_zero = split_blocks(L_zero)[3]
    shift_residual = 0.0
    for gamma in gamma_values:
        _, L_gamma = _BUILD((3.0, 6.0), gamma)
        Q_gamma = split_blocks(L_gamma)[3]
        shift_residual = max(
            shift_residual,
            float(np.linalg.norm(Q_gamma - (Q_zero - gamma * np.eye(12)), 2)),
        )

    # The comparison used in the existing MFPT report holds source/sink fixed.
    fixed_boundary_63 = spectral_add_encoding(
        (6.0, 3.0), 0.01, source=0, sink=3, confidence_floor=0.98
    )

    grade_dimensions = [
        sum(1 for j in range(4) for i in range(4) if i != j and (i - j) % 3 == a)
        for a in range(3)
    ]
    # Exact grade-sector dimensions and the P/Q boundary incidence.
    _, L_port = _BUILD((3.0, 6.0), 0.01)
    Lpp, Lpq, Lqp, Lqq = split_blocks(L_port)
    coh_indices = np.array(
        [idx for idx in range(16) if idx not in {0, 5, 10, 15}], dtype=int
    )
    grade_positions = [
        [
            q for q, idx in enumerate(coh_indices)
            if (divmod(int(idx), 4)[1] - divmod(int(idx), 4)[0]) % 3 == a
        ]
        for a in range(3)
    ]
    grade_dimensions = [len(x) for x in grade_positions]
    pq_port_frobenius = [
        float(np.linalg.norm(Lpq[:, positions], ord="fro"))
        for positions in grade_positions
    ]
    qp_port_frobenius = [
        float(np.linalg.norm(Lqp[positions, :], ord="fro"))
        for positions in grade_positions
    ]
    Q_diagonal_grades = np.zeros_like(Lqq)
    for positions in grade_positions:
        Q_diagonal_grades[np.ix_(positions, positions)] = Lqq[
            np.ix_(positions, positions)
        ]
    V = Lqq - Q_diagonal_grades
    offgrade_frobenius = [
        [
            float(np.linalg.norm(V[np.ix_(grade_positions[a], grade_positions[b])], ord="fro"))
            for b in range(3)
        ]
        for a in range(3)
    ]

    return {
        "audit": "PHI_MFPT_TO_ADD_SPECTRAL_CANDIDATE",
        "status": "EXPLORATORY_NOT_FROZEN",
        "gamma_values": gamma_values,
        "coherence_grade_sector_dimensions": grade_dimensions,
        "P_Q_boundary_incidence": {
            "L_PQ_grade_frobenius": pq_port_frobenius,
            "L_QP_grade_frobenius": qp_port_frobenius,
            "Q_offgrade_frobenius_matrix": offgrade_frobenius,
            "offgrade_definition": "V = L_QQ - sum_a Pi_a L_QQ Pi_a",
            "norm": "Frobenius norm",
        },
        "profile_36": profile_36,
        "profile_63_fixed_boundary": profile_63,
        "full_reflection_of_profile_36": reflected_36,
        "fixed_boundary_reverse_profile": fixed_boundary_63,
        "endpoint_feshbach_E0_diagonal_mismatch": {
            "profile_36": endpoint_feshbach_diagonal_mismatch((3.0, 6.0)),
            "profile_63": endpoint_feshbach_diagonal_mismatch((6.0, 3.0)),
            "interpretation": "difference of endpoint diagonal self-energy shifts, not off-diagonal J_eff",
        },
        "bare_bohr_comparison": {
            "profile_36": {"bare": bohr_36, "dominant_pair": pair_36, "group_mass_word": profile_36[2]["word"]},
            "profile_63": {"bare": bohr_63, "dominant_pair": pair_63, "group_mass_word": profile_63[2]["word"]},
            "near_resonance_3_3p01": {"bare": near_bohr, "spectral_group_mass": near_resonance, "dominant_pair": near_pair},
        },
        "local_detuning_robustness": local_robustness,
        "gamma_shift_identity_max_residual": shift_residual,
        "gamma_invariance": {
            "profile_36_word_constant": len({x["word"] for x in profile_36}) == 1,
            "profile_63_word_constant": len({x["word"] for x in profile_63}) == 1,
        },
        "reflection_equivariance": {
            "expected_label_involution": {"0": "0", "1": "2", "2": "1"},
            "profile_36_word": profile_36[0]["word"],
            "full_reflection_word": reflected_36["word"],
            "holds": reflected_36["word"] == "".join(
                {"0": "0", "1": "2", "2": "1"}[x]
                for x in profile_36[0]["word"]
            ),
        },
        "existing_MFPT_ratio_T63_over_T36": {
            "gamma_0p01": 2.0527402331519795,
            "gamma_1": 0.7510355601726716,
            "gamma_root1": 1.0,
            "gamma_root2": 0.999999999999999,
            "status": "copied from the committed MFPT reference audit; not recalculated here",
        },
        "non_conclusions": [
            "The discrete word does not encode the gamma-dependent MFPT ratio.",
            "Different ADD F-orbits do not yet imply that ADD F is the physical MFPT time evolution.",
            "The construction is basis- and ordering-dependent outside the stated site-basis convention.",
            "No cross-domain law has been derived from the shared symbolic encoding.",
        ],
    }


if __name__ == "__main__":
    result = run_candidate_audit()
    print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
