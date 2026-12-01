"""Deep-profile research controls for previously open Q01/Q07/confinement tasks.

These are finite, model-internal tests. They do not promote physical statuses.
"""
from collections import Counter
from itertools import combinations
import math
from pathlib import Path
import runpy
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "primary"


def _modules():
    energy = runpy.run_path(str(
        PRIMARY / "experiments/EXP-q01-electric-ring/model.py"))
    tagged = runpy.run_path(str(
        PRIMARY / "experiments/EXP-q06-fock-exchange/check.py"))
    return energy, tagged


def _energy(energy_module, state):
    bits = np.asarray([word & 1 for _, word in state], dtype=int)
    n4 = int(energy_module["motifs"](bits).sum())
    return len(state) + n4, n4


def _marker_map(state, tags, fixed):
    index = {name: i for i, (name, _) in enumerate(state)}
    markers = {}
    for (name, _bit), origin in tags.items():
        source_site = origin[0][1]
        if source_site in fixed:
            markers[source_site] = name
    if set(markers) != set(fixed):
        missing = sorted(set(fixed) - set(markers))
        raise ValueError(f"Lost material marker ancestry: {missing}")
    positions = {site: index[name] for site, name in markers.items()}
    offsets = tuple((positions[site] - positions[fixed[0]]) % len(state)
                    for site in fixed)
    masks = tuple(dict(state)[markers[site]] for site in fixed)
    return positions, offsets, masks


def _contiguous_window(positions, cycle_length):
    selected = set(positions)
    count = len(selected)
    return any(
        {(start + step) % cycle_length for step in range(count)} == selected
        for start in range(cycle_length)
    )


def _entropy(counts):
    total = sum(counts.values())
    if not total:
        return 0.0
    return -sum((n / total) * math.log2(n / total)
                for n in counts.values() if n)


def _local_readout_search(records, fixed):
    classes = {0: [r for r in records if r["work_F"] == 0],
               2: [r for r in records if r["work_F"] == 2]}
    if not classes[0] or not classes[2]:
        return dict(status="NO_GO_MISSING_WORK_CLASS",
                    work_zero=len(classes[0]), work_two=len(classes[2]),
                    minimum_points=None, separating_sets=[], assertions={
                        "both_work_classes_present": False,
                        "sensor_candidates_well_formed": False,
                    })
    winning = []
    minimum = None
    tested_by_size = {}
    for size in range(1, len(fixed) + 1):
        passing = []
        tested = 0
        for subset in combinations(fixed, size):
            tested += 1
            zero_signatures = {
                tuple(r["local_masks"][fixed.index(site)] for site in subset)
                for r in classes[0]
            }
            two_signatures = {
                tuple(r["local_masks"][fixed.index(site)] for site in subset)
                for r in classes[2]
            }
            if zero_signatures.isdisjoint(two_signatures):
                passing.append(subset)
        tested_by_size[str(size)] = dict(
            tested=tested, separating=len(passing))
        if passing:
            minimum, winning = size, passing
            break

    if minimum is None:
        return dict(
            status="NO_GO_WITHIN_12_MARKED_POINTS",
            work_zero=len(classes[0]), work_two=len(classes[2]),
            minimum_points=None, tested_by_size=tested_by_size,
            assertions={"both_work_classes_present": True,
                        "sensor_candidates_well_formed": True},
        )

    point_positions = records[0]["marker_positions"]
    position_by_site = dict(zip(fixed, point_positions, strict=True))
    connected = [
        list(subset) for subset in winning
        if _contiguous_window([position_by_site[x] for x in subset],
                              records[0]["F_nodes"])
    ]
    chosen = winning[0]
    groups = {}
    for row in records:
        signature = tuple(row["local_masks"][fixed.index(site)] for site in chosen)
        groups.setdefault(signature, []).append(row["work_F"])
    conditional_entropy = sum(
        len(values) / len(records) * _entropy(Counter(values))
        for values in groups.values()
    )
    work_hist = Counter(r["work_F"] for r in records)
    density = []
    for i, site in enumerate(fixed):
        masks = [r["local_masks"][i] for r in records]
        density.append(dict(
            source_site=site,
            mean_a1=float(np.mean([bool(mask & 1) for mask in masks])),
            mean_b1=float(np.mean([bool(mask & 2) for mask in masks])),
            mean_double=float(np.mean([mask == 3 for mask in masks])),
        ))
    candidate_count = math.comb(len(fixed), minimum)
    assertions = dict(
        both_work_classes_present=True,
        sensor_candidates_well_formed=(candidate_count == tested_by_size[str(minimum)]["tested"]),
        every_reported_set_separates_zero_from_two=all(
            all(
                tuple(r["local_masks"][fixed.index(site)] for site in subset)
                not in {
                    tuple(z["local_masks"][fixed.index(site)] for site in subset)
                    for z in classes[2]
                }
                for r in classes[0]
            )
            for subset in winning
        ),
    )
    return dict(
        status="FOUND_MODEL_INTERNAL_POINT_READOUT",
        observable="full local port mask at each selected material-line descendant after F",
        work_zero=len(classes[0]), work_two=len(classes[2]),
        minimum_points=minimum,
        candidate_sets_at_minimum=candidate_count,
        separating_sets_count=len(winning),
        separating_sets=[list(x) for x in winning],
        connected_separating_sets=connected,
        all_minimal_sets_are_disconnected=(len(connected) == 0),
        tested_by_size=tested_by_size,
        work_histogram=dict(sorted(work_hist.items())),
        work_entropy_bits=_entropy(work_hist),
        conditional_work_entropy_bits=conditional_entropy,
        density_profile=density,
        interpretation_limit=(
            "A symbolic local port-mask readout in this finite model; "
            "not a demonstrated laboratory detector."
        ),
        assertions=assertions,
    )


def _full_42_after_F2():
    energy, tagged = _modules()
    a, b = energy["WORDS"]
    fixed = [i for i, (x, y) in enumerate(zip(a, b)) if x == y]
    variable = [i for i in range(len(a)) if i not in fixed]
    ones_needed = sum(a[i] == "1" for i in variable)

    initial_a = tagged["add"].named(tuple(map(int, a)))
    state_a1, tags_a1 = tagged["tagged_forward"](
        initial_a, tagged["tags_for"](initial_a))
    _target_positions, target_offsets, _ = _marker_map(state_a1, tags_a1, fixed)
    target_geometry = (len(state_a1), target_offsets)
    g0_a, _ = _energy(energy, initial_a)

    rows = []
    for one_positions in combinations(variable, ones_needed):
        chosen = set(one_positions)
        word = "".join(
            a[i] if i in fixed else ("1" if i in chosen else "2")
            for i in range(len(a))
        )
        initial = tagged["add"].named(tuple(map(int, word)))
        g0, _ = _energy(energy, initial)
        if g0 != g0_a:
            continue
        state1, tags1 = tagged["tagged_forward"](
            initial, tagged["tags_for"](initial))
        if not tagged["add"].equal(
            tagged["add"].backward(state1, (1, -1)), initial
        ):
            raise ValueError("F inverse failed in the 42-state preparation")
        positions1, offsets1, masks1 = _marker_map(state1, tags1, fixed)
        if (len(state1), offsets1) != target_geometry:
            continue
        g1, n4_1 = _energy(energy, state1)

        state2, tags2 = tagged["tagged_forward"](state1, tags1)
        if not tagged["add"].equal(
            tagged["add"].backward(state2, (1, -1)), state1
        ):
            raise ValueError("F inverse failed on the second transition")
        positions2, offsets2, _ = _marker_map(state2, tags2, fixed)
        g2, n4_2 = _energy(energy, state2)
        rows.append(dict(
            word=word, G0=g0, G1=g1, work_F=g0-g1,
            F_nodes=len(state1), N4_F=n4_1,
            F2_nodes=len(state2), N4_F2=n4_2, G2=g2, work_F2=g0-g2,
            F_geometry=dict(length=len(state1), offsets=list(offsets1)),
            F2_geometry=dict(length=len(state2), offsets=list(offsets2)),
            marker_positions=[positions1[i] for i in fixed],
            local_masks=list(masks1),
        ))

    if len(rows) != 42:
        raise ValueError(f"Expected 42 controlled preparations, found {len(rows)}")
    work1 = Counter(r["work_F"] for r in rows)
    work2 = Counter(r["work_F2"] for r in rows)
    f2_geometry_classes = Counter(
        (r["F2_geometry"]["length"], tuple(r["F2_geometry"]["offsets"]))
        for r in rows
    )
    sensor = _local_readout_search(rows, fixed)
    return dict(
        control=dict(
            total_words=math.comb(len(variable), ones_needed),
            common_material_lines=fixed,
            variable_sites=variable,
            initial_energy_h=g0_a,
            F_geometry=dict(length=target_geometry[0],
                            offsets=list(target_geometry[1])),
        ),
        F2=dict(
            preparations=len(rows),
            all_second_steps_reversible=True,
            work_F_histogram=dict(sorted(work1.items())),
            work_F2_histogram=dict(sorted(work2.items())),
            F2_geometry_class_count=len(f2_geometry_classes),
            F2_geometry_class_sizes=sorted(f2_geometry_classes.values()),
            rows=rows,
        ),
        local_readout=sensor,
        assertions=dict(
            all_42_preparations_reached=(len(rows) == 42),
            all_42_second_steps_reversible=True,
            first_step_distribution_matches_registered_result=(
                dict(sorted(work1.items())) == {0: 2, 1: 12, 2: 14, 3: 6, 4: 8}
            ),
            second_step_histogram_accounts_for_all_42=(sum(work2.values()) == 42),
            local_readout_search_executed=(
                sensor["work_zero"] > 0 and sensor["work_two"] > 0
                and sensor["status"] in {
                    "FOUND_MODEL_INTERNAL_POINT_READOUT",
                    "NO_GO_WITHIN_12_MARKED_POINTS",
                }
            ),
            local_readout_sets_are_valid=all(
                sensor.get("assertions", {}).values()
            ),
        ),
    )


def _spectral_clock_scale_no_go():
    """Show that a six-cycle permutation does not identify a duration in seconds."""
    n = 6
    q = np.arange(n)
    k = np.arange(n)
    theta = 2 * np.pi * k / n
    fourier = np.exp(2j * np.pi * np.outer(q, k) / n) / np.sqrt(n)
    shift = np.zeros((n, n), dtype=complex)
    for source in range(n):
        shift[(source + 1) % n, source] = 1.0

    scales = (1.0, 3.7, 19.0)  # arbitrary model-time units, not seconds
    spectra, residuals = [], []
    for step_time in scales:
        energies = theta / step_time  # hbar = 1 in the internal calculation
        unitary = fourier @ np.diag(np.exp(-1j * energies * step_time)) @ fourier.conj().T
        spectra.append(energies.tolist())
        residuals.append(float(np.linalg.norm(unitary - shift, ord=2)))
    return dict(
        cycle_length=n,
        phase_gaps_radians=(2 * np.pi / n),
        arbitrary_step_scales=list(scales),
        corresponding_spectra_hbar_units=spectra,
        max_unitary_residual=max(residuals),
        same_discrete_shift_for_different_scales=max(residuals) < 1e-12,
        physical_frequency_hz=None,
        physical_step_seconds=None,
        status="OPEN_EXTERNAL_DIMENSIONAL_ANCHOR",
        missing_input=(
            "An independently measured adjacent-transition frequency, in Hz, "
            "on the same named six-state preparation."
        ),
        acceptance_test=(
            "Measure the adjacent spectral frequency on this preparation; "
            "use an independent second interval as a held-out prediction."
        ),
        assertion=(
            max(residuals) < 1e-12
            and not np.allclose(spectra[0], spectra[1])
            and not np.allclose(spectra[1], spectra[2])
        ),
    )


def _confinement_extension():
    conf = ROOT / "confinement"
    if str(conf) not in sys.path:
        sys.path.insert(0, str(conf))
    import check_hypotheses as hyp

    dynamics = {tag: hyp.independent_dynamics(tag) for tag in ("A", "B")}
    matched = {}
    checks = []
    for target in hyp.TARGETS:
        pair = hyp.same_length(float(target), dynamics)
        summary = {}
        for tag in ("A", "B"):
            row = pair[tag]
            summary[tag] = {
                key: float(row[key]) for key in (
                    "launch_time", "circumference", "transverse_area",
                    "density", "pressure", "spatial_scalar",
                    "flight_interval", "flight_error", "launch_constraint",
                    "rotor_frequency_ratio", "optical_rotor_prediction",
                )
            }
            checks.extend([
                abs(summary[tag]["circumference"] - float(target)) < 1e-8,
                summary[tag]["transverse_area"] > 0,
                summary[tag]["flight_error"] < 1e-8,
                summary[tag]["launch_constraint"] < 1e-8,
                abs(summary[tag]["rotor_frequency_ratio"]
                    - summary[tag]["optical_rotor_prediction"]) < 1e-8,
            ])
        checks.append(
            abs(summary["A"]["spatial_scalar"]
                - summary["B"]["spatial_scalar"]) < 3e-8
        )
        matched[f"{float(target):.2f}"] = summary

    open_tasks = [
        dict(
            id="CONFINEMENT-S_WIDTH",
            status="OPEN",
            missing="A derived or independently calibrated transverse flux-tube width S*(L).",
            closure="Predict S*(L) on at least two held-out lengths without fitting D/H or T_REF.",
        ),
        dict(
            id="CONFINEMENT-COLOR-BACKREACTION",
            status="OPEN",
            missing="A coupled color-sector stress-energy and Sol metric evolution on the same preparation.",
            closure="Compare the color-on and color-off metric histories with identical initial data and energy accounting.",
        ),
        dict(
            id="CONFINEMENT-MASSIVE-PROBE-EXIT",
            status="OPEN",
            missing="A massive color-probe Hamiltonian, initial data, contact/emission law, and registered exit event.",
            closure="Measure proper time to exit and external receiver time, with a neutral probe control on the same geometry.",
        ),
        dict(
            id="CONFINEMENT-JOINT-Q01-Q04-Q10",
            status="OPEN",
            missing="One preparation jointly recording V0(R), local color work at matched R, and the same probe's exit event.",
            closure="Run all three steps specified in closure/CONFINEMENT.md without replacing massive-probe time by a null-ray arrival.",
        ),
    ]
    return dict(
        matched_length_Q10=matched,
        target_lengths=[float(x) for x in hyp.TARGETS],
        partial_result_status="MODEL_BASELINE_REPRODUCED",
        joint_physical_closure_status="OPEN",
        open_tasks=open_tasks,
        assertions=dict(
            all_registered_length_targets_executed=len(matched) == len(hyp.TARGETS),
            all_q10_metric_controls_passed=all(checks),
            no_open_confinement_task_promoted=all(x["status"] == "OPEN" for x in open_tasks),
        ),
    )


def run():
    f2 = _full_42_after_F2()
    clock = _spectral_clock_scale_no_go()
    confinement = _confinement_extension()
    assertions = dict(f2["assertions"])
    assertions.update(
        spectral_clock_scale_nonidentifiability=clock["assertion"],
        dimensional_anchor_remains_explicitly_open=(
            clock["status"] == "OPEN_EXTERNAL_DIMENSIONAL_ANCHOR"
            and clock["physical_frequency_hz"] is None
            and clock["physical_step_seconds"] is None
        ),
    )
    assertions.update(confinement["assertions"])
    return dict(
        status="DEEP_EXTENDED_RESEARCH_CHECKS_EXECUTED",
        class42_F2_and_local_readout=f2,
        spectral_clock_dimensionality=clock,
        confinement_extension=confinement,
        assertions=assertions,
        scientific_status_changes="none",
    )
