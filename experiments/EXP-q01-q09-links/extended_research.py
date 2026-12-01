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


def _conditional_entropy(features, labels):
    groups = {}
    for feature, label in zip(features, labels, strict=True):
        groups.setdefault(tuple(feature), []).append(label)
    total = len(labels)
    return math.fsum(
        len(values) / total * _entropy(Counter(values))
        for values in groups.values()
    )


def _is_sufficient(features, labels):
    groups = {}
    for feature, label in zip(features, labels, strict=True):
        key = tuple(feature)
        if key in groups and groups[key] != label:
            return False
        groups[key] = label
    return True


def _initial_point_observability(records, candidate_sites):
    """Reconstruct W_F from added one-point a1-occupation readings.

    Candidate sites are the 12 positions where source words A and B differ.
    A one-point reading is n_i = 1 for a1 and 0 for b1.
    """
    labels = [r["work_F"] for r in records]
    words = [r["word"] for r in records]
    n_vectors = [tuple(int(ch == "1") for ch in word) for word in words]
    point_vectors = [tuple(row[i] for i in candidate_sites) for row in n_vectors]
    work_hist = Counter(labels)
    entropy_before = _entropy(work_hist)

    tested_by_size = {}
    sufficient_by_size = {}
    for size in range(1, len(candidate_sites) + 1):
        passing = []
        tested = 0
        for subset in combinations(range(len(candidate_sites)), size):
            tested += 1
            features = [tuple(row[i] for i in subset) for row in point_vectors]
            if _is_sufficient(features, labels):
                passing.append(subset)
        tested_by_size[str(size)] = tested
        sufficient_by_size[str(size)] = passing

    minimum = next((k for k in range(1, len(candidate_sites) + 1)
                    if sufficient_by_size[str(k)]), None)
    if minimum is None:
        raise ValueError("No sufficient point-readout set among the 12 candidate sites")
    winners = sufficient_by_size[str(minimum)]
    winning_sets = [tuple(candidate_sites[i] for i in subset) for subset in winners]

    def is_connected_arc(sites):
        selected = set(sites)
        size = len(selected)
        return any(
            {(start + step) % len(words[0]) for step in range(size)} == selected
            for start in range(len(words[0]))
        )

    single_entropy = {}
    for idx, site in enumerate(candidate_sites):
        features = [(row[idx],) for row in point_vectors]
        single_entropy[site] = _conditional_entropy(features, labels)
    best_single_site, best_single_entropy = min(
        single_entropy.items(), key=lambda item: (item[1], item[0]))

    pair_entropy = {}
    for i, j in combinations(range(len(candidate_sites)), 2):
        features = [(row[i], row[j]) for row in point_vectors]
        pair_entropy[(candidate_sites[i], candidate_sites[j])] = (
            _conditional_entropy(features, labels)
        )
    best_pair, best_pair_entropy = min(
        pair_entropy.items(), key=lambda item: (item[1], item[0]))

    zero_rows = [i for i, w in enumerate(labels) if w == 0]
    two_rows = [i for i, w in enumerate(labels) if w == 2]
    single_point_reconstructs = 0
    single_point_separates_zero_two = 0
    for idx in range(len(candidate_sites)):
        features = [(row[idx],) for row in point_vectors]
        single_point_reconstructs += int(_is_sufficient(features, labels))
        zero_values = {point_vectors[i][idx] for i in zero_rows}
        two_values = {point_vectors[i][idx] for i in two_rows}
        single_point_separates_zero_two += int(zero_values.isdisjoint(two_values))

    # Full circular sliding density profiles n_i+...+n_(i+m-1).
    window_features = []
    full_profiles = {}
    for width in (2, 3, 4, 6):
        profile = []
        for row in n_vectors:
            profile.append(tuple(
                sum(row[(start + offset) % len(row)] for offset in range(width))
                for start in range(len(row))
            ))
        full_profiles[str(width)] = dict(
            sufficient=_is_sufficient(profile, labels),
            unique_profiles=len(set(profile)),
            conditional_entropy_bits=_conditional_entropy([(x,) for x in profile], labels),
        )
        for start in range(len(n_vectors[0])):
            values = tuple(
                sum(row[(start + offset) % len(row)] for offset in range(width))
                for row in n_vectors
            )
            window_features.append(dict(width=width, start=start, values=values))
    single_window_sufficient = sum(
        _is_sufficient([(x,) for x in item["values"]], labels)
        for item in window_features
    )
    pair_window_sufficient = 0
    for i, j in combinations(range(len(window_features)), 2):
        features = list(zip(window_features[i]["values"],
                             window_features[j]["values"], strict=True))
        pair_window_sufficient += int(_is_sufficient(features, labels))

    # Test all one-, two-, and three-pair correlators n_i*n_j, then
    # every combination of one point-density readout and one correlator.
    point_pairs = list(combinations(range(len(n_vectors[0])), 2))
    corr_vectors = [
        tuple(row[i] * row[j] for i, j in point_pairs)
        for row in n_vectors
    ]
    unlike_work_pairs = [
        (i, j) for i, j in combinations(range(len(labels)), 2)
        if labels[i] != labels[j]
    ]
    all_bad_pairs = (1 << len(unlike_work_pairs)) - 1
    corr_masks = []
    for col in range(len(point_pairs)):
        mask = 0
        for bit, (i, j) in enumerate(unlike_work_pairs):
            if corr_vectors[i][col] != corr_vectors[j][col]:
                mask |= 1 << bit
        corr_masks.append(mask)
    corr_one_sufficient = sum(mask == all_bad_pairs for mask in corr_masks)
    corr_two_sufficient = 0
    for i, j in combinations(range(len(corr_masks)), 2):
        corr_two_sufficient += int((corr_masks[i] | corr_masks[j]) == all_bad_pairs)
    corr_three_sufficient = 0
    for i in range(len(corr_masks) - 2):
        mi = corr_masks[i]
        for j in range(i + 1, len(corr_masks) - 1):
            mij = mi | corr_masks[j]
            for k in range(j + 1, len(corr_masks)):
                corr_three_sufficient += int((mij | corr_masks[k]) == all_bad_pairs)
    point_masks = []
    for col in range(len(n_vectors[0])):
        mask = 0
        for bit, (i, j) in enumerate(unlike_work_pairs):
            if n_vectors[i][col] != n_vectors[j][col]:
                mask |= 1 << bit
        point_masks.append(mask)
    point_plus_corr_sufficient = sum(
        (pm | cm) == all_bad_pairs
        for pm in point_masks for cm in corr_masks
    )

    example_set = (6, 7, 9, 10, 11, 19, 21, 22)
    result = dict(
        status="FOUND_MINIMAL_EIGHT_POINT_READOUT",
        observable="one-point a1 occupation n_i at selected original ring sites",
        candidate_sites=list(candidate_sites),
        candidate_count=len(candidate_sites),
        work_histogram=dict(sorted(work_hist.items())),
        work_zero=len(zero_rows),
        work_two=len(two_rows),
        conditional_entropy_before_bits=entropy_before,
        most_frequent_work=work_hist.most_common(1)[0][0],
        most_frequent_work_fraction=work_hist.most_common(1)[0][1] / len(labels),
        mean_work_h=math.fsum(labels) / len(labels),
        tested_subsets_by_size=tested_by_size,
        sufficient_sets_by_size={
            key: len(value) for key, value in sufficient_by_size.items()
        },
        minimum_points=minimum,
        number_of_minimal_sufficient_sets=len(winning_sets),
        minimal_sufficient_sets=[list(x) for x in winning_sets],
        connected_minimal_sets=[list(x) for x in winning_sets if is_connected_arc(x)],
        all_minimal_sets_are_disconnected=all(
            not is_connected_arc(x) for x in winning_sets
        ),
        example_set= list(example_set),
        example_set_is_sufficient=example_set in winning_sets,
        best_single_site=dict(
            site=best_single_site,
            residual_entropy_bits=best_single_entropy,
        ),
        best_pair=dict(
            sites=list(best_pair),
            residual_entropy_bits=best_pair_entropy,
        ),
        single_point_reconstructs_count=single_point_reconstructs,
        single_point_separates_zero_from_two_count=single_point_separates_zero_two,
        full_sliding_density_profiles=full_profiles,
        single_sliding_window_sufficient_count=single_window_sufficient,
        pair_sliding_windows_sufficient_count=pair_window_sufficient,
        correlation_controls=dict(
            candidate_correlators=len(point_pairs),
            unlike_work_pairs=len(unlike_work_pairs),
            one_correlator_sufficient=corr_one_sufficient,
            two_correlators_sufficient=corr_two_sufficient,
            three_correlators_sufficient=corr_three_sufficient,
            one_point_plus_one_correlator_sufficient=point_plus_corr_sufficient,
            tested_three_correlator_sets=math.comb(len(point_pairs), 3),
        ),
        interpretation_limit=(
            "Finite one-point a1-density observations in the specified 42-word model; "
            "not a proof of nonlocality and not a laboratory detector implementation."
        ),
        assertions=dict(
            complete_subset_table=(
                [sufficient_by_size[str(k)] and len(sufficient_by_size[str(k)])
                 or 0 for k in range(1, 9)]
                == [0, 0, 0, 0, 0, 0, 0, 10]
            ),
            exact_minimum_and_count=(minimum == 8 and len(winning_sets) == 10),
            supplied_example_is_sufficient=example_set in winning_sets,
            no_minimal_set_is_a_connected_window=all(
                not is_connected_arc(x) for x in winning_sets
            ),
            entropy_and_best_readouts=(
                abs(entropy_before - 2.1105961389266823) < 1e-12
                and best_single_site == 22
                and abs(best_single_entropy - 1.850189028753583) < 1e-12
                and best_pair == (11, 21)
                and abs(best_pair_entropy - 1.5264706975036604) < 1e-12
                and work_hist.get(2, 0) == 14
                and abs(math.fsum(labels) / len(labels) - 15/7) < 1e-12
            ),
            no_single_point_reconstructs_or_separates_zero_two=(
                single_point_reconstructs == 0
                and single_point_separates_zero_two == 0
            ),
            all_full_density_profiles_reconstruct_work=all(
                item["sufficient"] and item["conditional_entropy_bits"] < 1e-12
                for item in full_profiles.values()
            ),
            no_one_or_two_sliding_windows_suffice=(
                single_window_sufficient == 0 and pair_window_sufficient == 0
            ),
            no_one_two_or_three_correlators_suffice=(
                corr_one_sufficient == 0
                and corr_two_sufficient == 0
                and corr_three_sufficient == 0
                and point_plus_corr_sufficient == 0
            ),
        ),
    )
    return result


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
    f2_groups = {}
    for row in rows:
        key = (row["F2_geometry"]["length"],
               tuple(row["F2_geometry"]["offsets"]))
        f2_groups.setdefault(key, []).append(row)
    f2_geometry_classes = Counter({key: len(value)
                                   for key, value in f2_groups.items()})
    f2_ambiguous_classes = {
        key: value for key, value in f2_groups.items()
        if len({r["work_F2"] for r in value}) > 1
    }
    f2_conditional_entropy = math.fsum(
        len(value) / len(rows) * _entropy(Counter(r["work_F2"] for r in value))
        for value in f2_groups.values()
    )
    sensor = _initial_point_observability(rows, variable)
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
            F2_geometry_classes=[
                dict(length=key[0], offsets=list(key[1]), count=len(value),
                     work_F2_histogram=dict(sorted(Counter(
                         r["work_F2"] for r in value).items())))
                for key, value in sorted(f2_groups.items())
            ],
            F2_conditional_entropy_bits=f2_conditional_entropy,
            F2_geometry_determines_work=(len(f2_ambiguous_classes) == 0),
            F2_additional_point_readouts_needed=(
                0 if len(f2_ambiguous_classes) == 0 else None
            ),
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
            F2_observable_classes_reconstruct_work=(
                len(f2_groups) == 20
                and len(f2_ambiguous_classes) == 0
                and f2_conditional_entropy < 1e-12
                and sum(f2_geometry_classes.values()) == 42
            ),
            local_readout_search_executed=(
                sensor["minimum_points"] == 8
                and sensor["number_of_minimal_sufficient_sets"] == 10
            ),
            local_readout_sets_are_valid=all(sensor["assertions"].values()),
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
