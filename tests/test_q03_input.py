"""The Q10 input must contain values from the successful Q03 calculation."""
from fractions import Fraction
import json
from pathlib import Path
import runpy
import unittest


def read(path):
    return json.loads(Path(path).read_bytes())


class Q03Input(unittest.TestCase):
    def test_received_values_match_run(self):
        output_id = 'marked_circle_gap_ratio'
        self.assertIn(output_id, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{output_id}.json')
        self.assertEqual((packet['producer'], packet['consumer']), ('Q-03', 'Q10'))
        manifest = read(packet['source_manifest'])
        self.assertEqual(manifest['status'], 'passed')
        self.assertEqual(manifest['experiment_id'], 'EXP-q03-marked-circle')
        source = read(packet['source_stdout'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        self.assertEqual(packet['preparation']['u'], source['u'])
        self.assertEqual(packet['preparation']['h'], source['h'])
        self.assertEqual(packet['independent_sizes'], source['independent_sizes'])
        self.assertEqual(packet['contact_shift_g2_minus_g1'], source['contact_shift'])
        for row, actual in zip(packet['profiles'], source['preparations'], strict=True):
            self.assertEqual((row['g'], row['R'], row['C']),
                             (actual['g'], actual['continuum_ratio'], actual['predicted_coefficient']))
            residuals = [abs(m['coefficient_residual']) for m in actual['matrices']
                         if m['N'] in packet['independent_sizes']]
            self.assertEqual(row['max_abs_coefficient_residual'], max(residuals))

    def test_paired_distance_uses_same_named_snapshots_as_spectrum(self):
        key = 'marked_circle_paired_distance'
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{key}.json')
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'], manifest['experiment_id']), ('passed', packet['experiment']))
        source = read(packet['source_stdout'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        rows = [r for r in source['trajectories'] if r['N0'] == packet['N0']]
        self.assertEqual(len(rows), 3)
        self.assertEqual(packet['witness'], [{k: t[k] for k in ('placement', 'before', 'after')} for t in rows])
        for k in ('initial_continuum_ratios', 'extended_continuum_ratios', 'shift_limit', 'fresh_predictions'):
            self.assertEqual(packet[k], source[k])

    def test_two_point_witness_matches_field_run(self):
        key = 'marked_circle_two_point'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['experiment_id'], manifest['status']), (packet['experiment'], 'passed'))
        self.assertEqual(data, manifest['diagnostics']['details'])
        self.assertEqual(packet['witness'], [r for r in data['rows'] if r['N0'] == packet['N0']])
        self.assertEqual(packet['max_fraction_error'], data['max_fraction_error'])

    def test_split_conductance_delivers_both_laws_and_geometric_readout(self):
        key = 'marked_circle_split_conductance'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        source = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['experiment_id'], manifest['status']), (packet['experiment'], 'passed'))
        self.assertEqual(manifest['source']['commit'], packet['forecast_commit'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        self.assertEqual(packet['witness'], [r for r in source['rows'] if r['N0'] == 24])
        self.assertEqual([p['placement'] for p in packet['witness']], ['reference', 'holdout'])

    def test_pulse_handoff_contains_both_placements_and_direction_controls(self):
        key = 'marked_circle_split_pulse'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        source = read(packet['source_stdout'])
        self.assertEqual(read(packet['source_manifest'])['status'], 'passed')
        self.assertEqual(packet['witness'], source['rows'])
        self.assertEqual([r['placement'] for r in source['rows']], ['reference', 'holdout'])
        for r in source['rows']:
            self.assertEqual(len(r['delayed']), 8)
            for shot in r['delayed']:
                t2, t4 = shot['detected_at_2F_4F']
                self.assertEqual(t2, shot['launched_toward'] and shot['path'] == 'intact')
                self.assertEqual(t4, shot['launched_toward'] and shot['path'] == 'split')

    def test_reservoir_flux_and_unread_collision_are_handed_off_together(self):
        key = 'marked_circle_split_reservoir'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'], manifest['source']['commit']), ('passed', packet['experiment_commit']))
        source = read(packet['source_stdout'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        self.assertEqual(len(packet['witness']), 2)
        for item, actual in zip(packet['witness'], source['rows'], strict=True):
            self.assertEqual(item['placement'], actual['placement'])
            self.assertEqual(item['ratio_split_over_intact'], actual['ratio_split_over_intact'])
            for name, evidence in item['paths'].items():
                measured = actual['path'][name]
                self.assertEqual(evidence['contact'], measured['contact'])
                first = measured['blocks_from_free_snapshot'][0]
                self.assertEqual(evidence['first_period_outcomes'], first)
                self.assertEqual(first['both']['reason'], 'drive_changed_named_edges')
                self.assertEqual(first['both']['stop'], 1 if name == 'intact' else 3)
                self.assertEqual(evidence['contact']['independent']['windows'], {})
                for d_text, reported in evidence['independent_first_period_odd_G_for_any_common_completion'].items():
                    d = Fraction(d_text)
                    p, q = Fraction(1,4)+d/2, Fraction(1,4)-d/2
                    self.assertEqual(Fraction(evidence['contact']['independent']['first_refusal']
                                              ['mass_at_first_tick'][d_text]), p*q)
                    # The unread (both) and empty trajectories have equal weights at +/-d.
                    signed_single = p*(1-q) - q*(1-p)
                    g = [signed_single*(l-r)/(2*d*4) for l,r in
                         zip(first['left']['counts'][-1][:2], first['right']['counts'][-1][:2], strict=True)]
                    self.assertEqual([str(x) for x in g], reported)
                    self.assertEqual(g, [Fraction(1,4)]*2)

    def test_two_period_forecast_collects_all_sixteen_history_weights(self):
        spec = read('experiments/EXP-q03-split-reservoir/second_period_forecast.json')
        baseline = Fraction(spec['baseline_G'])
        reference_D = spec['D_for_baseline_G']
        shots = ('none', 'left', 'right', 'both')
        for row in read(spec['existing_run'])['rows']:
            for path in row['path'].values():
                blocks = path['blocks_from_free_snapshot']
                for side in (0, 1):
                    for delta_text, predicted in spec['coefficient_of_D_minus_2'].items():
                        delta = Fraction(delta_text)
                        for periods, observable in (((1,), 'second_period_G'), ((0, 1), 'eight_step_G')):
                            coeff = {key: Fraction(0) for key in (
                                'measured', 'first_both', 'second_free_both', *('after_both_'+s for s in shots))}
                            for sign in (1, -1):
                                p = Fraction(1, 4) + sign*delta/2
                                q = Fraction(1, 4) - sign*delta/2
                                weights = dict(zip(shots, ((1-p)*(1-q), p*(1-q), (1-p)*q, p*q), strict=True))
                                self.assertEqual(weights['both'], Fraction(predicted['both_probability']))
                                for first in shots:
                                    for second in shots:
                                        w = sign*weights[first]*weights[second]/(2*delta*4*len(periods))
                                        if 0 in periods:
                                            if first == 'both':
                                                coeff['first_both'] += w
                                            else:
                                                coeff['measured'] += w*blocks[0][first]['counts'][-1][side]
                                        if first == 'both':
                                            coeff['after_both_'+second] += w
                                        elif second == 'both':
                                            coeff['second_free_both'] += w
                                        else:
                                            coeff['measured'] += w*blocks[1][second]['counts'][-1][side]
                            a = Fraction(predicted[observable])
                            self.assertEqual(coeff.pop('after_both_left'), a)
                            self.assertEqual(coeff.pop('after_both_right'), -a)
                            self.assertEqual(coeff.pop('measured'), baseline-reference_D*a)
                            self.assertTrue(all(v == 0 for v in coeff.values()))

    def test_collision_flux_preserves_port_residuals_and_balanced_boundary_currents(self):
        key = 'marked_circle_collision_flux'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        source = {}
        for kind, paths in packet['sources'].items():
            manifest = read(paths['manifest'])
            raw = read(paths['stdout'])
            self.assertEqual(manifest['status'], 'passed')
            self.assertEqual(raw, manifest['diagnostics']['details'])
            source[kind] = {(r['placement'],r['path']): r for r in raw['rows']}
        self.assertEqual(len(packet['witness']), 4)
        for case in packet['witness']:
            which = case['placement'],case['path']
            port, flux = (source[k][which] for k in ('port','moving_boundary'))
            self.assertEqual(case['fork_digest'], port['collision_state_after_4F'])
            self.assertEqual(case['port_residuals'], port['local_residual_counts'])
            self.assertEqual(case['port_D'], port['D'])
            self.assertEqual(case['D'], flux['D'])
            self.assertEqual(case['J'], flux['J'])
            self.assertEqual(case['G'], flux['G'])
            self.assertEqual(len(flux['histories']), 16)
            for shot, counts in case['second_period'].items():
                self.assertEqual(counts['full_Q'], flux['after_collision'][shot]['reads'][-1]['Q'])
                self.assertEqual(counts['stock8'], flux['after_collision'][shot]['reads'][-1]['stock'])
            for h in flux['histories']:
                accumulated = [l+r for l,r in zip(h['Q1'],h['Q2'],strict=True)]
                self.assertEqual(accumulated[0]-accumulated[1], h['stock8'])
            for d, ratios in packet['eight_step_ratios_split_over_intact'][which[0]].items():
                actual = [source['moving_boundary'][which[0],label]['G'][d]['eight']['direct']
                          for label in ('split','intact')]
                self.assertEqual(ratios, [str(Fraction(a)/Fraction(b)) for a,b in zip(*actual,strict=True)])

    def test_address_and_window_input_matches_exact_histories_and_selected_trace(self):
        key = 'marked_circle_address_duration'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'],manifest['source']['commit']), ('passed',packet['design_commit']))
        source = read(packet['source_stdout'])
        self.assertEqual(source,manifest['diagnostics']['details'])
        self.assertEqual(len(source['rows']),12)
        self.assertEqual(len(packet['rows']),3)
        for row in packet['rows']:
            cases = [r for r in source['rows'] if r['placement']==row['placement']]
            self.assertEqual(row['addresses'],[r['addresses'] for r in cases])
            self.assertEqual(len({tuple(r['addresses']) for r in cases}),4)
            self.assertTrue(row['all_address_series_identical'])
            for case in cases:
                for item,a,b in zip(row['periods'],case['paths']['intact'],case['paths']['split'],strict=True):
                    self.assertEqual(item['end'],a['end'])
                    self.assertEqual(item['histories_per_path'],4**(item['end']//4))
                    self.assertEqual(item['zero_bias_means'],{'intact':a['means']['0'],'split':b['means']['0']})
                    for d in a['G']:
                        for window in ('block','cumulative'):
                            self.assertEqual(item['ratio'][d][window],[
                                str(Fraction(x)/Fraction(y)) for x,y in zip(b['G'][d][window],a['G'][d][window],strict=True)])
                self.assertEqual(case['paths'],cases[0]['paths'])
        self.assertEqual(packet['post_hoc_trace'],runpy.run_path(packet['post_hoc_trace_code'])['run']())

    def test_crossed_bit_handoff_keeps_the_observed_null_effect(self):
        key = 'marked_circle_crossed_a1'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key,read('closure/Q10.json')['outputs']['Q-03'])
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'],manifest['source']['commit']),('passed',packet['protocol_commit']))
        self.assertEqual(data,manifest['diagnostics']['details'])
        self.assertEqual(packet['witness'],data['rows'])
        self.assertEqual(packet['comparisons'],data['comparisons'])
        self.assertFalse(packet['both_branches_exchange'])
        for prep,original,n in [('reference',0,3),('near_right',1,0)]:
            row = packet['witness'][prep]
            control, crossed = (row['branches'][k] for k in ('control','crossed'))
            self.assertEqual(control['changed'],[])
            self.assertEqual(crossed['changed'],[[control['path_at_4'][0][0],original,1-original]])
            self.assertEqual(crossed['reads'],control['reads'])
            self.assertEqual(crossed['reads'][-1]['stock'],n)
            self.assertTrue(packet['comparisons'][prep]['same_as_own_control'])

    def test_arc_intervention_handoff_matches_all_eight_trajectories(self):
        key = 'marked_circle_crossed_arc'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key,read('closure/Q10.json')['outputs']['Q-03'])
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'],manifest['source']['commit']),('passed',packet['execution_commit']))
        self.assertEqual(data,manifest['diagnostics']['details'])
        self.assertTrue(packet['exchange_in_both_directions'])
        self.assertEqual(packet['absorption_and_stock_match_by_geometry'],data['absorption_and_stock_match_by_geometry'])
        self.assertEqual(packet['collision_matches_by_geometry'],data['collision_matches_by_geometry'])
        self.assertEqual(set(packet['cases']),{'reference','near_right'})
        for name,c in packet['cases'].items():
            raw = data['cases'][name]
            self.assertEqual(c['history'],raw['history'])
            self.assertEqual(set(c['branches']),{'0','1'})
            for bit,branches in c['branches'].items():
                self.assertEqual(set(branches),{'1','2'})
                for length,branch in branches.items():
                    self.assertEqual(branch,{k:raw['branches'][bit][length][k] for k in branch})
                    self.assertEqual(len(branch['path_at_4']),int(length)+1)
                    self.assertEqual(branch['path_at_4'][0][1],int(bit))
                    self.assertEqual(branch['path_at_4'][-1][1],2)
                    self.assertEqual([r['stock'] for r in branch['reads']],
                                     [2,2,3,3] if length=='1' else [0,0,0,0])
                    self.assertEqual([r['absorbed'] for r in branch['reads']],
                                     [[0,0]]*4 if length=='1' else [[1,1],[0,0],[0,1],[0,0]])

    def test_before_i4_handoff_contains_both_material_interventions_and_native_outcomes(self):
        key = 'marked_circle_before_i4'
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{key}.json')
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'], manifest['source']['commit']), ('passed',packet['design_commit']))
        self.assertEqual(manifest['diagnostics']['details'],data)
        self.assertEqual(packet['cases'],data['cases'])
        self.assertEqual(packet['comparisons'],data['comparisons'])
        self.assertTrue(packet['full_exchange'] and data['full_exchange'])
        earlier = read(packet['geometric_comparison_stdout'])['cases']
        for name,initial in [('reference',2),('near_right',3)]:
            case = packet['cases'][name]
            for arm,value in [('control',initial),('crossed',initial^1)]:
                row = case['branches'][arm]
                self.assertEqual(row['changes'], [] if arm=='control' else [['21',initial,value]])
                self.assertEqual(row['q4_edges'],value-1)
                self.assertEqual(row['i4'], {'21':2} if value==2 else {'l(21)':1,'r(21)':2})
                self.assertEqual([r['absorbed'] for r in row['reads']],
                                 [[0,0]]*4 if value==2 else [[1,1],[0,0],[0,1],[0,0]])
                self.assertEqual([r['stock'] for r in row['reads']], [2,2,3,3] if value==2 else [0,0,0,0])
                match = packet['matched_geometric_runs'][name][arm]
                prior = earlier[name]['branches'][str(match['left_word'])][str(match['edges'])]
                self.assertEqual((row['q4_digest'],row['final_digest']),(prior['start_digest'],prior['end_digest']))

    def test_source23_handoff_retains_the_timing_counterexample(self):
        key = 'marked_circle_source23'
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{key}.json')
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'],manifest['source']['commit']),('passed',packet['execution_commit']))
        self.assertEqual(manifest['diagnostics']['details'],data)
        self.assertEqual(packet['cases'],data['cases'])
        self.assertEqual(packet['opposite_control_comparisons'],data['comparisons'])
        self.assertTrue(all(data['assertions'].values()))
        natural = data['cases']['near_right']['arms']['control']
        self.assertEqual(natural['q3_parents'],{'a1':'23','b1':'19'})
        self.assertEqual([natural['trace'][key]['23/1'] for key in ('Iprep','Q1','Q2','Q3')],
                         ['l(23)','22','v(r(21),l(22))','21'])
        for name,case in data['cases'].items():
            for arm,row in case['arms'].items():
                self.assertEqual(row['q3_parents']['b1'],'19')
                self.assertEqual(sum(x['checks'] for x in row['flux_audit']),22)
                if arm!='control':
                    cmp = data['comparisons'][name][arm]
                    delayed = (name,arm)==('reference','initial')
                    self.assertEqual(all(cmp.values()),not delayed)
                    if delayed:
                        self.assertEqual({k for k,v in cmp.items() if not v},
                                         {'named_arc','arc_words','absorbed','stock'})
        early = data['cases']['reference']['arms']['initial']
        late = data['cases']['reference']['arms']['after_initial_I']
        self.assertTrue(early['initial_I']['joined_with_zero'])
        self.assertFalse(late['initial_I']['joined_with_zero'])
        for branch,times in [(early,[8,12]),(late,[6,10])]:
            self.assertEqual((branch['q3_word'],branch['q4_edges'],branch['reads'][-1]['stock']),(3,2,0))
            self.assertEqual([(r['tick'],r['absorbed']) for r in branch['reads'] if any(r['absorbed'])],
                             [(times[0],[1,1]),(times[1],[0,1])])

    def test_right_a1_handoff_reproduces_the_reciprocal_timing_exchange(self):
        key = 'marked_circle_right_a1'
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{key}.json')
        data = read(packet['source_stdout'])
        original = read(packet['original_manifest'])
        self.assertEqual(original['source']['commit'], packet['design_commit'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'],manifest['source']['commit']),('passed',packet['execution_commit']))
        self.assertEqual(manifest['diagnostics']['details'], data)
        self.assertEqual(packet['cases'], data['cases'])
        self.assertTrue(packet['full_exchange'] and data['full_exchange'])
        self.assertEqual(packet['comparisons'], data['comparisons'])
        archive = read(packet['source_snapshots'])['cases']['reference']['arms']
        for phase, native in [('initial',3),('after_initial_I',2)]:
            case = packet['cases'][phase]
            self.assertEqual(case['q4_digest'], archive[phase]['q4_digest'])
            self.assertEqual(case['branches']['control']['reads'], archive[phase]['reads'])
            for arm, word in [('control',native),('crossed',native ^ 1)]:
                row = case['branches'][arm]
                old = original['diagnostics']['details']['cases'][phase]['branches'][arm]
                self.assertEqual(row['reads'], old['reads'])
                self.assertEqual(row['edits'], [] if arm=='control' else [[row['q4_path'][-1][0],native,word]])
                self.assertEqual([v for v,_ in row['q4_path']], [v for v,_ in archive[phase]['q4_path']])
                self.assertEqual(row['balance_checks'],22)
                fast = word==2
                expected_words = {'l(21)':8,'r(21)':4 if fast else 5}
                central = [entry['words_at_21'] for entry in row['trace'] if 'words_at_21' in entry]
                self.assertEqual(central, [expected_words, {'21':12} if fast else expected_words])
                times = [6,10] if fast else [8,12]
                self.assertEqual([(r['tick'],tags) for r,tags in zip(row['reads'],row['detected']) if any(tags)],
                                 [(times[0],['R4','L4']),(times[1],[None,'L8'])])
                self.assertEqual([r['stock'] for r in row['reads']], [0,0,0,0] if fast else [2,0,1,0])
