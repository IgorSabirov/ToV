"""Regression controls on synthetic acquisition records, without running the optical model."""
from hashlib import sha256
from decimal import Decimal as D
import json
from tempfile import TemporaryDirectory
from pathlib import Path


def refused(fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except ValueError:
        return True
    return False


def run_controls(reader, hypotheses, spec):
    folder = reader.HERE / 'controls'
    left = {'left':'compatible', 'right':'rejected'}
    right = {'left':'rejected', 'right':'compatible'}
    checks = {}
    for tag,expected in [('A',left),('B',right)]:
        ports = folder / (tag+'-ports.json')
        receiver = folder / (tag+'-receiver.json')
        digest = sha256(ports.read_bytes()).hexdigest()
        checks['raw_control_'+tag] = reader.score_logs(ports,receiver,hypotheses,spec,digest,
                                                       control=True)==expected
        checks['synthetic_blocked_'+tag] = refused(reader.score_logs,ports,receiver,hypotheses,spec,digest)
    port = reader.decode((folder/'A-ports.json').read_bytes())
    sample = reader.decode((folder/'A-receiver.json').read_bytes())
    def assess(**changes):
        return reader.compare(port,dict(sample,**changes),hypotheses,control=True)
    checks['common_offset'] = assess(ticks=[t+10**30 for t in sample['ticks']])==left
    checks['disagreement_preserved'] = reader.compare(dict(port,counts_right_left=[2,0]),
                                                      sample,hypotheses,control=True)==left
    checks['both_rejected'] = set(assess(ticks=[0,1000,2500]).values())=={'rejected'}
    checks['independence'] = all(refused(assess,**c) for c in [
        {'timing_origin':'computed_from_ports'},{'trial_id':'different'},
        {'counts_right_left':[0,2]}, {'J_bounds':[1.2,1.3]}, {'area_density':'0.24'},
        {'switching_nx':1}])
    checks['port_file_separation'] = refused(reader.forecast,dict(port,ticks=[0,1,2]),hypotheses,spec)
    checks['insufficient_or_invalid_ticks'] = all(refused(assess,ticks=t) for t in
        [[0,999,2383],[0,1000,1001],[0,1000,999],[0,1000],[0,True,2383]])
    checks['independent_calibration'] = refused(assess,calibration=dict(sample['calibration'],delta=0))
    checks['budget_preflight'] = all(refused(reader.calibration,dict(sample['calibration'],**c),
                                              hypotheses) for c in [
        {'delta':2},{'chi_hi':'1/4'},{'area_error':'0.03'},
        {'min_first_ticks':2},{'chi_lo':'1/4'},{'delta':-1}])
    bounds = reader.interval(D(1000), D(1372), D(1), D(0), D(5)/8)
    checks['opposite_tick_and_recoil_extrema'] = bounds==(D(1370)/1503, D(1374)/998)
    shifted = reader.interval(D(1001),D(1371),D(0),D(1)/8,D(1)/8)
    nominal = reader.interval(D(1000),D(1372),D(0),D(1)/8,D(1)/8)
    checks['middle_tick_bias'] = D('.0021') < nominal[0]-shifted[0] < D('.0022')
    # Exact integer readouts on a finer grid, with only the quantization bound.
    for tag,direction in [('A','left'),('B','right')]:
        fine = dict(sample['calibration'],min_first_ticks=10**12,delta='1/2')
        digest,_ = reader.calibration(fine,hypotheses)
        a = 10**12
        b = round(hypotheses[direction]*D('1.25').sqrt()*a)
        raw = dict(sample,ticks=[0,a,a+b],calibration=fine)
        ports = dict(port,counts_right_left=[0,2] if tag=='A' else [2,0],calibration_sha256=digest)
        checks['fine_ticks_'+tag] = reader.compare(ports,raw,hypotheses,control=True)==(
            left if tag=='A' else right)
    # Temporary CLI-format records exercise the external acquisition route and its receipt.
    with TemporaryDirectory() as tmp:
        ports = Path(tmp) / 'ports.json'
        receiver = Path(tmp) / 'receiver.json'
        ports.write_text(json.dumps(port))
        digest = sha256(ports.read_bytes()).hexdigest()
        receiver.write_text(json.dumps(dict(sample,timing_origin='independent_probe')))
        checks['public_route'] = reader.score_logs(ports,receiver,hypotheses,spec,digest)==left
        ports.write_text(json.dumps(dict(port,counts_right_left=[2,0])))
        receiver.unlink()
        checks['changed_ports_before_receiver_access'] = refused(
            reader.score_logs,ports,receiver,hypotheses,spec,digest)
    return checks
