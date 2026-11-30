"""Compare two independent raw logs with the frozen PR #21 forecasts."""
import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REGISTER = HERE / 'registration.json'
ARCHIVE = HERE.parents[1] / 'results/RUN-20261130-ace22f66d754/stdout.txt'
ARCHIVE_SHA = '0cfbc9a8f0606fe576b92314f17ccb123b7b619dee65ed89df600c1662d36612'
getcontext().prec = 60
D = Decimal
AREA = D('0.25')
CHI = D('0.125')


def unique_object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError('Duplicate JSON field')
    return obj


def decode(raw):
    return json.loads(raw, object_pairs_hook=unique_object, parse_float=D)


def fields(obj, names):
    if not isinstance(obj, dict) or set(obj) != set(names.split()):
        raise ValueError('Expected exactly these fields: ' + names)


def number(value):
    if not isinstance(value, (int, str, Decimal)) or isinstance(value, bool):
        raise ValueError('Expected a finite number')
    r = Fraction(str(value))
    return D(r.numerator) / D(r.denominator)


def published_record():
    data = ARCHIVE.read_bytes()
    if sha256(data).hexdigest() != ARCHIVE_SHA:
        raise ValueError('Published forecast checksum mismatch')
    return decode(data)


def selected(counts):
    if counts is None:
        return ['left', 'right']
    if not isinstance(counts, list) or any(type(n) is not int for n in counts):
        raise ValueError('Expected integer port counts [right,left]')
    if counts == [0,2]:
        return ['left']
    if counts == [2,0]:
        return ['right']
    raise ValueError('Counts incompatible with the prepared pair')


def forecast(port, hypotheses, spec):
    fields(port, 'trial_id sheet generator named_seams phase counts_right_left calibration_sha256')
    if not isinstance(port['trial_id'], str) or not port['trial_id'].strip():
        raise ValueError('Missing trial_id')
    settings_hash = port['calibration_sha256']
    if (not isinstance(settings_hash, str) or len(settings_hash) != 64
            or any(c not in '0123456789abcdef' for c in settings_hash)):
        raise ValueError('Invalid calibration SHA-256')
    return port_values(port,hypotheses,spec)


def port_values(port,hypotheses,spec):
    setup = spec['area_trigger']
    if (port['sheet'] != setup['sheet'] or port['generator'] != setup['generator_on_both_sides']
            or port['phase'] != spec['port_register']['phase']
            or not isinstance(port['named_seams'], list)
            or sorted(port['named_seams']) != sorted(spec['preparation']['seams'])):
        raise ValueError('Wrong sheet, generator, named seams or acquisition phase')
    return {d:hypotheses[d] for d in selected(port['counts_right_left'])}


def interval(a, b, delta, chi_lo, chi_hi):
    margin = 2 * delta
    if min(a,b) <= margin:
        raise ValueError('Intervals must exceed twice the tick error')
    lo = (b-margin) / ((a+margin) * (1+2*chi_hi).sqrt())
    hi = (b+margin) / ((a-margin) * (1+2*chi_lo).sqrt())
    return lo,hi


def area_allowance(excursion):
    # For A=s² within the second window: |dJ/dA| <= |R1-R0| * .30 / (4 * .25 * .9³).
    # du01 >= .25, and p² >= 1 - (17/32)*(.75²)/2 > .9² throughout the pencil.
    return {d:excursion * abs(ricci-D(3)/8) * D('.30') / (4*D('.25')*D('.9')**3)
            for d,ricci in [('left',D(17)/32),('right',D(9)/32)]}


def require_resolution(width, allowances, hypotheses):
    gap = hypotheses['left'] - hypotheses['right']
    if width + sum(allowances.values()) >= gap:
        raise ValueError('Insufficient resolution for the published branch separation')


def calibration(settings, hypotheses):
    keys = 'delta chi_lo chi_hi area_error min_first_ticks'
    fields(settings, keys)
    delta,low,high,error,amin = [number(settings[k]) for k in keys.split()]
    if delta < 0 or not 0 <= low <= CHI <= high or error < 0 or amin <= 2*delta:
        raise ValueError('Invalid calibration or nominal recoil outside calibrated bounds')
    # Accepted area readouts contain the setpoint; allow the entire uncertainty interval.
    excursion = 2*error
    if AREA-excursion < D('.45')**2 or AREA+excursion > D('.75')**2:
        raise ValueError('Area envelope leaves the registered second window')
    allowances = area_allowance(excursion)
    largest = max(j+allowances[d] for d,j in hypotheses.items())
    # An observed first interval of amin admits a true first interval at most amin+2δ.
    bmax = largest * (1+2*high).sqrt() * (amin+2*delta) + 2*delta
    lo,hi = interval(amin,bmax,delta,low,high)
    require_resolution(hi-lo, allowances, hypotheses)
    # Equivalent finite decimals and fractions have the same commitment.
    canonical = {k:str(Fraction(str(settings[k]))) for k in keys.split()}
    digest = sha256(json.dumps(canonical, sort_keys=True, separators=(',',':')).encode()).hexdigest()
    return digest, (delta,low,high,error,amin)


def compare(port, receiver, hypotheses, *, control=False):
    fields(receiver, 'trial_id timing_origin ticks calibration area_density switching_nx')
    if receiver['trial_id'] != port['trial_id']:
        raise ValueError('Different trial IDs')
    if receiver['timing_origin'] != ('synthetic_control' if control else 'independent_probe'):
        raise ValueError('Expected independently acquired probe timestamps')
    if number(receiver['switching_nx']) != 0:
        raise ValueError('The registered simultaneous switching requires n_x=0')
    if port['counts_right_left'] is None:
        raise ValueError('Joint comparison requires observed port counts')
    digest, (delta,low,high,error,amin) = calibration(receiver['calibration'], hypotheses)
    if digest != port['calibration_sha256']:
        raise ValueError('Calibration differs from the pre-trial commitment')
    ticks = receiver['ticks']
    if not isinstance(ticks,list) or len(ticks)!=3 or any(type(t) is not int for t in ticks):
        raise ValueError('Expected three ordered integer tick readings')
    t0,t1,t2 = ticks
    a,b = D(t1-t0),D(t2-t1)
    if a < amin:
        raise ValueError('First interval shorter than the prequalified minimum')
    lo,hi = interval(a,b,delta,low,high)
    offset = abs(number(receiver['area_density']) - AREA)
    if offset > error:
        raise ValueError('Area measurement excludes the registered setpoint')
    allowances = area_allowance(offset+error)
    require_resolution(hi-lo, allowances, hypotheses)
    # The area envelope gates acquisition. Score the published points against raw bounds.
    return {d:('compatible' if lo <= j <= hi else 'rejected') for d,j in hypotheses.items()}


def score_logs(port_path, receiver_path, hypotheses, spec, port_sha256, *, control=False):
    raw_ports = port_path.read_bytes()
    if sha256(raw_ports).hexdigest() != port_sha256:
        raise ValueError('Port log differs from the forecast issued before unblinding')
    port = decode(raw_ports)
    prediction = forecast(port, hypotheses, spec)  # Port-only forecast before receiver access.
    statuses = compare(port, decode(receiver_path.read_bytes()), hypotheses, control=control)
    # Timing tests both hypotheses, including the counterfactual. Keep the selected branch first.
    return {d:statuses[d] for d in dict.fromkeys([*prediction, *hypotheses])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--profile', choices=['fast','deep'])
    modes.add_argument('--preflight', action='store_true', help='check calibration from JSON on stdin')
    modes.add_argument('--trial', type=Path, metavar='PORTS', help='emit forecast before unblinding')
    modes.add_argument('--score', type=Path, nargs=2, metavar=('PORTS','RECEIVER'))
    parser.add_argument('--port-sha256', help='port receipt fixed before unblinding')
    args = parser.parse_args()
    if bool(args.score) != bool(args.port_sha256):
        parser.error('--score requires --port-sha256 from the issued forecast')
    record = published_record()
    hypotheses = {r['direction']:record['forecasts'][key]['J'] for key,r in record['receipts'].items()}
    spec = decode(REGISTER.read_bytes())
    if args.preflight:
        digest,_ = calibration(decode(sys.stdin.read()), hypotheses)
        print(digest)
    elif args.trial:
        raw_ports = args.trial.read_bytes()
        ports = decode(raw_ports)
        if 'trial' in ports:
            # Existing PR #21 port-only records can still issue their original forecast.
            fields(ports, 'trial sheet named_seams phase area_density generator counts_right_left')
            if number(ports['area_density']) != AREA:
                raise ValueError('Wrong archived trigger')
            if not isinstance(ports['trial'],str) or not ports['trial'].strip():
                raise ValueError('Missing trial ID')
            values = port_values(ports,hypotheses,spec)
            print(json.dumps({'trial':ports['trial'], 'inputs':ports,
                              'registration_sha256':record['registration_sha256'],
                              'J':{d:float(j) for d,j in values.items()}}))
            return True
        values = forecast(ports, hypotheses, spec)
        print(json.dumps({'trial_id':ports['trial_id'], 'calibration_sha256':ports['calibration_sha256'],
                          'port_sha256':sha256(raw_ports).hexdigest(),
                          'registration_sha256':sha256(REGISTER.read_bytes()).hexdigest(),
                          'J':{d:float(j) for d,j in values.items()}}))
    elif args.score:
        print(json.dumps(score_logs(*args.score,hypotheses,spec,args.port_sha256)))
    else:
        from controls import run_controls
        checks = run_controls(sys.modules[__name__], hypotheses, spec)
        print(json.dumps({'assertions':checks,'evidence':'synthetic_controls_only'}))
        return all(checks.values())
    return True


if __name__=='__main__':
    try:
        raise SystemExit(0 if main() else 1)
    except (OSError, ValueError, TypeError, ArithmeticError) as exc:
        sys.exit(str(exc))
