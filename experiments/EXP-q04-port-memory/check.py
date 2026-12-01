"""Recompute measurements from the preparations and compare with the public summary."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def execute(folder, *args):
    return subprocess.run(args, cwd=folder, capture_output=False, stdout=subprocess.PIPE,
                          check=True, text=True).stdout


def replay(path, profile):
    expected=json.loads((ROOT/'observations.json').read_text())
    two=path/'two-cells'
    shutil.copytree(ROOT/'two-cells', two)
    execute(two, sys.executable, 'verify.py')
    data=json.loads((two/'result.json').read_text())
    observed=dict(seed=data['seed'],ports=data['marked_ports'],g3=data['open_trials']['3'],
                  tail=data['tail_proof'],ring96_first_wrong=[v['first_wrong'] for v in data['ring96']],
                  four_extra_b1_first_wrong=[v['first_wrong'] for v in data['guarded_ring96']],
                  radiation=data['radiation_baseline'],guarded_radiation=data['radiation_guarded'])
    assert observed==expected['two_cells']
    checks={'four_inputs_and_interventions':True,'finite_ring_and_open_tail':True}
    dependencies={'python':platform.python_version()}
    if profile=='deep':
        for binary in ('search','guards','kernel_check'):
            execute(two, 'g++','-std=c++20','-O3',binary+'.cpp','-o',binary)
        execute(two,'./search')
        assert (two/'search.tsv').read_text().splitlines()==expected['search_counts']
        execute(two,sys.executable,'rank.py')
        execute(two,'./guards')
        execute(two,sys.executable,'return_search.py')
        execute(two,sys.executable,'crosscheck.py')
        checks['search_guard_and_kernel']=True
        dependencies['compiler']=execute(two,'g++','--version').splitlines()[0]
        six=path/'six-cell'
        shutil.copytree(ROOT/'six-cell',six)
        shutil.copyfile(ROOT.parent/'EXP-r130-crosscheck/r130_reference.py',six/'r130_reference.py')
        for name in ('prepare','experiment','native_search','stress'):
            execute(six,sys.executable,name+'.py')
        phases=json.loads(execute(six,sys.executable,'check_split_cuts.py'))
        (six/'split_cuts.json').write_text(json.dumps(phases)+'\n')
        assert json.loads((six/'summary.json').read_text())==expected['six_cells']
        assert json.loads((six/'native_summary.json').read_text())==expected['native_preparations']
        assert (phases['full_histories'],phases['histories_with_omission'])==(192,576)
        checks['original_arrivals_six_cell_and_split_phase']=True
    return dict(profile=profile,assertions=checks,dependencies=dependencies,
                ring96=observed['ring96_first_wrong'],guarded=observed['four_extra_b1_first_wrong'])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),default='fast')
    parser.add_argument('--out',type=Path,help='New directory for the full locally generated tables')
    args=parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        result=replay(args.out.resolve(),args.profile)
    else:
        with TemporaryDirectory() as folder:
            result=replay(Path(folder),args.profile)
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
