"""Select protocols by the objects they actually consume."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def affected(spec, paths):
    roots=['experiments/'+spec['id']+'/', 'tools/', 'schemas/', '.github/workflows/', 'tests/']
    roots += ['provenance/'+s+'/' for s in spec['sources']]
    exact={'requirements-ci.txt','architecture/interfaces.json','architecture/program.json',
           'catalog/questions.json','catalog/intake.json',*('questions/'+q+'.md' for q in spec['question_ids'])}
    exact.update(spec.get('code_paths', []))
    exact.update(spec.get('data_paths', []))
    return paths is None or any(p in exact or p.startswith(tuple(roots)) for p in paths)


if __name__ == '__main__':
    base=os.getenv('BASE')
    paths=None
    if base and base!='0'*40:
        if not re.fullmatch('[0-9a-f]{40}',base):
            sys.exit('Invalid base revision')
        paths=subprocess.check_output(['git','diff','--name-only',base+'...HEAD'],text=True).splitlines()
    for p in sorted(Path('experiments').glob('*/protocol.json')):
        spec=json.loads(p.read_text())
        if affected(spec,paths):
            print('Testing '+spec['id'],flush=True)
            profile=spec.get('pr_profile','fast')
            if profile not in spec.get('profiles', []):
                sys.exit('Invalid pr_profile for '+spec['id'])
            subprocess.run([sys.executable,'tools/reproduce.py',spec['id'],'--profile',profile],check=True)
