"""Verify loss of classifier agreement after damaging the output or swapping the opening."""
import copy
import sys
from pathlib import Path
import trial

root=Path(sys.argv[1])
book=trial.get(root/'public.json')
raw=trial.get(root/'readings.json')
key=trial.get(root/'private.json')
commit=trial.get(root/'01-commit.json')
frozen=trial.get(root/'locked-verdict.json')
on=next(i for i,b in key['blocks'].items() if b['mode']=='on')
damaged=copy.deepcopy(raw)
word=damaged[on]['O1']
damaged[on]['O1']=str(1-int(word[0]))+word[1:]
assert trial.blind(book,damaged)[on]['O1']=='unclassified'
assert trial.h(trial.data(damaged))!=trial.get(root/'02-acquisition.json')['readings_sha256']
false_key=copy.deepcopy(key)
b=false_key['blocks'][on]
b['source']='B' if b['source']=='A' else 'A'
assert trial.h(trial.data(false_key))!=commit['key_sha256']
try:
    trial.score(book,false_key,frozen,commit)
except AssertionError:
    pass
else:
    raise SystemExit('incorrect assignment accepted')
print('one damaged reading and a swapped source assignment both detected')
