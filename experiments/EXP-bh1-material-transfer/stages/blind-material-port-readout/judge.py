"""Read only anonymous codewords and output readings, via stdin. No apparatus import."""
import json
import sys

payload=json.load(sys.stdin)
public=payload['codebooks']
raw=payload['readings']
if set(raw)!=set(public):
    raise ValueError('Missing blocks')
answers={}
for trial,labels in public.items():
    candidates={**labels,"dark":"0"*len(labels["A"])}
    if len(set(candidates.values()))!=3:
        raise ValueError('Ambiguous codebook')
    answers[trial]={}
    for port in ("K","O1"):
        stream=raw[trial][port]
        if len(stream)!=len(labels['A']):
            raise ValueError('Truncated port')
        matches=[name for name,seq in candidates.items() if seq==stream]
        answers[trial][port]=matches[0] if len(matches)==1 else "unclassified"
print(json.dumps(answers,sort_keys=True,indent=2))
