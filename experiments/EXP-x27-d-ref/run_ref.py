"""Counterbalanced file substitutions with fixed receiver ports."""
import argparse
from contextlib import ExitStack
import hashlib
from itertools import count, product
import json
import lzma
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import audit_ref as audit
HERE=Path(__file__).resolve().parent
sys.path.append(str(HERE.parent/"EXP-x27-d-buffer"))
from check import carrier


def invoke(command, cwd, **channels):
    p=subprocess.run([sys.executable,"-I","-B",str(HERE/"apparatus.py"),*command],
                     cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,close_fds=True,**channels)
    if p.returncode:
        raise RuntimeError(p.stderr.decode())
    return json.loads(p.stdout)


def capture(emit, work, port, serials, slot, first, budget, freshes):
    words=("01","10") if slot else ("00","11")
    with ExitStack() as stack:
        blank=stack.enter_context(carrier(work))[1]
        entries={}
        for word,replica in product(words,(0,1)):
            serial=f"D{next(serials):04d}"
            buf_w,buf_r=stack.enter_context(carrier(work))
            ref_w,ref_r=stack.enter_context(carrier(work))
            fds=(buf_w.fileno(),ref_w.fileno())
            prep=[word,first,serial,budget]
            p=invoke(["produce",*map(str,fds)],work,pass_fds=fds,input=audit.wire(prep).encode())
            emit(dict(type="producer",serial=serial,replica=replica,witness=p,
                      buf=os.pread(buf_r.fileno(),4096,0).decode(),ref=os.pread(ref_r.fileno(),4096,0).decode()))
            entries[word,replica]=dict(serial=serial,buf=buf_r,ref=ref_r,state=p["state"])
        assert len({audit.wire(e["state"]) for e in entries.values()})==1
        for (word,replica),own in entries.items():
            same=entries[word,1-replica]
            different=entries[words[1-words.index(word)],replica]
            arms=[("own",own,own)]
            if budget==6:
                arms.extend([("buf_same",same,own),("ref_empty",own,None),
                             ("both_same",same,same),("buf_other",different,own),
                             ("both_other",different,different)])
            public=audit.wire(dict(state=own["state"],slot=slot,fresh=freshes,doses=[0,1,2,3,6,7]))
            for name,buf,ref in arms:
                reader=ref["ref"] if ref else blank
                os.dup2(reader.fileno(),port.fileno(),inheritable=False)
                outcomes=invoke(["receive",public,str(port.fileno())],work,stdin=buf["buf"],
                                pass_fds=(port.fileno(),))
                emit(dict(type="receiver",target=own["serial"],arm=name,buf=buf["serial"],
                          ref=ref["serial"] if ref else None,public=public,outcomes=outcomes))


def run(profile):
    pilot=profile!="deep"
    base=Path(os.environ.get("X27_REF_OUT","build/x27-d-ref"))
    base.mkdir(exist_ok=True,parents=True)
    archive=Path(tempfile.mkdtemp(dir=base))/"evidence.jsonl.xz"
    serials=count(1)
    firsts=("10",) if pilot else audit.WORDS
    freshes=("01",) if pilot else audit.WORDS
    with open(os.devnull,"rb") as ref_port, tempfile.TemporaryDirectory() as work, lzma.open(archive,"wt",preset=2) as out:
        def emit(row):
            out.write(audit.wire(row)+"\n")
        for slot,first,budget in product((0,) if pilot else (0,1),firsts,(4,5,6)):
            capture(emit,work,ref_port,serials,slot,first,budget,freshes)
    result=audit.verify(archive,pilot)
    baseline=HERE.parents[1]/"results/RUN-20261130-4133c83b3046/evidence.jsonl.xz"
    result["previous_indistinguishable_pairs"]=audit.previous_pairs(baseline)
    return dict(**result,assertions=dict(complete=True,unique_action_ids=True,
                independent_reference=True,identical_joint_inputs=True,
                equal_bits_mismatch=True,fuel_and_native_actions=True),
                artifact=dict(name=archive.name,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                              bytes=archive.stat().st_size))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep","calibrate"),required=True)
    print(audit.wire(run(parser.parse_args().profile)))
