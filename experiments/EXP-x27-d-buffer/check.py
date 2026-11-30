"""Match physical file handles across two native producers and freshly launched receivers."""
import argparse
from contextlib import ExitStack, contextmanager
import hashlib
from itertools import product
import json
import lzma
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import verify

WORKER=Path(__file__).resolve().with_name("worker.py")
WORDS=("00","01","10","11")


@contextmanager
def carrier(directory):
    fd,name=tempfile.mkstemp(dir=directory)
    with os.fdopen(fd,"wb") as write, open(name,"rb") as read:
        os.unlink(name)
        yield write,read


def invoke(args, directory, **kw):
    cmd=[sys.executable,"-I","-B",str(WORKER),*args]
    proc=subprocess.run(cmd,cwd=directory,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                        close_fds=True,check=False,**kw)
    if proc.returncode:
        raise RuntimeError(proc.stderr.decode())
    return json.loads(proc.stdout)


def run(profile):
    pilot=profile!="deep"
    base=Path(os.environ.get("X27_BUF_OUT","build/x27-d-buffer"))
    base.mkdir(parents=True,exist_ok=True)
    archive=Path(tempfile.mkdtemp(dir=base))/"evidence.jsonl.xz"
    firsts=("10",) if pilot else WORDS
    freshes=("01",) if pilot else WORDS
    assignments=(0,) if pilot else (0,1)
    with tempfile.TemporaryDirectory() as work, lzma.open(archive,"wt",preset=2) as stream:
        def emit(row):
            stream.write(verify.wire(row)+"\n")
        for slot,first,assignment,payment,budget in product((0,1),firsts,assignments,
                                                             ("late","prepaid"),(4,5)):
            with ExitStack() as stack:
                cells=[stack.enter_context(carrier(work)) for _ in range(3)]
                producers=[]
                pair=("01","10") if slot else ("00","11")
                for i,source in enumerate(pair):
                    label=("A","B")[i^assignment]
                    prep=[source,first,label,payment,budget]
                    write,read=cells[i]
                    witness=invoke(["produce",str(write.fileno())],work,
                                   pass_fds=(write.fileno(),),input=verify.wire(prep).encode())
                    raw=os.pread(read.fileno(),4096,0).decode()
                    emit(dict(type="producer",cell=raw,witness=witness))
                    producers.append(witness)
                configs=[dict(state=p["state"],slot=slot,fresh=freshes,doses=(1,2,5,6))
                         for p in producers]
                assert verify.wire(configs[0])==verify.wire(configs[1])
                for i,p in enumerate(producers):
                    arms=[("own",i)]
                    if budget==5:
                        arms += [("empty",2),("cross",1-i)]
                    for arm,j in arms:
                        public=verify.wire(configs[i])
                        outcomes=invoke(["receive",public],work,stdin=cells[j][1])
                        emit(dict(type="receiver",target=p["input"],arm=arm,public=public,
                                  source=None if j==2 else producers[j]["input"],outcomes=outcomes))
    result=verify.audit(archive,pilot)
    return dict(assertions=dict(coverage=True,blinded_inputs_equal=True,exact_bytes=True,
                named_parent=True,resource_ledger=True,fresh_native_action=True),
                **result,artifact=dict(name=archive.name,bytes=archive.stat().st_size,
                sha256=hashlib.sha256(archive.read_bytes()).hexdigest()))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","deep","calibrate"),required=True)
    print(verify.wire(run(p.parse_args().profile)))
