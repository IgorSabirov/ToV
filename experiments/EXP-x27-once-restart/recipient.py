"""Live read-only recipient. Input commands contain no worker result or predicted count."""
import json
import sys
from store_once import connect,receipts,wire


def serve():
    db=None
    seen={}
    for raw in sys.stdin:
        cmd=json.loads(raw)
        op=cmd[0]
        if op=="open":
            assert db is None
            db=connect(cmd[1],readonly=True)
            seen={}
            reply="ready"
        elif op=="sample":
            rows=receipts(db)
            current={r[0]:r for r in rows}
            assert all(current.get(i)==r for i,r in seen.items())
            new=[r[0] for r in rows if r[0] not in seen]
            seen=current
            reply=dict(rows=rows,new=new,count=len(seen))
        elif op=="close":
            db.close()
            db=None
            reply="closed"
        else:
            raise ValueError(op)
        print(wire(reply),flush=True)
    assert db is None


if __name__=="__main__":
    serve()
