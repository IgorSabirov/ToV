"""Named ring and a specified lift of matter and receiver slots through its next F."""
from pathlib import Path
import runpy
import numpy as np
from scipy.linalg import block_diag

EXPERIMENTS = Path(__file__).resolve().parents[1]
previous = runpy.run_path(str(EXPERIMENTS / "EXP-q02-port-energy/check.py"))
ref = runpy.run_path(str(EXPERIMENTS / "EXP-r130-crosscheck/r130_reference.py"))
matrix = previous["matrix"]
I = np.eye(2)
EC, EP, G = previous["EC"], previous["EP"], previous["HOP"]
ROOT2 = np.sqrt(2.)
EPS = (1,-1)


def name(term):
    return tuple(name(a) for a in term) if isinstance(term,list) else term


def rotate(rows, start):
    i = next(i for i,r in enumerate(rows) if r[0]==start)
    return rows[i:]+rows[:i]


def initial(event):
    rows = [(name(r["name"]), r["label"], matrix(r["link"])) for r in event["rows"]]
    assert tuple(r[1] for r in rows)==(2,12,1) and rows[0][0]==name(event["mark"])
    state = np.zeros(12,complex)
    state[:2] = previous["returned_states"](event)["loop"]
    a = (4*I+3j*previous["X"])/5
    if event["frame"]=="rotated":
        # The former Y reader inherits the old C frame. Choose an independent new right frame.
        ky = (3*I+4j*previous["X"])/5
        kd = (3*I+4j*previous["Y"])/5
        a = ky@a@kd.conj().T
    return rows, state, a


def rewrite_rows(rows, a, order):
    x,y,z = [r[0] for r in rows]
    left,right,join = (ref[k] for k in ("left","right","join"))
    current = list(rows)
    for action in order:
        if action=="S":
            (uy,label,edge),*rest = rotate(current,y)
            assert (uy,label)==(y,12)
            current=[(left(y),8,a),(right(y),4,a.conj().T@edge),*rest]
        elif action=="M":
            (uz,lz,edge_z),(ux,lx,edge_x),*rest=rotate(current,z)
            assert (uz,lz,ux,lx)==(z,1,x,2)
            current=[(join(z,x),3,edge_z@edge_x),*rest]
        else:
            raise ValueError(action)
    current=rotate(current,left(y))
    native_input=tuple(r[:2] for r in rows)
    intermediate=tuple(r[:2] for r in current)
    shifted=ref["transport"](intermediate,2)
    expected=ref["forward"](native_input,EPS)
    assert ref["equal"](intermediate,ref["interact"](native_input,EPS))
    assert ref["equal"](shifted,expected) and ref["equal"](ref["backward"](shifted,EPS),native_input)
    assert [l for _,l in shifted]==[12,1,2]
    return current, [(*out,r[2]) for out,r in zip(shifted,current)]


def embed(a, uz):
    # Input X,Y,Z. Output L,R,Mbright,Mrelative and ports L,R,M:Z,M:X.
    zero=np.zeros((2,2))
    node=np.block([[zero,I/ROOT2,zero], [zero,a.conj().T/ROOT2,zero],
                   [uz/ROOT2,zero,I/ROOT2], [-uz/ROOT2,zero,I/ROOT2]])
    port=np.block([[zero,I/ROOT2,zero], [zero,a.conj().T/ROOT2,zero],
                   [zero,zero,I], [uz,zero,zero]])
    return block_diag(node,port)


def local_steps(rows, state, a, order):
    # Apply each local action to actual amplitudes, without using the embedding matrix.
    x,y,z = [r[0] for r in rows]
    uz=rows[2][2]
    fields={r[0]:(node,port) for r,node,port in zip(rows,state[:6].reshape(3,2),state[6:].reshape(3,2))}
    for op in order:
        if op=="S":
            f,p=fields.pop(y)
            fields[ref["left"](y)]=(f/ROOT2,p/ROOT2)
            fields[ref["right"](y)]=(a.conj().T@f/ROOT2,a.conj().T@p/ROOT2)
        else:
            fz,pz=fields.pop(z)
            fx,px=fields.pop(x)
            aligned=uz@fx
            fields[ref["join"](z,x)]=((fz+aligned)/ROOT2,(fz-aligned)/ROOT2,pz,uz@px)
    fl,pl=fields[ref["left"](y)]
    fr,pr=fields[ref["right"](y)]
    bright,dark,pz,px=fields[ref["join"](z,x)]
    return np.concatenate([fl,fr,bright,dark,pl,pr,pz,px])


def parts(rows, merged=False, cut=False):
    n=8 if merged else 6
    k=np.zeros((n,n),complex)
    for i,(_,_,link) in enumerate(rows):
        if cut and i==1:
            continue
        j=(i+1)%len(rows)
        edge=np.zeros((2,n),complex)
        edge[:,2*i:2*i+2]=-I
        edge[:,2*j:2*j+2]=link
        k+=edge.conj().T@edge
    contact=np.eye(n,dtype=complex)*G
    if merged:
        contact[4:,4:]=G*np.kron(np.array([[1,1],[1,-1]])/ROOT2,I)
    zero=np.zeros_like(k)
    return dict(node=block_diag(EC*np.eye(n),zero),port=block_diag(zero,EP*np.eye(n)),
                hopping=block_diag(k,zero),contact=np.block([[zero,contact],[contact.conj().T,zero]]))


def energy(v,terms):
    each={part:float(np.vdot(v,op@v).real) for part,op in terms.items()}
    return dict(**each,total=sum(each.values()))


def readings(v):
    vport=v[len(v)//2:].reshape(-1,2)
    return (EP*np.sum(abs(vport)**2,axis=1)).tolist()
