"""One actual graph rewrite, with the full state carried across its change in generator."""
import argparse
import json
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import expm
import model as m

TOL=1e-10
TIMES=(0.,.5,1.)


def size(x):
    return float(np.max(np.abs(x)))


def encode(array):
    return np.stack((array.real,array.imag),axis=-1).tolist()


def independent(h,v,t):
    step=solve_ivp(lambda _,y:-1j*(h@y),(0,t),v,method="DOP853",rtol=4e-13,atol=2e-14)
    if not step.success:
        raise RuntimeError(step.message)
    return step.y[:,-1]


def rowdata(rows):
    return [dict(name=n,label=l,outgoing=encode(link)) for n,l,link in rows]


def trajectory(event,order):
    rows,start,a=m.initial(event)
    between,after=m.rewrite_rows(rows,a,order)
    v=m.embed(a,rows[2][2])
    old=m.parts(rows)
    new=m.parts(after,merged=True)
    h,hnew=sum(old.values()),sum(new.values())
    before=expm(-1j*h)@start
    state=m.local_steps(rows,before,a,order)
    # Test the entire linear map, not just the two matter preparations.
    basis=np.eye(len(before),dtype=complex)
    staged=np.column_stack([m.local_steps(rows,col,a,order) for col in basis.T])
    pieces={part:v.conj().T@new[part]@v-old[part] for part in new}
    defect=v.conj().T@hnew@v-h
    # A unit spinor only at Y has two old incident edges. After F each external edge
    # carries half its squared norm, and the new internal edge carries zero.
    y_only=basis[:,2]
    split_only_work=float(np.vdot(y_only,defect@y_only).real)
    pre=m.energy(before,old)
    post=m.energy(state,new)
    work=post["total"]-pre["total"]
    frozen=m.readings(before)
    immediate=m.readings(state)
    cut=expm(-1j*sum(m.parts(rows,cut=True).values()))@start
    carry=v@h@v.conj().T
    mismatch=hnew@v-v@h
    error=dict(isometry=size(v.conj().T@v-basis),local_step_matrix=size(staged-v),
        staged_state=size(state-v@before),port_inheritance=size(np.array(immediate)-
            [frozen[1]/2,frozen[1]/2,frozen[2],frozen[0]]),
        nongraph_terms=max(size(pieces[k]) for k in ("node","port","contact")),
        only_hopping_jump=size(defect-pieces["hopping"]),analytic_split_witness=abs(split_only_work+1),
        work_account=abs(work-np.vdot(before,defect@before).real),
        pre_energy_conservation=abs(pre["total"]-m.energy(start,old)["total"]),
        ode_pre=size(independent(h,start,1)-before),transported_generator=size(carry@v-v@h))
    sample=[]
    for t in TIMES:
        moved=expm(-1j*t*hnew)@state
        inherited=expm(-1j*t*carry)@state
        port=m.readings(moved)
        energy=m.energy(moved,new)
        error["post_norm"]=max(error.get("post_norm",0),abs(np.vdot(moved,moved)-1))
        error["post_energy_conservation"]=max(error.get("post_energy_conservation",0),abs(energy["total"]-post["total"]))
        if t==1:
            error["ode_post"]=size(independent(hnew,state,t)-moved)
        error["continued_control"]=max(error.get("continued_control",0),
            size(inherited-v@(expm(-1j*t*h)@before)))
        sample.append(dict(s=t,ports=port,daughters=port[0]+port[1],energy=energy,
                           transported_generator_ports=m.readings(inherited)))
    # Dropping the relative material mode or the difference of the two stored port modes.
    lost_node=float(np.linalg.norm(state[6:8])**2)
    lost_port=float(m.EP*np.linalg.norm((state[12:14]-state[14:16])/np.sqrt(2))**2)
    neg=dict(dropped_relative_node_norm=lost_node,coherent_one_port_lost_energy=lost_port)
    log=dict(pre_ports=frozen,pre_energy=pre,post_energy=post,switch_work=work,
             cut_ports=m.readings(cut),negative_controls=neg,late=sample)
    witness=dict(incoming_rows=rowdata(rows),after_I=rowdata(between),after_Q=rowdata(after),
                 state_before=encode(before),state_after=encode(state))
    op=dict(rank=int(np.linalg.matrix_rank(v)),split_only_work=split_only_work,defect_eigenvalues=np.linalg.eigvalsh(defect).tolist(),
            defect_op_norm=float(np.linalg.norm(defect,2)),intertwiner_op_norm=float(np.linalg.norm(mismatch,2)))
    return log,witness,op,error


def flattened(log):
    vals=log["pre_ports"]+[log["switch_work"]]+log["cut_ports"]+list(log["pre_energy"].values())+list(log["post_energy"].values())
    for snap in log["late"]:
        vals+=snap["ports"]+list(snap["energy"].values())+snap["transported_generator_ports"]
    return np.array(vals)


def run():
    q=m.previous["load"]("closure/inputs/q02_paired_orientation.json")
    data={}
    witnesses={}
    errors={}
    op=None
    cases=set()
    checks={}
    for event in q["realizations"]:
        for order in ("MS","SM"):
            log,witness,metrics,err=trajectory(event,order)
            key=(event["case"],event["order"],event["frame"],order)
            assert key not in cases
            cases.add(key)
            label=event["case"]
            if label not in data:
                data[label]=log
            err["gauge_and_order_readings"]=size(flattened(data[label])-flattened(log))
            names=[(r["name"],r["label"]) for r in witness["after_Q"]]
            if op is None:
                op=metrics
                native=names
            err["gauge_and_order_spectrum"]=size(np.array(op["defect_eigenvalues"])-metrics["defect_eigenvalues"])
            checks["same_named_end"]=checks.get("same_named_end",True) and names==native
            for k,value in err.items():
                errors[k]=max(errors.get(k,0),float(value))
            if (event["order"],event["frame"],order)==("MS","original","MS"):
                witnesses[label]=witness
    a,b=data["A"],data["B"]
    delta=np.array(b["pre_ports"])-a["pre_ports"]
    cut=np.array(b["cut_ports"])-a["cut_ports"]
    contrasts=[]
    for i,t in enumerate(TIMES):
        p=np.array(b["late"][i]["ports"])-a["late"][i]["ports"]
        contrasts.append(dict(s=t,left=p[0],right=p[1],both_daughters=p[0]+p[1],
                              merged_old_Z=p[2],merged_old_X=p[3],all_ports=sum(p)))
    checks.update(full_input=len(cases)==16 and op["rank"]==12,
        baseline=size(delta-[0,.01503436,-.01503436])<1e-8,
        broken_loop_blind=size(cut)<TOL,
        numerical_crosschecks=max(errors.values())<TOL,
        dropping_channels_detected=all(min(log["negative_controls"].values())>TOL for log in data.values()))
    closed_all_states=op["defect_op_norm"]<TOL
    record=dict(producer="Q-02",recipient="Q10",interface="IF-Q02-Q10-TRANSPORT",
        pre_names_and_labels=[[r["name"],r["label"]] for r in q["realizations"][0]["rows"]],
        post_names_and_labels=native,post_role_order=["left daughter","right daughter","merger"],
        pre_port_order=["X:2","Y:12","Z:1"],delta_before_B_minus_A=delta.tolist(),
        contrasts_B_minus_A=contrasts,switch_work={k:log["switch_work"] for k,log in data.items()},
        energy_closed_at_switch={k:abs(log["switch_work"])<TOL for k,log in data.items()},
        energy_closed_for_all_states=closed_all_states,operator_defect_norm=op["defect_op_norm"],
        work_source=None,physical_clock=None,
        scope="One specified 12-to-16 isometry, one actual named F, rebuilt unit-weight covariant graph Laplacian, hbar=1.")
    return dict(assertions={k:bool(v) for k,v in checks.items()},dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
        cases=len(cases),error_maxima=errors,operator=op,canonical_trajectories=data,
        raw_named_ends_and_amplitudes=witnesses,cut_delta_B_minus_A=cut.tolist(),
        outputs={"q02_receiver_rewrite":record} if all(checks.values()) else {})


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()  # Both profiles exhaust this eight-row input and both rewrite orders.
    result=run()
    print(json.dumps(result,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
