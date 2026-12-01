"""Observer only. These names and payload histories are inaccessible to routing.py."""
from emitter import R


def seam(up, down):
    return R.join(R.right(up), R.left(down))


def read_contact(index, goals, before_Q, after_Q, existed, present):
    source = goals[index]
    u, e, l, v, p = (source[k] for k in ("U","E","L","V","P"))
    labels = {n: f"{key}{i}" for i,g in enumerate(goals) for key,n in g.items()}
    previous = {v:u for u,v in before_Q.items()}
    own = seam(u,l)
    wire = seam(p,e)
    actual_probe = seam(previous[l],l)
    actual_signal = seam(previous[e],e) if present else None
    assert after_Q[actual_probe] & 1
    if present:
        assert after_Q[actual_signal] & 4
    assert wire in after_Q and bool(after_Q[wire] & 4) == present
    return dict(split_seen=True, issued=existed, signal_before_Q=present,
                E_to=labels.get(before_Q[e],"other"), U_to=labels.get(before_Q[u],"other"),
                own_pair=(before_Q[u],before_Q[e])==(l,v),
                mixed=any(before_Q[k] in set(goals[1-index].values()) for k in (e,u)),
                probe_seam=f"J({labels.get(previous[l],'other')},L{index})",
                own_probe_word=after_Q.get(own), own_probe=actual_probe==own,
                signal_seam=f"J({labels.get(previous[e],'other')},E{index})" if present else None,
                wire_word=after_Q[wire], own_wire=(actual_signal==wire) if present else None)
