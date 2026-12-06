"""Extended deterministic audit of R135 two-step ADD dynamics."""
from __future__ import annotations
from itertools import product
import numpy as np
from r135_add_engine import forward, interact, named

WORDS=("111111221212222222112121","111112111121222221222212","00121221","22121001")
PATTERNS=("12","21","212","121","2121","1212")


def cyc(word, pattern):
    n,k=len(word),len(pattern)
    return sum(tuple(word[(i+j)%n] for j in range(k))==tuple(map(int,pattern)) for i in range(n))


def counts(word, mode="cyclic"):
    s="".join(map(str,word))
    if mode=="cyclic": return {p:cyc(word,p) for p in PATTERNS}
    if mode=="linear_overlap":
        return {p:sum(s[i:i+len(p)]==p for i in range(len(s)-len(p)+1)) for p in PATTERNS}
    if mode=="linear_nonoverlap": return {p:s.count(p) for p in PATTERNS}
    raise ValueError(mode)


def l2(n,c):
    return n-2*c["12"]+c["21"]+c["212"]+c["121"]-c["2121"]


def expected(word):
    c=counts(word)
    return {"merges":c["12"]-c["212"]-c["121"]+c["2121"],"splits":c["21"],"counts":c}


def observed(word, eps=(1,-1)):
    x=forward(named(tuple(map(int,word))),eps)
    split={3<<(2*j):((1<<(2*j),2<<(2*j)) if e==1 else (2<<(2*j),1<<(2*j))) for j,e in enumerate(eps)}
    merge={v:k for k,v in split.items()}
    n=len(x)
    starts={i for i in range(n) if n>1 and (x[i][1],x[(i+1)%n][1]) in merge}
    split_sites={i for i in range(n) if x[i][1] in split}
    y=interact(x,eps)
    return {"merges":len(starts),"splits":len(split_sites),"L1":n,"L2":len(y),
            "masks_after_F1":sorted({m for _,m in x})}


def channel_check(word, steps=8):
    a=named(tuple(map(int,word))); b=named(tuple(map(int,word)))
    seen={m for _,m in a}; equal=True
    for _ in range(steps):
        equal=equal and (a==b)
        seen.update(m for _,m in a); seen.update(m for _,m in b)
        a=forward(a,(1,)); b=forward(b,(1,-1))
    equal=equal and (a==b)
    seen.update(m for _,m in a); seen.update(m for _,m in b)
    return equal,seen


def bounded_21_search():
    out={}; words=[tuple(map(int,s)) for s in WORDS[:2]]
    for mode in ("cyclic","linear_nonoverlap","linear_overlap"):
        ca,cb=(counts(w,mode) for w in words); hits=[]
        for coef in product(range(-3,4),repeat=6):
            va=24+sum(coef[i]*ca[p] for i,p in enumerate(PATTERNS))
            vb=24+sum(coef[i]*cb[p] for i,p in enumerate(PATTERNS))
            if va==21 and vb==21: hits.append(coef)
        out[mode]={"coefficient_range":[-3,3],"basis_order":list(PATTERNS),
          "candidate_vectors_tested":117649,"vectors_returning_21_21":len(hits),
          "first_8_hit_vectors":[list(x) for x in hits[:8]]}
    return out


def run_audit():
    ex={"words_tested":0,"event_count_mismatches":0,"second_interaction_length_mismatches":0,
        "single_vs_two_channel_full_state_mismatches":0,"mask_support_violations":0,"maximum_mask_value_seen":0}
    for n in range(1,8):
        for w in product(range(3),repeat=n):
            ex["words_tested"]+=1; e=expected(w); o=observed(w)
            if (e["merges"],e["splits"])!=(o["merges"],o["splits"]): ex["event_count_mismatches"]+=1
            if o["L2"]!=l2(n,e["counts"]): ex["second_interaction_length_mismatches"]+=1
            eq,seen=channel_check(w)
            if not eq: ex["single_vs_two_channel_full_state_mismatches"]+=1
            if not seen.issubset({0,1,2,3}): ex["mask_support_violations"]+=1
            ex["maximum_mask_value_seen"]=max(ex["maximum_mask_value_seen"],max(seen,default=0))
    rng=np.random.default_rng(0)
    rand={"seed":0,"lengths":[9,12,24,40],"words_per_length":200,"words_tested":0,
          "formula_vs_F2_length_mismatches":0,"single_vs_two_channel_full_state_mismatches":0,"mask_support_violations":0}
    for n in rand["lengths"]:
        for _ in range(200):
            w=tuple(int(x) for x in rng.integers(0,3,n)); rand["words_tested"]+=1
            e=expected(w); x=forward(forward(named(w),(1,-1)),(1,-1))
            if len(x)!=l2(n,e["counts"]): rand["formula_vs_F2_length_mismatches"]+=1
            eq,seen=channel_check(w)
            if not eq: rand["single_vs_two_channel_full_state_mismatches"]+=1
            if not seen.issubset({0,1,2,3}): rand["mask_support_violations"]+=1
    events=[]; orbits=[]
    for text in WORDS:
        w=tuple(map(int,text)); e=expected(w); o=observed(w)
        events.append({"word":text,"L0":len(w),"L1":o["L1"],
          "predicted_merges":e["merges"],"observed_merges":o["merges"],
          "predicted_splits":e["splits"],"observed_splits":o["splits"],
          "L2_from_events":o["L2"],"L2_from_word_identity":l2(len(w),e["counts"]),
          "masks_after_F1":o["masks_after_F1"]})
        x=named(w); lens=[len(x)]
        for _ in range(4): x=forward(x,(1,-1)); lens.append(len(x))
        orbits.append({"word":text,"lengths_F0_to_F4":lens,"raw_word_L2_formula":l2(len(w),counts(w))})
    seed=named((8,4)); di,si=interact(seed,(1,-1)),interact(seed,(1,)); df,sf=forward(seed,(1,-1)),forward(seed,(1,))
    positive={"initial_masks":[8,4],"two_channel_interaction_length":len(di),
      "two_channel_interaction_masks":[m for _,m in di],"one_channel_interaction_length":len(si),
      "one_channel_interaction_masks":[m for _,m in si],"two_channel_forward_length":len(df),
      "two_channel_forward_masks":[m for _,m in df],"one_channel_forward_length":len(sf),
      "one_channel_forward_masks":[m for _,m in sf],"distinguishes_second_channel":df!=sf}
    return {"audit":"R135_SECOND_STEP_EVENTS_AND_CHANNEL_SUPPORT",
      "source_commit":"vm-lab@008436d070a4fa31e43dc7e67975af12e8ad91b8",
      "engine_source_commit":"vm-lab@008436d070a4fa31e43dc7e67975af12e8ad91b8",
      "transition":"forward=transport(interact(state, eps), channels=len(eps))",
      "initial_domain":"cyclic words over integer labels {0,1,2}; masks initially equal labels",
      "exhaustive":{"lengths":[1,7],**ex},"seeded_random":rand,
      "witness_second_step_events":events,"channel2_activation_positive_control":positive,
      "witness_orbits":orbits,
      "later_step_observation":{"A_B_equal_length_after_F3":orbits[0]["lengths_F0_to_F4"][3]==orbits[1]["lengths_F0_to_F4"][3],
        "A_B_different_length_after_F4":orbits[0]["lengths_F0_to_F4"][4]!=orbits[1]["lengths_F0_to_F4"][4],
        "warning":"The raw-word L2 identity is a two-step statement on the declared initial domain; it is not a recurrence on arbitrary structured post-F states."},
      "small_integer_21_21_search":bounded_21_search(),
      "interpretation_limits":[
        "The two-channel call eps=(1,-1) reduces exactly to eps=(1,) on the declared initial domain because masks remain in {0,1,2,3}; channel-2 bits 2 and 3 never occur.",
        "The formula is verified for the second transition from raw ternary words, not asserted for F3 or later transitions.",
        "The 21/21 search counts arbitrary coefficient vectors in a bounded six-statistic linear family; its hits are not candidate derivations and do not identify the missing source routine.",
        "The full upstream vm-lab verify.py campaign is not rerun; the pinned transition primitives are locally executed."]}


if __name__=="__main__":
    import argparse, json
    from pathlib import Path
    parser=argparse.ArgumentParser(); parser.add_argument("--output",type=Path); args=parser.parse_args()
    rendered=json.dumps(run_audit(),indent=2,ensure_ascii=False)+"\n"
    if args.output: args.output.parent.mkdir(parents=True,exist_ok=True); args.output.write_text(rendered,encoding="utf-8")
    print(rendered,end="")
