"""Build labeled reachability, refine parts twice and extract shortest distinguishing words."""
from collections import deque
from kernel import CONT, GAP, Leaf, POLICIES, commands, preparations, step


def intern(table, x):
    if x not in table:
        table[x] = len(table)
    return table[x]


def colors(signatures):
    table = {}
    return [intern(table,s) for s in signatures]


def equivalent_partitions(left,right):
    return len(set(zip(left,right))) == len(set(left)) == len(set(right))


class Graph:
    def __init__(self, pilot=False):
        self.ids = {}
        self.states = []
        self.edges = []
        self.leaf_index = {}
        self.signals = {}
        def node(s):
            if s not in self.ids:
                self.ids[s] = len(self.states)
                self.states.append(s)
            return self.ids[s]
        self.roots = [node(s) for s in preparations(pilot)]
        for s in self.states:
            outgoing = []
            for cmd in commands(s):
                signal, dst = step(s,cmd)
                target = (-1-intern(self.leaf_index,dst.result)) if isinstance(dst,Leaf) else node(dst)
                outgoing.append((cmd,intern(self.signals,signal),target))
            self.edges.append(outgoing)
        self.lookup = [{a:(o,k) for a,o,k in row} for row in self.edges]
        self.signal_values = list(self.signals)
        self.leaves = list(self.leaf_index)
        self.observations = [(s.stage,s.readiness) for s in self.states]

    def signature(self,i,partition):
        return (self.observations[i],tuple((a,o,k if k<0 else partition[k])
                                          for a,o,k in self.edges[i]))

    def refine(self):
        order = sorted(range(len(self.states)), key=lambda i:(self.states[i].stage,-self.states[i].budget),
                       reverse=True)
        table = {}
        self.parts = [-1]*len(order)
        self.unsafe = [False]*len(order)
        for i in order:
            for a,o,k in self.edges[i]:
                if k>=0 and self.parts[k]<0:
                    raise ValueError("non-acyclic transition")
                if (k<0 and self.leaves[-1-k]==(GAP,)) or (k>=0 and self.unsafe[k]):
                    self.unsafe[i]=True
            self.parts[i]=intern(table,self.signature(i,self.parts))
        # Synchronous refinement from coarse public observations, without topological induction.
        curr=colors(self.observations)
        rounds=0
        while True:
            nxt=colors(self.signature(i,curr) for i in range(len(curr)))
            rounds+=1
            if equivalent_partitions(curr,nxt):
                break
            curr=nxt
        if not equivalent_partitions(self.parts,nxt):
            raise ValueError("independent refinement disagrees")
        return rounds

    def witness(self,i,j):
        todo=deque([(i,j,())]);seen=set()
        while todo:
            l,r,word=todo.popleft()
            if (l,r) in seen:
                continue
            seen.add((l,r))
            if l<0 or r<0:
                if l!=r:
                    return word,["leaf_or_state",self.leaves[-1-l] if l<0 else self.observations[l],
                                 self.leaves[-1-r] if r<0 else self.observations[r]]
                continue
            if self.observations[l]!=self.observations[r]:
                return word,["observation",self.observations[l],self.observations[r]]
            L={a:(o,k) for a,o,k in self.edges[l]}
            R={a:(o,k) for a,o,k in self.edges[r]}
            for cmd in sorted(L.keys() | R.keys()):
                nxt=word+(f"{self.states[l].stage}:{cmd}",)
                if cmd not in L or cmd not in R:
                    return nxt,["command_defined",cmd in L,cmd in R]
                a,k=L[cmd]; b,v=R[cmd]
                if a!=b:
                    return nxt,["edge_emission",list(self.signals)[a],list(self.signals)[b]]
                if (k<0 or v<0) and k!=v:
                    return nxt,["successor",self.leaves[-1-k] if k<0 else self.observations[k],
                                self.leaves[-1-v] if v<0 else self.observations[v]]
                if k>=0 and v>=0 and self.observations[k]!=self.observations[v]:
                    return nxt,["observation",self.observations[k],self.observations[v]]
                if k>=0 and v>=0 and self.parts[k]!=self.parts[v]:
                    todo.append((k,v,nxt))
        return None

    def report(self):
        domains={
            "H-Q-task":(None,(1,2,5,6)), "H-Q-control":(None,(0,1,2,3,5,6)),
            "H-Q-R1":("R1",(1,2,3,5,6)), "H-Q-R2":("R2",(1,2,3,5,6))}
        ans={}
        for name,(mode,stages) in domains.items():
            ids=[i for i,s in enumerate(self.states) if s.stage in stages and (mode is None or mode==s.mode)]
            def count(ix):
                return dict(states=len(ix),classes=len({self.parts[i] for i in ix}),
                            total_states=sum(not self.unsafe[i] for i in ix),
                            total_classes=len({self.parts[i] for i in ix if not self.unsafe[i]}))
            sub=count(ids)
            sub['stages']={k:count([i for i in ids if self.states[i].stage==k]) for k in stages}
            sub['by_module']={m:count([i for i in ids if (self.states[i].mode in POLICIES if m=="A" else
                                                          self.states[i].mode==m)]) for m in ("A","R1","R2")}
            sub['decision_only']=count([i for i in ids if self.states[i].stage in (1,2,5,6)])
            # Choose transparent same-stage pairs, with one varying underlying coordinate.
            k=0 if name=="H-Q-control" else (3 if mode else 1)
            field="instruction" if mode=="R2" else ("energy" if mode=="R1" else "memory")
            for i in ids:
                s=self.states[i]
                if s.stage!=k or (not mode and s.mode!="pi_M") or s.budget!=2:
                    continue
                other=s._replace(**{field:(3 if field=="energy" else 1)})
                j=self.ids.get(other)
                if j is not None and self.parts[i]!=self.parts[j]:
                    w=self.witness(i,j)
                    if w:
                        sub['distinguishing'] = dict(left=i,right=j,coordinate=field,word=w[0],difference=w[1])
                        break
            ans[name]=sub
        return ans
