"""Lossless name DAG and compact per-half-step evidence. Node indices are file-local."""
class Journal:
    def __init__(self):
        self.names = []
        self.ids = {}
        self.paths = {}

    def ref(self,name):
        if name not in self.ids:
            row = list(name) if name[0]=='atom' else [name[0], *(self.ref(v) for v in name[1:])]
            self.ids[name] = len(self.names)
            self.names.append(row)
        return self.ids[name]

    def snapshot(self,state,tags):
        return {'ring':[[self.ref(n),v] for n,v in state.ring],
                'carriers':{s:[self.ref(n),*state.carriers[n]] for s,n in tags.items()}}

    def append(self,key,steps,tags):
        rows = []
        for t,step in steps.items():
            owners = tags[t]
            middle = {s:step.i_owner[n] for s,n in owners.items()}
            final = {s:step.q_owner[n] for s,n in middle.items()}
            reads = []
            for r in step.reads:
                reads.append({**r,'owner':self.ref(r['owner']),
                              'proposed_owner':self.ref(r['proposed_owner']),
                              'block':[self.ref(n) for n in r['block']]})
            rows.append(dict(t=t,before=self.snapshot(step.before,owners),
                             after_I=self.snapshot(step.after_i,middle),
                             after_Q=self.snapshot(step.after_q,final),reads=reads))
        self.paths[key] = rows

    def data(self):
        return dict(format=1,names=self.names,trajectories=self.paths)
