"""Post-run checks restricted to a charged empty second port and to the late grid."""
from collections import Counter, defaultdict
import json
from check import cases, outcome, stream
from origin import Reader, fit_origin, observations


def main():
    training,_ = fit_origin()
    reader = Reader(training)
    late = defaultdict(dict)
    charged_fresh = defaultdict(Counter)
    charged_classes = defaultdict(dict)
    for group,d,a,b,j,k,table,end in cases('deep'):
        if group not in ('fresh','long'):
            continue
        for h,idx,cells,target,_,truth in stream(d,a,b,j,k,table,end):
            key = observations(cells,target,('atom',(4-d,4)[idx]))[1]
            if key is None:
                continue
            label = 2 if truth else 1
            if group=='fresh' and key[-2:]==(None,True):
                charged_fresh[d][outcome(reader.predict(key)[0],truth)] += 1
                c = charged_classes[d]
                c[key] = c.get(key,0)|label
            if group=='long':
                word = cells[0][1]
                fields = {'reference':None, 'phase':h%2, 'own_a2':bool(word&4),
                          'own_b2':bool(word&8),'own_word':word, 'own_b2_plus_phase':(bool(word&8),h%2)}
                for name,value in fields.items():
                    data = late[name]
                    pair = key,value
                    data[pair] = data.get(pair,0)|label
    return dict(fresh_empty_second_b1_with_b2=charged_fresh,
                fresh_charged_classes={d:dict(keys=len(data),mixed=sum(v==3 for v in data.values()))
                                       for d,data in charged_classes.items()},
                late={name:dict(keys=len(data),mixed=sum(v==3 for v in data.values()))
                      for name,data in late.items()})


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
