"""Print the two counterexamples' full directed traces in the original list frame."""
import csv
import sys

from check import samples


def display(name):
    if name[0]=='atom':
        return str(name[1])
    return name[0]+'('+','.join(display(child) for child in name[1:])+')'


if __name__ == '__main__':
    out = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    out.writerow(['preparation','h','phase','reader_name','target_initial','target_owner',
                  'other_b1_owner','word','energy','momentum','with_target','one_bit_gate'])
    for label,swap,horizon in [('original',None,291),('swap_1_3',(1,3),59),('swap_0_3',(0,3),291)]:
        labels = list(range(6))
        if swap:
            a,b = swap
            labels[a],labels[b] = labels[b],labels[a]
        for r in samples(3,(1,1),(0,0),'A',horizon,labels=labels):
            if r['reader_index'] == 1:
                e,p = r['carrier'] if r['occupied'] else ('','')
                out.writerow([label,r['h'],r['phase'],display(r['local_name']),display(r['anchors'][0]),
                              display(r['target_now']),display(r['own_b1_now']),r['local_word'],
                              e,p,int(r['actual']),int(r['memory_gate'])])
