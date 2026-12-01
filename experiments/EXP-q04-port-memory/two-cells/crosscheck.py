import itertools
import subprocess
from contact import collision
def main():
    out=subprocess.check_output(['./kernel_check'],text=True)
    got=list(map(int,out.splitlines()))
    expected=[collision((0,l,w,r,0))[2] for l,w,r in itertools.product(range(16),repeat=3)]
    assert got==expected
    print('all 4096 neighbourhoods agree')
if __name__=='__main__':main()
