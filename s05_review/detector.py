from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from stages import *
def main():
    result=[]
    for k in [1,2,4]:
        with h5py.File(root.parent/'s05_raw'/f'bin{k}.h5') as h:
            xx=unpack(h['measured']);ny,w=h.attrs['shape']
        f=4//k
        for i in events:
            x=pos[i];r,c=divmod(x,252)
            top=speak[D['s'][list(choose(i))]]
            ind=np.arange(ny*w).reshape(ny,w)[r*f:r*f+f,c*f:c*f+f].ravel()
            y=xx[ind].toarray()
            b=[merge(v,top,(41,40)) for v in y]
            avg=merge(y.mean(0),top,(41,40))
            result.append(dict(**loc(i),bin=k,missing=b.count(-1),same=b.count(1),different=b.count(0),mean_label=avg))
            if k==4:assert b==[1]
        a=result[-len(events):]
        print(k,'mean',np.unique([r['mean_label'] for r in a],return_counts=True),'both available',sum((r['same']+r['different'])>0 for r in a),'any split',sum(r['different']>0 for r in a))
        print('P05',[r for r in a if r['column']==125])
    write('detector.csv',result)
if __name__=='__main__':main()
