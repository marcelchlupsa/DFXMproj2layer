from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from test_paths import *
def main():
    rng=np.random.default_rng(571)
    anchor=np.unique(code[target[:,1:].ravel()])
    movable=np.flatnonzero(ok&~np.isin(code,anchor))
    edges0=[edges(dlt) for dlt in face]
    records=[]
    for block in [4,8]:
        sets=Z*65536+Y//block*256+X//block
        pool=movable[np.argsort(sets[movable],kind='stable')]
        for trial in range(50):
            order=np.lexsort((rng.random(len(pool)),sets[pool]))
            centers=C.copy();centers[pool]=C[pool[order]]
            assert np.array_equal(centers[target[:,1:]],C[target[:,1:]])
            ed=[]
            for a,b in edges0:
                diff=dist(centers[a],centers[b])
                sel=mutual(a,b,diff)&(diff<=.15)
                ed.append((a[sel],b[sel],diff[sel],dist(coords[a[sel]],coords[b[sel]])))
            e=tuple(map(np.concatenate,zip(*ed)))
            m=graph(e,.15);s=graph(e,.10)
            r=short(m,angles=centers);q=short(s,angles=centers,tube=.10)
            records.append(dict(block=block,trial=trial,short=sum(map(bool,r)),strict=sum(map(bool,q))))
        for k in ['short','strict']:
            vals=[r[k] for r in records if r['block']==block]
            print(block,k,np.mean(vals),min(vals),max(vals))
    tab('control.csv',records)
if __name__=='__main__':main()
