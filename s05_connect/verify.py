from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from graph import *
from PIL import Image
def read(name):
    with (work/name).open() as h:return list(csv.DictReader(h))
pairs0=read('pairs.csv')
assert len(pairs0)==len(target)==37
assert len(set(map(tuple,target[:,1:])))==36
assert np.allclose(rate(profiles),nodes['assigned_counts'])
with h5py.File(work/'components.h5') as h:
    for key in ['100','150']:
        suffix=key[:-1]
        a=unpack(h['adjacency'+suffix]);c=h['label'+suffix][:]
        assert (a-a.T).nnz==0 and ((c>=0)==ok).all()
        u,v=a.nonzero()
        assert np.all(abs(X[u]-X[v])+abs(Y[u]-Y[v])+abs(Z[u]-Z[v])==1)
        assert np.max(dist(C[u],C[v]))<=int(key)/1000
        assert np.all(c[u]==c[v])
        assert np.allclose(a.data,dist(coords[u],coords[v]))
        for r,(_,s,t) in zip(pairs0,target):
            if key=='150':assert (c[s]==c[t])==bool(int(r['connected']))
            if key=='100' and int(r['strict']):
                p=np.array(list(map(int,r['alternate_steps'].split())))
                assert p[0]==s and p[-1]==t and (a[p[:-1],p[1:]].A1>0).all()
                assert len(np.unique(code[p]))==len(p)
                assert dist(coords[p][:-1],coords[p][1:]).sum()<=2*dist(coords[s],coords[t])
                direction=C[t]-C[s]
                progress=np.clip((C[p]-C[s])@direction/(direction@direction),0,1)
                assert np.max(dist(C[p],C[s]+progress[:,None]*direction))<=.10
for f in ['summary.png','paths.png']:
    with Image.open(work/f) as im:im.verify()
assert len(read('control.csv'))==100
print('all checks passed')

