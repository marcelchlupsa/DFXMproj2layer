"""Small known-answer checks for the A3 spatial and angular operators."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projector import *
rng=np.random.default_rng(20261216)
# Linear intensity field, with the mu scan origin changing slightly row to row.
phi,mu=np.meshgrid(np.arange(41)*.1+1.6636,np.arange(40)*.1+10.9041,indexing='ij')
mu+=.0001*(np.arange(41)%2)[:,None]
s,p,sec=measured()
W,g=transfer(np.array([phi,mu]),p)
lin=(3*phi+2*mu-5).ravel()
truth=(3*p[0]+2*p[1]-5).ravel()
error=np.max(abs((W@lin)[g]-truth[g]))
assert error<3e-6 and g.sum()==1365 and np.max(abs((W@lin)[~g]))==0
# Five equally spaced layers with a slanted test object that should focus onto a single bin.
N=5
det=256
m=0
def target(x,y):
    return sparse.csr_matrix(([20.],([0],[y*det+x])),shape=(1,det**2),dtype='f')
def path(shift):
    return sum(deposit(target(120,110-3*d),d,[127.5,127.5,1,1,0,shift,0,0]) for d in range(-2,3))
straight=path(0)
focused=path(3)
assert focused.nnz==1 and focused[0,110*det+120]==100
assert straight.nnz==5 and straight.sum()==focused.sum()
# Off-field contributions must not be wrapped around to the other side.
assert deposit(target(255,8),1,[127.5,127.5,1,1,3,0,0,0]).nnz==0
# Recover a known offset from measured 8.1 inputs and keep a disjoint holdout.
idx=np.flatnonzero(g)
train=idx[::2];test=idx[1::2]
s=mask_detector(s)
shift=[132.5,125.5,1,1,0,0,0,0]
b=deposit(s,0,shift)
from scipy.signal import fftconvolve
cc=fftconvolve(zsum(b[train]),zsum(s[train])[::-1,::-1],mode='full')
dy,dx=np.unravel_index(cc.argmax(),cc.shape)-np.array([255,255])
assert (dy,dx)==(-2,5)
check=deposit(s[test],0,[127.5+dx,127.5+dy,1,1,0,0,0,0])
assert (check-b[test]).nnz==0
print('PASS angular interpolation error',error,'supported channels',g.sum())
print('PASS five-layer focusing and field clipping')
print('PASS known translation recovered',dx,dy,'held-out frames',len(test))
