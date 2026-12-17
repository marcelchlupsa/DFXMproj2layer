"""Nominal A2 support test using project files only."""
from pathlib import Path
import sys,json,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projector import *
import matplotlib.pyplot as plt
L=[x for x in json.loads(local('../ccm_survey/index.json').read_text())[0] if 'mosa_layer' in x['path'] and x['shape']==[1640,1024,1024]]
def number(x):return int(Path(x['path']).stem.split('10x_')[1].split('_')[0])
L.sort(key=number)
assert list(map(number,L))==list(range(61))
s,p,sec=measured()
s=mask_detector(s)
z=s.sum(axis=1).A1.reshape(41,40)
records=[]
g=np.ones_like(z,dtype=bool)
for x in L:
    t=x['title'].split()
    phi=float(t[2])+np.arange(41)*float(t[3])
    mu=float(t[6])+(np.arange(40)+.5)*float(t[7])
    valid=(p[0]>=phi[0])&(p[0]<=phi[-1])&(p[1]>=mu[0])&(p[1]<=mu[-1])
    g &= valid
    records.append([number(x),Path(x['path']).stem,x['scan'],x['cc'],phi[0],phi[-1],mu[0],mu[-1],valid.sum(),float(z[valid].sum()/z.sum())])
with local('nominal_support.csv').open('x',newline='') as h:
    w=csv.writer(h)
    w.writerow('layer folder scan ccmth_deg phi_first phi_last mu_first_assumed mu_last_assumed TF57_bins TF57_fraction'.split())
    w.writerows(records)
print('nominal all',g.sum(),z[g].sum()/z.sum(), 'limits', [(u[g].min(),u[g].max()) for u in p])
print('ranges',min(r[4] for r in records),max(r[4] for r in records))
fig,axes=plt.subplots(1,2,figsize=(11,5.3))
fig.subplots_adjust(left=.07,right=.97,top=.80,bottom=.2,wspace=.25)
fig.text(.06,.916,'TF57 8.1    /    Which angular samples can the layers predict?',weight='bold',size=17,color='#153246')
fig.text(.06,.857,'61 layer commands compared with the measured TF57 motor grid   •   Before spatial registration',size=11)
ax=axes[0]
ax.pcolormesh(p[0],p[1],np.sqrt(z),shading='nearest',cmap='inferno')
ax.contour(p[0],p[1],g.astype(float),levels=[.5],colors='#5bd2cb',linewidths=1.7)
ax.set(xlabel='φ (degrees)',ylabel='μ (degrees)',title='8.1 signal and lower overlap boundaries')
ax=axes[1]
zz=zsum(s)
sub=zsum(s.multiply(g.ravel()[:,None]))
a=ax.imshow(np.divide(sub,zz,out=np.full_like(zz,np.nan),where=zz>=100),cmap='viridis',vmin=0,vmax=1)
ax.set(title='Fraction of signal inside the nominal overlap',xlabel='Detector column (4 × 4 bins)',ylabel='Row',xlim=(50,200),ylim=(200,15))
fig.colorbar(a,ax=ax,shrink=.85)
fig.text(.055,.048,f'{g.sum():,} of 1,640 channels   •   {100*z[g].sum()/z.sum():.1f}% of 8.1 signal   •   μ at the nominal midpoint of each sweep interval. Borders excluded.',size=10)
with local('angular_support.png').open('xb') as h:fig.savefig(h,format='png',dpi=160)

