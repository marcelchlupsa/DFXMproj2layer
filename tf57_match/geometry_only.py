"""Layer-only forward sum in a relative coordinate system. No TF57 intensities."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import json
import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Circle
from PIL import Image
from projection import local, rows, z, weights, layer, times, zsum, ppx, sx, sy, slope, stencil

# The only projection quantities used are detector scale and angle from the inventory.
# The full layer grids, already in increasing mu order, are summed without fitting.
ref=30
X,Y=114,152
B=96
N=256+2*B
u=np.arange(N)-B
mx=np.array([float(r['samx'])*1000 for r in rows])
horizontal=(mx-mx[ref])/(4*ppx)
vertical=slope*(z-z[ref])
dz=weights(z)
inputs=np.stack([zsum(layer(i)).astype('d')*dz[i]/times[i] for i in range(48)])
assert np.all(inputs>=0) and np.all(np.isfinite(inputs))
out=local('geometry')
out.mkdir(exist_ok=False)
def warp(i, dx, dy):
    ys,xs=np.nonzero(inputs[i])
    a=inputs[i,ys,xs]
    xx=127.5+sx*(xs-127.5)+dx+B
    yy=127.5+sy*(ys-127.5)+dy+B
    t=np.zeros(N*N)
    for ok,ind,f in stencil(xx,yy,shape=(N,N)):
        assert np.all(ok)
        np.add.at(t,ind,a*f)
    assert np.isclose(a.sum(),t.sum(),rtol=1e-10)
    return t.reshape(N,N)
maps={}
all_signals={}
with h5py.File(out/'projection.h5','x') as h:
    h.attrs.update(anchor_layer=ref,order='row,column with relative bin labels in coordinate',
        units='retained count micrometres per second, uncalibrated depth integral',
        angular_grid='all 1320 native phi-mu exposures per layer, 12 count cut, 2-bin border excluded',
        direction='z_minus moves a fixed layer bin up as samz increases. x_plus assumes samx maps right.',
        source='48 local layer caches, no projection intensities or fitted coefficients',
        sx=sx,sy=sy,slope_magnitude=slope,example_column=X,example_row=Y)
    for key,val in [('samz_um',z),('samx_um',mx),('depth_weight_um',dz),('coordinate',u),
                    ('x_step_from_anchor_bins',horizontal),('y_step_magnitude_signed_by_height_bins',vertical)]:
        h[key]=val
    for vz,ztag in [(-1,'z_minus'),(1,'z_plus')]:
        for vx,xtag in [(0,'x_fixed'),(1,'x_plus'),(-1,'x_minus')]:
            name=ztag+'_'+xtag
            summed=np.zeros((N,N))
            perbin=[]
            keep=vz==-1 and vx==0
            if keep:
                cube=h.create_dataset('layer_contributions',(48,N,N),dtype='f',compression='gzip',shuffle=True,chunks=(1,N,N))
            for i in range(48):
                a=warp(i,vx*horizontal[i],vz*vertical[i])
                summed+=a
                perbin.append(a[Y+B,X+B])
                if keep: cube[i]=a
            assert np.isclose(summed.sum(),inputs.sum(),rtol=1e-10)
            maps[name]=summed
            all_signals[name]=np.array(perbin)
            h.create_dataset(name,data=summed,compression='gzip')
    h['example_contributions']=all_signals['z_minus_x_fixed']

def save(fig,name):
    path=out/(name+'.png')
    with path.open('xb') as f: fig.savefig(f,dpi=160,format='png')
    plt.close(fig)
    with Image.open(path) as im:
        im.verify()
ink='#15344b'
muted='#486174'
teal='#006e71'
gold='#ffd36d'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':muted,
    'axes.titlecolor':ink,'axes.titleweight':'bold','font.size':10,'axes.edgecolor':'#bfced5'})
extent=(u[0]-.5,u[-1]+.5,u[-1]+.5,u[0]-.5)
norm=PowerNorm(.5,0,np.percentile(maps['z_minus_x_fixed'][maps['z_minus_x_fixed']>0],99.7))
fig,axs=plt.subplots(1,3,figsize=(12.8,8.1))
fig.subplots_adjust(top=.79,bottom=.245,left=.075,right=.955,wspace=.08)
fig.text(.054,.929,'Geometric projection from the 48 layers',weight='bold',size=20)
fig.text(.054,.867,'Native φ–μ sums   /   Layer 30 as origin for shifts   /   No alignment or brightness fit to TF57 8.1',size=12,color=muted)
for i,(ax,tag,title) in enumerate(zip(axs,['z_minus_x_fixed','z_minus_x_plus','z_plus_x_fixed'],
        ['Nominal inclination','Include +samx motion','Reverse vertical sign'])):
    art=ax.imshow(maps[tag],extent=extent,norm=norm,cmap='inferno',interpolation='nearest')
    ax.set(xlim=(45,184),ylim=(255,65),xlabel='Relative column (bins)')
    ax.set_title(title,pad=11)
    if i==0: ax.set_ylabel('Relative row (bins)')
    else: ax.set_yticks([])
    if i<2: ax.add_patch(Circle((X,Y),4.1,ec='#6efff4',fc='none',lw=1.5))
cb=fig.colorbar(art,cax=fig.add_axes([.19,.157,.62,.017]),orientation='horizontal')
cb.ax.tick_params(labelsize=9)
cb.set_label('Depth integral of retained counts/s × µm   •   Common square-root scale')
fig.text(.055,.050,'All panels use the same crop. The ring marks the example ray. The two alternative views show how axis conventions affect the projection.',fontsize=10)
save(fig,'geometry_only')

with h5py.File(out/'projection.h5','r') as h:
    cube=h['layer_contributions'][:]
    assert np.allclose(cube.sum(axis=0,dtype='d'),h['z_minus_x_fixed'][:],rtol=1e-6)
    assert np.allclose(cube[:,B+Y,B+X],h['example_contributions'][:])
    assert all(np.isclose(h[k][:].sum(),inputs.sum(),rtol=1e-9) for k in maps)
v=all_signals['z_minus_x_fixed']
assert v[ref]==0 and v.sum()>0
parts=[cube[ref],cube[ref-2:ref+3].sum(0),cube.sum(0)]
fig,axs=plt.subplots(1,3,figsize=(14,7.55))
fig.subplots_adjust(left=.063,right=.973,wspace=.105,top=.77,bottom=.46)
fig.text(.050,.925,'How a gap disappears in projection',fontsize=20,weight='bold')
fig.text(.050,.857,'Same patch and color scale   /   Nominal inclination   /   Cyan ring at relative column 114, row 152',size=11.5,color=muted)
for i,(ax,img,lab) in enumerate(zip(axs,parts,['Layer 30 only','Layers 28–32','All 48 layers'])):
    ax.imshow(img,extent=extent,cmap='inferno',norm=norm,interpolation='nearest')
    ax.set(xlim=(85.5,144.5),ylim=(171.5,138.5),xticks=[90,100,110,120,130,140])
    ax.set_title(lab,pad=10)
    ax.add_patch(Circle((X,Y),3.3,ec='#54f7f3',lw=1.5,fc='none'))
    if i==0:ax.set_ylabel('Relative row')
    else:ax.set_yticks([])
ax=fig.add_axes([.082,.159,.53,.203])
nonzero=np.flatnonzero(v)
ax.bar(np.arange(48),100*v/v.sum(),width=.72,color=teal)
ax.scatter([ref],[0],s=68,marker='x',lw=2.2,color='#c05430',zorder=5)
ax.set(xlim=(min(nonzero.min(),ref-5)-.75,max(nonzero.max(),ref+5)+.75),xlabel='Layer index',ylabel='Share at ring center (%)')
ax.set_ylim(-.05*ax.get_ylim()[1],ax.get_ylim()[1])
ax.set_xticks(range(min(nonzero.min(),ref-5),max(nonzero.max(),ref+5)+1))
ax.spines[['right','top']].set_visible(False)
fig.text(.66,.315,'Layer 30 contributes zero here.',weight='bold',fontsize=12.3,color=ink)
fig.text(.66,.261,f'{len(nonzero)} other layers supply the signal.',fontsize=11.5,color=teal,weight='bold')
fig.text(.66,.202,'A bright projection can cross an internal gap.',size=10.4,color=muted)
fig.text(.66,.161,'The gap’s phase remains unknown.',size=10.4,color=muted)
fig.text(.05,.041,'The bars use all retained φ–μ samples on this path. A zero indicates no retained diffraction at this bin after thresholding and geometric mapping.',size=10,color=muted)
save(fig,'gap')
report=dict(reference_layer=ref,example_column=X,example_row=Y,positive_layers=nonzero.tolist(),
            shares=(v[nonzero]/v.sum()).tolist(),relative_conservation_error=max(float(abs(a.sum()/inputs.sum()-1)) for a in maps.values()),
            nominal_total_row_shift=-float(np.ptp(vertical)),possible_samx_shift=float(np.ptp(horizontal)),
            crop_fractions={k:float(a[B+65:B+256,B+45:B+185].sum()/a.sum()) for k,a in maps.items()})
with (out/'geometry.json').open('x') as f:json.dump(report,f,indent=2)
print(report)

