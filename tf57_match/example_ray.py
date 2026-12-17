"""A3 illustration. Compare unsplit angular intensity along the A2 example path."""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.ticker import MaxNLocator
from scipy import sparse
from scipy.ndimage import gaussian_filter
from projection import (local, layer, matrix_set, mapxy, split, observed, zsum,
                        times, weights, z, d, proj, cosine)


def gather(ids, par, gain, X, Y, W, shared):
    # Independent single-bin evaluation of the forward footprint. Linear
    # splatting uses a one-bin tent function in each detector direction.
    signals = []
    for i,dz in zip(ids, weights(z[ids])):
        yy, xx = np.indices((256,256))
        a,b = mapxy(xx, yy, d[i], par)
        kernel = np.maximum(0,1-abs(a-X)) * np.maximum(0,1-abs(b-Y))
        v = W[i] @ (layer(i) @ kernel.ravel())
        v[~shared] = 0
        signals.append(v * (gain*dz/times[i]))
    return np.asarray(signals)


def show(out, dry, X, Y, ids, a, layers, shared):
    b = layers.sum(0)
    scores = layers.sum(1)
    top = np.argsort(-scores)[:3]
    shares = scores/max(scores.sum(),1.e-20)
    print('bin', X,Y, 'observed', a.sum(), 'predicted', b.sum(), 'cosine', cosine(a,b))
    print('contributions', [(int(ids[j]),round(float(shares[j]),4)) for j in np.argsort(-shares) if scores[j]>0])
    axes_phi = np.median(proj[0],axis=1)
    axes_mu = np.median(proj[1],axis=0)
    extent=(axes_phi[0]-.05,axes_phi[-1]+.05,axes_mu[0]-.05,axes_mu[-1]+.05)
    mask = ((a+b)>0).reshape(41,40)
    i,j = np.where(mask)
    left,right = axes_phi[i.min()]-.18,axes_phi[i.max()]+.18
    bottom,up = axes_mu[j.min()]-.18,axes_mu[j.max()]+.18
    ink, dark, green = '#142f48','#536a7b','#006d71'
    plt.rcParams.update({'text.color':ink, 'axes.labelcolor':ink, 'xtick.color':dark, 'ytick.color':dark,
        'font.size':10, 'axes.titleweight':'bold','axes.titlecolor':ink,'axes.edgecolor':'#b7c8ce',
        'axes.spines.right':False,'axes.spines.top':False})
    fig, axs = plt.subplots(2,3,figsize=(13,9.35))
    fig.subplots_adjust(left=.073,right=.91,top=.822,bottom=.145,wspace=.32,hspace=.49)
    fig.text(.050,.928,'A3    /    Angular intensity along one TF57 path',fontsize=19,weight='bold')
    fig.text(.050,.874,f'Scan 8.1   •   Column {X}, row {Y}   •   All shared angles   •   Same square-root color scale for every φ–μ map',fontsize=11,color=dark)
    norm=PowerNorm(.5, vmin=0, vmax=max(a.max(),b.max()))
    labels=['TF57 measurement',f'Sum of {len(ids)} layers']+[f'Layer {ids[k]}   /   {shares[k]:.1%} of prediction' for k in top]
    for ax, data, label in zip([axs[0,0],axs[0,1],*axs[1]], [a,b,*layers[top]], labels):
        ax.set_facecolor('#dce8eb')
        art=ax.imshow(np.where(shared,data,np.nan).reshape(41,40).T,origin='lower',cmap='inferno',
                      extent=extent,aspect='auto',interpolation='nearest',norm=norm)
        ax.set_title(label,pad=10,fontsize=12)
        ax.set(xlabel='φ (°)',ylabel='μ (°)',xlim=(left,right),ylim=(bottom,up))
        ax.xaxis.set_major_locator(MaxNLocator(6))
        ax.yaxis.set_major_locator(MaxNLocator(6))
    cb=fig.colorbar(art,cax=fig.add_axes([.932,.145,.013,.677]))
    cb.ax.tick_params(labelsize=9)
    cb.ax.set_title('counts/s',size=9,weight='regular',pad=11)
    cb.set_ticks(np.linspace(0, norm.vmax**.5,6)**2,labels=[f'{v:.0f}' for v in np.linspace(0, norm.vmax**.5,6)**2])
    ax=axs[0,2]
    active=scores>0
    colors=[green if k in top else '#9ab6bf' for k in np.flatnonzero(active)]
    ax.bar(z[ids[active]], 100*shares[active], width=3.6, color=colors)
    if active.any():
        ax.set_xlim(z[ids[active]].min()-7,z[ids[active]].max()+7)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.set(xlabel='samz (µm)',ylabel='Share of prediction (%)')
    ax.grid(axis='y',alpha=.2)
    ax.set_title('Contributions by stage height',fontsize=12,pad=10)
    fig.text(.05,.069,'The three largest modeled layer contributions appear below the comparison. Every retained angular sample enters the sum.',color=ink,size=10)
    fig.text(.05,.031,'The example was selected on training intensity. The full prediction tests whether the path reproduces the angular pattern without assigning peaks to depths.',color=dark,size=9.5)
    if not dry:
        with (out/'example_angular.png').open('xb') as f:
            fig.savefig(f,format='png',dpi=160)
    else:
        fig.canvas.draw()
    plt.close(fig)


def main(dry):
    out=local('full')
    W, shared = matrix_set()
    obs=observed()
    train,test=split(shared)
    Y,X=np.unravel_index(gaussian_filter(zsum(obs[train]),3).argmax(),(256,256))
    col=Y*256+X
    a=obs[:,col].toarray().ravel()
    a[~shared]=0
    if dry:
        from registration import get
        from evaluate_stack import project
        ids=np.array(sorted(int(p.stem[1:]) for p in local('layers').glob('L*.npz')))
        par=get(ids)[0]['registered']
        p,gain=project(ids,par,W,shared,obs,train)
    else:
        meta=json.loads((out/'metrics.json').read_text())
        ids=np.array(meta['ids'])
        par=meta['model_params']['registered']
        gain=meta['registered']['gain']
        p=sparse.load_npz(out/'TF57_predicted.npz')
    signals=gather(ids,par,gain,X,Y,W,shared)
    expected=p[:,col].toarray().ravel()
    assert np.allclose(expected,signals.sum(0),rtol=2e-5,atol=1e-4)
    if not dry:
        with h5py.File(out/'layer_volume.h5','r') as h:
            assert np.allclose(h['contribution'][:,Y,X],signals.sum(1),rtol=2e-5,atol=1e-4)
        with (out/'example_angular.npz').open('xb') as f:
            np.savez_compressed(f, TF57_column=X,TF57_row=Y,measured=a.reshape(41,40),layer_index=ids,
                                contribution=signals.reshape(len(ids),41,40),phi_mu=proj,samz_um=z[ids],
                                train=train.reshape(41,40),test=test.reshape(41,40))
    show(out,dry,X,Y,ids,a,signals,shared)


if __name__=='__main__':
    main('--check' in sys.argv)

