"""Summarise the A2 paths and A3 layer contributions without re-fitting motion."""
import csv
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import PowerNorm
from scipy.ndimage import gaussian_filter
from projection import (local, matrix_set, observed, layer, zsum, pitch, row_pitch,
                        z, d, deposit, times, rows, mapxy)


def volume(out, dry):
    meta = json.loads((out/'metrics.json').read_text())
    with h5py.File(out/'comparison.h5','r') as h:
        arr = {k: v[:] for k, v in h.items()}
    ids = arr['layer_index']
    dz = arr['depth_weights']
    assert np.array_equal(z[ids], arr['z_um'])
    par = meta['model_params']['registered']
    W, shared = matrix_set()
    assert np.array_equal(shared, (arr['train'] | arr['test']).ravel())
    gain = meta['registered']['gain']
    x, y = arr['path_x'], arr['path_y']
    inside = ((2 <= x) & (x <= 253))[:, None, :] & ((2 <= y) & (y <= 253))[:, :, None]
    counts = inside.sum(axis=0).astype('u1')
    exact = counts == len(ids)
    measured = arr['measured']
    test = arr['test_measured']
    y0, x0 = np.unravel_index(gaussian_filter(zsum(observed()[arr['train'].ravel()]), 3).argmax(), measured.shape)
    # Sum and spatial deposition commute. This takes the angular sum first to
    # cross-check the sparse prediction, whose operations use the reverse order.
    raw, aligned, weights = [], [], []
    data = []
    for j, i in enumerate(ids):
        m = layer(i)
        assert m.shape == (1320, 65536) and np.all(np.isfinite(m.data)) and m.data.min() >= 12
        mapped = W[i][shared] @ m
        v = zsum(mapped).astype('d') / times[i]
        from scipy.sparse import csr_matrix
        a = zsum(deposit(csr_matrix(v.reshape(1, -1)), d[i], par))
        b = a * dz[j] * gain
        raw.append(v)
        aligned.append(a)
        weights.append(b)
        X, Y = mapxy(x[j], y[j], d[i], par)
        assert max(abs(X-np.arange(256)).max(), abs(Y-np.arange(256)).max()) < 0.0001
        data.append([i, rows[i]['folder'], z[i], dz[j], times[i], m.nnz, v.sum(), a.sum(),
                     b.sum(), x[j,x0], y[j,y0], int(inside[j,y0,x0]), b[y0,x0],
                     arr['training_offsets'][j,7], arr['heldout_offsets'][j,7], int(i%4==1)])
    raw, aligned, weights = [np.asarray(a, dtype='f') for a in (raw, aligned, weights)]
    total = weights.sum(axis=0, dtype='d')
    relative_error = float(abs(total-arr['registered']).sum()/total.sum())
    assert relative_error < 2e-5
    ey, ex = np.where(exact)
    info = dict(layers=len(ids), zsum_relative_L1_check=relative_error,
                full_field_col=[int(ex.min()),int(ex.max())], full_field_row=[int(ey.min()),int(ey.max())],
                full_field_fraction=float(exact.mean()),
                intensity_all_layers_in_view=float(measured[exact].sum()/measured.sum()),
                test_intensity_all_layers_in_view=float(test[exact].sum()/test.sum()),
                example_col=int(x0), example_row=int(y0), example_layers_in_view=int(counts[y0,x0]),
                example_measurement=float(measured[y0,x0]), example_prediction=float(total[y0,x0]),
                example_nonzero=int((weights[:,y0,x0]>0).sum()),
                column_drift_bins=float(par[4]*np.ptp(z[ids])), row_drift_bins=float(par[5]*np.ptp(z[ids])),
                change_samx_um=1000*(float(rows[ids[-1]]['samx'])-float(rows[ids[0]]['samx'])))
    print(info)
    if not dry:
        with (out/'layer_volume.h5').open('xb') as f:
            with h5py.File(f,'w') as h:
                h.attrs.update(order='layer, row, column', x_pitch_um=pitch, native_layer_row_um=row_pitch,
                     note='Registered slices are in TF57 detector coordinates. Depth is measured samz. Common angular support only.',
                     intensity_units='native and registered in retained counts/s, contribution includes stage weights and fitted gain',
                     path_convention='path_x[layer, projection column], path_y[layer, projection row] in 4x4 native bins',
                     gain=gain, model_params=par)
                for k,v in dict(native=raw, registered=aligned, contribution=weights,
                                inside=inside, layers_in_view=counts, layer_index=ids, samz_um=z[ids],
                                depth_weights_um=dz, path_x=x, path_y=y, supported=arr['train'] | arr['test']).items():
                    h.create_dataset(k,data=v,compression='gzip',shuffle=True)
        with (out/'layers.csv').open('x', newline='') as f:
            w = csv.writer(f)
            w.writerow(('layer,folder,samz_um,depth_weight_um,exposure_s,retained_samples,native_rate,'
                        'in_field_rate,projection_contribution,path_col,path_row,path_center_in_field,'
                        'path_contribution,train_error_bins,test_error_bins,excluded_from_motion_fit').split(','))
            w.writerows(data)
        with (out/'coverage.json').open('x',encoding='utf8') as f:
            json.dump(info, f, indent=2)
    return arr, ids, counts, info, weights


def plot(out, dry, arr, ids, counts, info, weights):
    ink, dim, accent, red = '#122f45','#506677','#00746f','#b44325'
    plt.rcParams.update({'text.color':ink, 'axes.labelcolor':ink, 'axes.titlecolor':ink,
                         'axes.titleweight':'bold', 'font.size':10, 'axes.edgecolor':'#aebec9',
                         'xtick.color':dim, 'ytick.color':dim, 'axes.spines.top':False, 'axes.spines.right':False})
    fig = plt.figure(figsize=(13.6,7.3))
    fig.text(.055,.92,'A2    /    Where does the measured stack cover TF57?',fontsize=19,weight='bold')
    fig.text(.055,.858, 'TF57 8.1   •   Inverse coordinates in the 2× layer images   •   A ray can be in the field of view without crossing diffracting material.',color=dim,fontsize=11)
    gs=fig.add_gridspec(1,3,left=.062,right=.97,top=.765,bottom=.275,wspace=.30,width_ratios=[1,1,1.2])
    x0, y0 = info['example_col'], info['example_row']
    signal=arr['measured']
    for j in (0,1):
        ax=fig.add_subplot(gs[j])
        if j==0:
            ax.imshow(counts,vmin=0,vmax=len(ids),cmap='viridis',interpolation='nearest')
            ax.set_title('Layer centers in view',pad=12)
            cb=fig.colorbar(ax.images[0],cax=ax.inset_axes([.05,-.24,.90,.036]),orientation='horizontal',
                       ticks=np.linspace(0,len(ids),5))
            cb.ax.tick_params(labelsize=9)
        else:
            ax.imshow(signal,norm=PowerNorm(.5,0,np.percentile(signal[signal>0],99.5)),cmap='inferno',interpolation='nearest')
            ax.set_title('Measured Z-sum',pad=12)
            ax.scatter([x0],[y0],s=180,marker='+',color='#46e6f2',lw=1.7)
            ax.text(.5,-.275, f"{info['intensity_all_layers_in_view']:.1%} of signal inside outline",transform=ax.transAxes,ha='center',color=accent,weight='bold')
        ax.contour(counts,levels=[len(ids)-.5],colors=['white'],linewidths=1,linestyles='dashed')
        ax.set(xlim=(-.5,255.5),ylim=(255.5,-.5),xlabel='Column (bins)',ylabel='Row (bins)')
    ax=fig.add_subplot(gs[2])
    ax.grid(axis='y',alpha=.24)
    xx=z[ids]
    yp=weights[:,y0,x0].astype('d')
    if yp.sum() > 0:
        ax.bar(xx, 100*yp/yp.sum(), width=0.76*np.median(np.diff(xx)), color=accent)
    ax.set(xlabel='samz (µm)',ylabel='Share of prediction at this bin (%)',xlim=(xx[0]-6,xx[-1]+6))
    ax.set_title(f'Example bin ({x0}, {y0})',pad=12)
    ax.text(.5,-.19,f"{info['example_nonzero']} of {len(ids)} layers contribute retained signal",color=accent,weight='bold',ha='center',transform=ax.transAxes)
    fig.text(.055,.080,f"White outline encloses rays with all {len(ids)} centers inside the unmasked image. The cross marks the example selected on training angles.",size=10)
    fig.text(.055,.040,"Bars show modeled contributions summed over the shared angular grid. A nonzero contribution alone does not establish a unique depth.",size=10)
    if not dry:
        with (out/'coverage.png').open('xb') as f:
            fig.savefig(f,format='png',dpi=160)
    else:
        fig.canvas.draw()
    plt.close(fig)


if __name__=='__main__':
    dry = '--check' in sys.argv
    out = local('six_layers' if dry else 'full')
    plot(out, dry, *volume(out,dry))

