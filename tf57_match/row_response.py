"""Sensitivity of A3 to a smooth row-dependent gain learned on training data.

The baseline stays unchanged. A row function is a nuisance model, not an
illumination measurement. Use the same fixed smoothing on each candidate.
"""
import csv
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from projection import (local, matrix_set, split, observed, zsum, cosine)
from evaluate_stack import project, measure

SIGMA = 8.0
FLOOR = 0.01


def profile(s, sel):
    return zsum(s[sel]).sum(axis=1,dtype='d')


def learn(target, source):
    smooth = lambda a: gaussian_filter1d(a.astype('d'), sigma=SIGMA, mode='constant')
    a, b = smooth(target), smooth(source)
    ridge = FLOOR*b.max()
    gain = (a + ridge)/(b + ridge)
    gain *= target.sum() / (gain @ source)
    assert np.isclose(gain @ source, target.sum()) and np.all(gain > 0)
    return gain


def run(out, dry):
    m = json.loads((out/'metrics.json').read_text())
    W, shared = matrix_set()
    train, test = split(shared)
    obs = observed()
    train_obs = profile(obs, train)
    test_obs = profile(obs, test)
    info = dict(sigma_bins=SIGMA, regularization=FLOOR)
    table = dict(row=np.arange(256), training_observed=train_obs, test_observed=test_obs)
    for name, p in m['model_params'].items():
        pred, scale = project(np.array(m['ids']), p, W, shared, obs, train)
        assert np.isclose(scale, m[name]['gain'])
        source = profile(pred, train)
        gain = learn(train_obs, source)
        # Positive scaling by detector row leaves every nonzero angular vector
        # proportional. The local angular cosine should be invariant.
        reweighted = pred.multiply(gain.repeat(256)[None, :]).tocsr()
        test_metrics, _ = measure(obs, reweighted, test)
        baseline = m[name]['test']
        assert np.isclose(test_metrics['local_angular_cosine'],baseline['local_angular_cosine'],atol=1e-6)
        table[name+'_train'] = source
        table[name+'_gain'] = gain
        table[name+'_test'] = profile(pred, test)
        table[name+'_weighted_test'] = profile(reweighted, test)
        info[name] = dict(test=test_metrics, baseline=baseline,
                          row_cosine=cosine(test_obs,table[name+'_test']),
                          weighted_row_cosine=cosine(test_obs,table[name+'_weighted_test']))
        print(name, 'spatial', baseline['spatial_cosine'], test_metrics['spatial_cosine'],
              'joint', baseline['joint_cosine'], test_metrics['joint_cosine'])
    if not dry:
        with (out/'row_response.json').open('x', encoding='utf8') as f:
            json.dump(info, f, indent=2)
        with (out/'row_profile.csv').open('x', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(table.keys())
            writer.writerows(zip(*table.values()))
    plot(out, dry, table, info)


def plot(out, dry, table, info):
    ink, mid, green, red = '#142f48', '#516677', '#006d71', '#ad4223'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,
        'ytick.color':ink,'font.size':10,'axes.titleweight':'bold','axes.titlecolor':ink,
        'axes.edgecolor':'#b7c8ce','axes.spines.right':False,'axes.spines.top':False})
    fig, ax = plt.subplots(1, 2, figsize=(13,6.6), gridspec_kw={'width_ratios':[1.55,1]})
    fig.subplots_adjust(top=.75,bottom=.26,left=.079,right=.963,wspace=.25)
    fig.text(.054,.92,'A3    /    How much does the vertical intensity profile matter?',size=18,weight='bold')
    fig.text(.054,.855,'TF57 8.1   •   Learn a smooth row gain on training angles, then predict the 352 withheld channels.',color=mid,size=11.5)
    ax[0].set(title='Registered path on held-out channels',xlim=(0,255),xlabel='Detector row (bins)',ylabel='Row sum (thousand counts/s)')
    for key, color, label, ls in [('test_observed',ink,'Measured','-'),('registered_test',red,'Uniform','--'),
                                 ('registered_weighted_test',green,'Row gain','-')]:
        ax[0].plot(table['row'],table[key]/1000,color=color,label=label,lw=1.7,ls=ls)
    ax[0].legend(frameon=False,loc='upper right')
    ax[0].set_ylim(bottom=0)
    ax[0].grid(axis='y',alpha=.22)
    names = ['column','geometry','registered']
    p = np.arange(3)
    for key, color, lab, ofs in [('baseline',red,'Uniform',-.18),('test',green,'Row gain',.18)]:
        bars=ax[1].bar(p+ofs,[info[k][key]['spatial_cosine'] for k in names],width=.34,color=color,label=lab)
        ax[1].bar_label(bars,fmt='%.3f',padding=4,fontsize=9)
    ax[1].set_xticks(p,['Column','Inclined','Registered'])
    ax[1].set(title='Held-out Z-sum agreement',ylim=(0,1.04),ylabel='Spatial cosine')
    ax[1].legend(loc='upper left',frameon=False,ncol=2,fontsize=9)
    fig.text(.054,.113,'The gain can absorb illumination, energy selection and genuine material contrast. It is a sensitivity test, not an optical calibration.',size=10)
    fig.text(.054,.066,'Scaling an entire detector row cannot change the relative angular intensities at an individual pixel.',size=10)
    if not dry:
        with (out/'row_response.png').open('xb') as f:
            fig.savefig(f,format='png',dpi=160)
    else:
        fig.canvas.draw()
    plt.close(fig)


if __name__=='__main__':
    dry='--check' in sys.argv
    run(local('six_layers' if dry else 'full'),dry)

