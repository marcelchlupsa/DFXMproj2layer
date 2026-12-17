"""Illustrate the existing fit and re-read its saved displacement checks. No refitting."""
from pathlib import Path
import sys, csv, json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import local, d, z, split
import numpy as np
import h5py
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.colors import ListedColormap

out=local('geometry')
results=json.loads(local('full/metrics.json').read_text())
with h5py.File(local('full/comparison.h5'),'r') as h:
    t,hld=h['train'][:],h['test'][:]
    offs=h['heldout_offsets'][:]
assert t.sum()==1091 and hld.sum()==352 and not np.any(t & hld)
assert np.array_equal(split((t|hld).ravel())[1],hld.ravel())
assert np.allclose(offs[:,1],z) and offs[:,-1].sum()==12
ids=np.arange(48)
err={}
for name,par in results['model_params'].items():
    x=par[0]-127.5+par[4]*d
    y=par[1]-127.5+par[5]*d
    err[name]=np.hypot(offs[:,3]-x,offs[:,4]-y)
assert np.allclose(offs[:,7],err['registered'])
with (out/'offset_check.csv').open('x',newline='') as f:
    writer=csv.writer(f)
    writer.writerow('layer,samz_um,excluded_from_shift_fit,column_error_bins,nominal_error_bins,registered_error_bins'.split(','))
    writer.writerows(zip(ids,z,offs[:,-1].astype(int),err['column'],err['geometry'],err['registered']))

ink='#10314a'; muted='#3d5c70'; line='#c3d5df'; paper='#f1f6f9'; teal='#006e70'; pale='#e4f4f2'
amber='#aa4919'; cream='#fff1e4'; purple='#635187'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':muted,
    'xtick.color':muted,'ytick.color':muted,'axes.edgecolor':line})
def save(fig,stem):
    dest=out/(stem+'.png')
    with dest.open('xb') as f:fig.savefig(f,format='png',dpi=160)
    plt.close(fig)
    with Image.open(dest) as im:
        print(stem,im.size)
        im.verify()

# Vector diagram in 100 dpi design coordinates.
W,H=1500,1280
fig=plt.figure(figsize=(W/100,H/100),dpi=100,facecolor='white')
ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,W),ylim=(H,0))
ax.axis('off')
renderer=fig.canvas.get_renderer()
def text(x,y,s,size=13,c=ink,b=False,width=None):
    artist=ax.text(x,y,s,size=size,color=c,weight='bold' if b else 'normal',ha='left',va='center')
    box=artist.get_window_extent(renderer=renderer)
    if width is not None: assert box.width<=width,(s,box.width,width)
    assert box.x1<W and box.x0>=0 and box.y0>0 and box.y1<H
def rect(x,y,w,h,fc,ec):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=14',fc=fc,ec=ec,lw=1.2))
def arrow(x1,y1,x2,y2,c=muted,dashed=False):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=17,
                     color=c,linewidth=1.6,linestyle='--' if dashed else '-',shrinkA=0,shrinkB=1))
def step(n,y,h,title,lines,fc=paper,ec=line,col=ink):
    rect(60,y,816,h,fc,ec)
    text(84,y+31,n,13,col,True)
    text(142,y+31,title,16,col,True,715)
    for i,s in enumerate(lines):
        text(142,y+65+28*i,s,12.7,ink,False,715)
text(60,52,'TF57 8.1    /    How the projection was fitted and tested',24,ink,True)
text(60,101,'A2–A3   •   The original comparison used TF57 to estimate alignment. The separate layer-only projection skips that fit.',14,muted)
step('01',143,124,'Find the common angles',[
    'Interpolate all 48 layers onto the TF57 φ–μ grid.',
    'Keep 1,443 shared settings and split them into angular blocks.'])
arrow(468,267,468,306,teal)
step('02',307,121,'Fit with 1,091 angular settings',[
    'Only 36 layers set the alignment. Set aside layers 1, 5, 9, …, 45.',
    'The TF57 measurements at the other 352 angles stay separate.'],pale,teal,teal)
arrow(468,428,468,467,teal)
step('03',468,148,'Score possible shifts for each training layer',[
    'Compare the layer and TF57 at matching φ–μ settings.',
    'Sum normalized spatial correlations of square-root intensities.',
    'Smooth each score map over candidate shifts (σ = 1.6 bins).'])
arrow(468,616,468,655)
step('04',656,151,'Choose one motion model for the stack',[
    'Fixed column     •     Find a common horizontal and vertical shift.',
    'Nominal tilt        •     Fit the shift and choose the vertical sign.',
    'Registered         •     Also fit the two slopes with stage height.'])
arrow(468,807,468,846)
step('05',847,147,'Project all 48 layers with each model',[
    'Freeze the paths. Weight by samz spacing and exposure.',
    'Deposit each contribution into neighboring projection bins.',
    'Fit one overall brightness scale on the 1,091 training angles.'])
arrow(468,994,468,1066,teal)
step('06',1067,124,'Score the predictions on the 352 reserved angles',[
    'Compare Z-sums and local φ–μ patterns. Check the shifts separately.',
    'Report the optional row correction alongside the uniform result.'],pale,teal,teal)
rect(964,143,462,473,cream,'#e5b798')
arrow(876,205,963,205,amber)
text(989,179,'Set aside 352 settings',16,amber,True,410)
text(989,214,'Each square represents one φ–μ pair.',12.6,ink,False,415)
grid=fig.add_axes([1043/W,1-527/H,287/W,280/H])
grid.imshow((t.astype(int)+2*hld.astype(int)).T,cmap=ListedColormap(['#e0e5e9',teal,'#de753b']),
            origin='lower',aspect='auto',interpolation='nearest',vmin=0,vmax=2)
grid.set(xticks=[],yticks=[],xlabel='φ index',ylabel='μ index')
for xx,c,s in [(988,teal,'Fit'),(1083,'#de753b','Held out'),(1234,'#d3dce2','Unsupported')]:
    ax.add_patch(Rectangle((xx,569),17,17,color=c,lw=0))
    text(xx+25,578,s,11.5,ink)
rect(964,656,462,151,paper,line)
text(987,685,'What actually moves?',14.8,ink,True,415)
for j,s in enumerate(['One translation plus a slope in x and y.','Each layer’s shift follows from samz.','No layer gets a free adjustment.']):
    text(987,721+28*j,s,12.4,ink,False,420)
rect(964,847,462,147,'#f4f1fa','#b8a9d2')
arrow(876,924,963,924,purple,True)
text(987,878,'Optional brightness test',14.8,purple,True)
for j,s in enumerate(['Use training angles to estimate a smooth','gain for each row. Multiply intensities.','The coordinates stay fixed.']):
    text(987,914+27*j,s,12.4,ink,False,420)
ax.plot([1191,1191,707],[994,1032,1032],color=purple,ls='--',lw=1.4)
arrow(707,1032,707,1066,purple,True)
ax.plot([1426,1454,1454],[340,340,1130],color=amber,lw=1.5)
arrow(1454,1130,877,1130,amber)
text(956,1099,'Held-out TF57 intensities enter here',13.2,amber,True)
text(60,1238,'The split is by angular blocks. Nearby angles may be correlated. The 12 omitted layers test alignment and still contribute to the forward sum.',12.3,muted)
save(fig,'workflow')

fig,axs=plt.subplots(1,2,figsize=(13.8,6.6),gridspec_kw={'width_ratios':[1.05,1]})
fig.subplots_adjust(left=.074,right=.97,top=.735,bottom=.26,wspace=.20)
fig.text(.052,.924,'How much does fitting the inclination help?',size=20,weight='bold')
fig.text(.052,.854,'Distance from each predicted shift to the strongest correlation on 352 held-out angles. Smaller distances mean better agreement.',size=11.7,color=muted)
for j,axis in enumerate(axs):
    axis.grid(axis='y',alpha=.25)
    axis.spines[['right','top']].set_visible(False)
    axis.set_xlabel('Layer index in increasing samz order',labelpad=8)
    if j:
        axis.set(xlim=(15.4,47.6),ylim=(-.1,5),xticks=[16,20,24,28,32,36,40,44,47])
        axis.set_title('Layers 16–47   /   Detail',pad=11,weight='bold')
    else:
        axis.set(yscale='log',xlim=(-.6,47.6),ylim=(.025,175),xticks=[0,8,16,24,32,40,47])
        axis.set_title('All layers   /   Log scale',pad=11,weight='bold')
        axis.set_ylabel('Shift error (analysis bins)')
        axis.axvspan(-.5,15.5,color=cream)
    for model,col,lab in [('geometry',amber,'Nominal inclination + fitted shift'),('registered',teal,'Fitted inclination + fitted shift')]:
        axis.plot(ids,err[model],marker='o',lw=1.45,markersize=4,c=col,label=lab,zorder=3)
        hold=ids%4==1
        axis.scatter(ids[hold],err[model][hold],s=45,facecolors='white',edgecolors=col,lw=1.5,zorder=4)
fig.legend(*axs[0].get_legend_handles_labels(),ncol=2,loc='lower center',bbox_to_anchor=(.5,.095),frameon=False,fontsize=11)
fig.text(.052,.047,'Open circles mark layers excluded from the motion fit. In the shaded region, both models disagree with the strongest match. These are signal checks, not fiducials.',size=10,color=muted)
save(fig,'offset_check')

