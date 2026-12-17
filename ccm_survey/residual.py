import matplotlib.pyplot as plt
import h5py,numpy as np
with h5py.File('tf57/TF57_row_diagnostic.h5','r') as h:
    z=h['residual_microstrain'][:]; slope=np.diff(h['row_trend_microstrain'][:]).mean()/4
fig,ax=plt.subplots(figsize=(6.2,7.2))
fig.subplots_adjust(left=.15,right=.85,top=.855,bottom=.16)
fig.text(.08,.935,'TF57   /   Gradient-subtracted strain',weight='bold',fontsize=16,color='#153751')
fig.text(.08,.896,f'Quenched CuAlMn    •    Removed row fit  {slope:.2f} µε per raw pixel',fontsize=10)
ax.set_facecolor('#eff1f3')
im=ax.imshow(z,extent=(-.5,1023.5,1023.5,-.5),vmin=-650,vmax=650,cmap='RdBu_r',interpolation='nearest')
ax.set(xlim=(250,770),ylim=(930,104),xlabel='Detector column (pixels)',ylabel='Detector row (pixels)')
fig.colorbar(im,ax=ax,shrink=.83,pad=.055,extend='both',label='Residual strain (µε)')
fig.text(.08,.04,'Gray pixels are masked. The row fit can also remove true strain.',fontsize=9)
fig.savefig('ccm_survey/TF57_residual.png',dpi=170)
