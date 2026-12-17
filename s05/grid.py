from plots import *
fig,axs=plt.subplots(2,1,figsize=(13,5.3))
fig.subplots_adjust(top=.78,hspace=.95,bottom=.20,left=.10,right=.96)
fig.suptitle('Rocking grids    /    TF57 8.1 and layers 26–34',weight='bold',size=17,y=.96)
for j,ax in enumerate(axs):
    for n,g in enumerate([proj,*grids[26:35]]):
        v=np.median(g[j],axis=1-j)
        ax.scatter(v,np.full(len(v),n),marker='|',s=190 if not n else 38,color=ink if not n else teal)
    ax.set_yticks([0,1,5,9],['8.1','26','30','34'])
    ax.set_ylim(10,-1)
    ax.set_title(['φ    /    41 projection points at 0.1000° and 33 layer points at 0.1125°','μ    /    40 points each, with 39 in common'][j],loc='left',fontsize=11)
    ax.set_xlabel(['φ (°)','μ (°)'][j])
    ax.axvspan(*[(1.70075,5.30075),(10.54943,14.34945)][j],color=teal,alpha=.09)
    ax.tick_params(length=2)
fig.text(.10,.035,'Sorted motor centers, median across the other axis. Shading shows the range used for comparison. All ten scans alternate μ direction.',size=10)
finish(fig,'grid')
