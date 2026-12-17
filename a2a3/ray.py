"""Kinematic illustration, not a fitted ray path."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D
f=plt.figure(figsize=(11.5,6.7),facecolor='white')
ink='#142f48';teal='#007777';gray='#47637b';accent='#bb4629'
T=f.text
T(.053,.92,'What one TF57 detector bin can sample',size=20,weight='bold',color=ink)
T(.053,.864,'A2   /   Vertical scattering plane   •   Schematic, with angles exaggerated',size=12,color=gray)
a=f.add_axes([.04,.24,.56,.56]);a.set_xlim(-.1,1.1);a.set_ylim(-.05,.99);a.axis('off')
for i,z in enumerate(np.linspace(.07,.74,9)):
    a.plot([.1,.73],[z,z],lw=2,c='#9cb3bc')
    a.plot([.1,.73],[z,z],lw=.7,c='white')
    x=(z-.085)/.82+.13
    for x0 in [.38,x]:
        if .10<=x0<=.73:a.scatter(x0,z,s=27,c=accent if x0!=.38 else teal,zorder=6)
a.plot([.38,.38],[.035,.79],ls='--',lw=1.7,color=teal)
a.text(.38,.823,'Same column',ha='center',color=teal,weight='bold')
a.fill_between([.1,.99],np.array([.1,.99])*.82-.055,np.array([.1,.99])*.82+.011,color=accent,alpha=.18)
a.annotate('',xy=(1.02,.82*1.02-.022),xytext=(.08,.82*.08-.022),arrowprops=dict(arrowstyle='->',color=accent,lw=2))
a.text(.85,.89,'Toward objective',ha='center',color=accent,weight='bold')
a.annotate('',xy=(.077,.405),xytext=(-.09,.405),arrowprops=dict(arrowstyle='->',color=ink,lw=2))
a.text(-.085,.45,'Beam',color=ink)
a.text(.1,-.03,'Layer planes',color=gray)
a.text(.64,.08,'Finite ray bundle',weight='bold',color=accent)
a.plot([.8,.8],[.15,.63],color=accent,ls=':',lw=1)
T(.63,.742,'How to read the path',size=14,color=ink,weight='bold')
T(.63,.685,'A layer image already projects its illuminated\nplane. If the sample translates between layers,\nthe same material point can move in detector\ncoordinates. The signs and scale must be\nestablished from the acquisitions.',size=10.7,linespacing=1.5,color=ink,va='top')
T(.63,.43,'Test two predictions',size=14,color=ink,weight='bold')
T(.63,.383,'Compare a fixed column with a path that\nshifts across layer images. Weight by the\nintersection with each measured layer.\nKeep uncovered path segments explicit.',size=10.7,linespacing=1.5,color=ink,va='top')
f.add_artist(Line2D([.055,.945],[.165,.165],color='#c9d8dd',lw=1))
T(.055,.115,'For parallel layers separated by Δz, a ray at angle β to the planes shifts by Δz / tan β along a plane.',size=11,color=ink)
T(.055,.063,'This sample-space distance needs the layer imaging geometry before conversion to detector pixels.',size=10,color=gray)
with Path(__file__).resolve().with_name('ray_geometry.png').open('xb') as h:f.savefig(h,format='png',dpi=170)
