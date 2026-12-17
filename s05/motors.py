from pathlib import Path
import sys
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'tf57_match'))
from projection import *
from metadata import master,angles
root=Path(sys.argv[1]).resolve(strict=True)
summary=[]
with (out/'motor_points.csv').open('x',newline='') as f:
 w=csv.writer(f);w.writerow(['source','phi_row','sorted_mu_index','frame','phi_deg','mu_center_deg','proj_phi_row_nearest','proj_mu_column_nominal','mu_diff_deg'])
 for i in [-1,*range(26,35)]:
    r=pr if i<0 else rows[i]
    with h5py.File(master(root,r['folder'])) as h:
        m=h[r['scan']+'/measurement']
        order,p,a=angles(m)
        assert np.array_equal([p,a],proj if i<0 else grids[i])
        diff=np.diff(m['mu_center'][:].reshape(-1,40))
        assert (np.sign(diff)==np.sign(diff[:,:1])).all() and (diff[:-1,0]*diff[1:,0]<0).all()
    near=abs(np.median(p,1)[:,None]-np.median(proj[0],1)).argmin(1)
    dm=a[:,:39]-proj[1,near,1:] if i>=0 else a-a
    dp=np.median(p,1)-np.median(proj[0],1)[near]
    label='8.1' if i<0 else 'L'+str(i)
    for j,k in np.ndindex(a.shape):
        q=k+int(i>=0)
        w.writerow([label,j,k,order[j,k],p[j,k],a[j,k],near[j],q if q<40 else '',dm[j,k] if q<40 else ''])
    summary.append(dict(source=label,first_sweep='up' if diff[0,0]>0 else 'down',mu_min=a.min(),mu_max=a.max(),mu_step=np.median(np.diff(a)),phi_min=p.min(),phi_max=p.max(),phi_step=np.median(np.diff(np.median(p,1))),mu_max_error_after_shift=np.abs(dm).max(),phi_max_nearest_error=np.abs(dp).max(),phi_rows_within_001=int((abs(dp)<=.001).sum())))
with (out/'motors.csv').open('x',newline='') as f:
 w=csv.DictWriter(f,fieldnames=summary[0]);w.writeheader();w.writerows(summary)
print(summary[0],summary[1],max(s['mu_max_error_after_shift'] for s in summary))
op,mask=matrix_set()
expected=np.zeros((41,40),bool);expected[2:39,1:]=True
assert np.array_equal(mask,expected.ravel())
for i in range(26,35):
 q=op[i].tocoo()
 assert np.max(np.abs(q.col%40+1-q.row%40)[q.data>.01])==0

