from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import figures_raw as fig
from run import *
fig.ink='#153752'
if not (out/'detail.png').exists():fig.detail()
for k in [1,2,4]:
 with h5py.File(out/f'bin{k}.h5') as h:
    expected=unpack(h['prediction'])
    actual=sparse.csr_matrix(expected.shape,dtype=float)
    for i in ids:
        g=h[f'L{i}']
        assert np.allclose(rate(unpack(g['native'])),g['peaks']['assigned_counts'])
        actual+=unpack(g['footprint']).T@unpack(g['angular'])
    assert abs(expected-actual).sum()<1e-5
    print(k,abs(expected-actual).sum())

