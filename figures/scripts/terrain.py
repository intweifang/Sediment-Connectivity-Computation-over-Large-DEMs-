"""Recompute ECDF inputs with the study's 30 m E1 protocol."""
import sys,csv,os
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
os.chdir(here)
rev=Path(os.environ['GULLYCONN_DATA_ROOT']).expanduser().resolve()/'返修'
E1=rev/'本轮执行/E1_第二研究区'
os.environ['NUMBA_CACHE_DIR']=str(here/'cache')
sys.path[:0]=[str(rev.parent/'code/remote_07079f5/src'),str(E1)]
import e1_lib as L
stats={r['domain']:r for r in csv.DictReader((E1/'E1_terrain_table.csv').open(encoding='utf-8-sig'))}
for load in [L.load_hailiutu_30m,L.load_dali_middle_30m]:
    grid,mask,name=load()
    a=L.build_inputs(grid,mask)
    v=np.sort(a['slope'][mask])
    assert np.isfinite(v).all()
    raw=(a['slope_raw'][mask]<0.005).mean()*100
    floor=(v<=0.005).mean()*100
    print(name,len(v),v.mean(),raw,floor,v.max(),a['target'].sum(),flush=True)
    ref=stats[name]
    assert len(v)==int(ref['n_valid_cells']) and abs(v.mean()-float(ref['slope_mean_clipped']))<0.000051
    assert abs(raw-float(ref['slope_low_lt_0.005_pct']))<0.00051 and a['target'].sum()==int(ref['n_target_cells'])
    xx=np.geomspace(.005,10,5000)
    yy=np.searchsorted(v,xx,side='right')*100/len(v)
    np.savetxt(name+'_ECDF.csv',np.c_[xx,yy],delimiter=',',header='slope_tangent,cumulative_percent',comments='')
    if name=='Hailiutu':
        np.savez_compressed('Hailiutu_routing.npz',target=a['target'].reshape(mask.shape),valid=mask)
    del a,v
