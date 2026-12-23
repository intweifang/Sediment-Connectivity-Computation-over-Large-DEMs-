# -*- coding: utf-8 -*-
import os
import sys, pathlib, csv, json, time
import numpy as np, rasterio
from rasterio.warp import reproject, Resampling
ROOT=pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
REPO = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(REPO/"experiments"/"RT1"))
sys.path.insert(0,str(REPO/"src"))
import e1_lib as L
from gullyconn.ic_core import (priority_flood_epsilon, horn_slope_tangent, make_graph,
    flow_accumulation_area, run_state, path_trace_resistance_selected, synthesize_ic,
    naive_independent_blocks, block_state_transfer)
from m4_fast import block_state_transfer_numba
EPS=1e-6
BASE_W={1:0.327,2:0.090,3:0.085,4:0.101,5:1.000,7:1.000,8:0.200}
grid,valid,_=L.load_hailiutu_30m()
with rasterio.open(pathlib.Path(os.environ.get("GULLYCONN_LANDUSE_ROOT", ROOT.parent / "landuse")) / "2022_landcover.tif") as s:
    lc=np.zeros(grid.array.shape,dtype=np.int16)
    reproject(source=rasterio.band(s,1),destination=lc,src_transform=s.transform,src_crs=s.crs,src_nodata=s.nodata,
              dst_transform=grid.profile["transform"],dst_crs=grid.profile["crs"],dst_nodata=0,resampling=Resampling.nearest)
codes=lc
valid &= (codes>=1)&(codes<=8)&(codes!=6)
water=(codes==5)&valid
weight=np.full(grid.array.shape,np.nan)
for c,wv in BASE_W.items(): weight[valid&(codes==c)]=wv
dem=grid.array.astype(np.float64); dem[~valid]=np.nan
cond=priority_flood_epsilon(dem,valid); cond[~valid]=np.nan
slope=horn_slope_tangent(cond,valid,grid.xres,grid.yres,0.005,10.0)
graph=make_graph(cond,valid,grid.xres,grid.yres); vf=graph.valid_flat
acc=flow_accumulation_area(graph,grid.cell_area)
target=(vf&(acc>=5.0e6))|water.ravel(); target&=vf
wf=np.where(vf,np.nan_to_num(weight,nan=1.0).ravel(),1.0); sf=slope.ravel(); tl=np.where(target,1,0).astype(np.int32)
def metrics(ref,cand):
    out={}
    for name,k in [("A","area"),("F_W","q_weight"),("F_S","q_slope"),("D_dn","d_down"),("IC","ic")]:
        r=getattr(ref,k); c=getattr(cand,k); fin=vf&np.isfinite(r)&np.isfinite(c); d=np.abs(c[fin]-r[fin])
        out[name+"_rmse"]=float(np.sqrt(np.mean((c[fin]-r[fin])**2))) if d.size else 0.0; out[name+"_max_abs"]=float(d.max()) if d.size else 0.0
    rr=ref.reachable&vf; cr=cand.reachable&vf
    out["lost_reachable"]=int((rr&~cr).sum()); out["gained_reachable"]=int((cr&~rr).sum())
    return out
class S: pass
st1,t1=run_state(graph,wf,sf,grid.cell_area,target,tl,threads=1,epsilon=EPS,parallel=False,mask_target=False)
ref=S(); ref.area=st1.area; ref.q_weight=st1.q_weight; ref.q_slope=st1.q_slope; ref.d_down=st1.d_down; ref.ic=st1.ic; ref.reachable=np.isfinite(st1.d_down)&vf
rows=[]
# M0 full trace
t=time.perf_counter(); idx=np.flatnonzero(vf).astype(np.int64)
d0,_=path_trace_resistance_selected(graph.receiver,vf,target,tl,graph.link_distance,wf,sf,EPS,idx)
d0f=np.full(vf.size,np.inf); d0f[idx]=d0
_,ic0=synthesize_ic(st1.area,st1.q_weight,st1.q_slope,d0f,vf,target,EPS,mask_target=False)
cand=S(); cand.area=st1.area; cand.q_weight=st1.q_weight; cand.q_slope=st1.q_slope; cand.d_down=d0f; cand.ic=ic0; cand.reachable=np.isfinite(d0f)&vf
mm=metrics(ref,cand); rows.append({"domain":"Hailiutu","grid":"30m","method":"M0","width":"-",**mm,"elapsed_s":round(time.perf_counter()-t,2)})
print("M0",mm,flush=True)
for width in (512,1024):
    for method in ["M3","M4","M4opt"]:
        t=time.perf_counter()
        if method=="M3": cand=naive_independent_blocks(graph,wf,sf,grid.cell_area,target,tl,width,EPS,False)
        elif method=="M4": cand,_=block_state_transfer(graph,wf,sf,grid.cell_area,target,tl,width,EPS,False)
        else: cand,_=block_state_transfer_numba(graph,wf,sf,grid.cell_area,target,tl,width,EPS,False)
        mm=metrics(ref,cand); rows.append({"domain":"Hailiutu","grid":"30m","method":method,"width":width,**mm,"elapsed_s":round(time.perf_counter()-t,2)})
        print(width,method,mm,flush=True)
out=pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E1_第二研究区"
with (out/"E1_realweights.csv").open("w",newline="",encoding="utf-8-sig") as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
meta={"domain":"Hailiutu","grid":"30m","landcover":str(pathlib.Path(os.environ.get("GULLYCONN_LANDUSE_ROOT", ROOT.parent / "landuse")) / "2022_landcover.tif") + " (full 2022 product; classes 1,2,3,4,5,7,8)","n_valid":int(vf.sum()),"n_target":int(target.sum()),"water_cells":int(water.sum()),"weights_min_max":[float(wf[vf].min()),float(wf[vf].max())]}
(out/"E1_realweights_meta.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
print("saved",meta)
