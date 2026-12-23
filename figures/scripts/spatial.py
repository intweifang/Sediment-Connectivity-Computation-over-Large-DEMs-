"""Figure 10. Use archived M1/M3 arrays, E3 states, and the S15 common mask."""
from charts import *
import charts
from matplotlib.patches import ConnectionPatch
canvas(180,211)
f=charts.f
log={}
def map_ax(x,y,letter,label,top=False):
    title(x,y,letter,label)
    a=ax(x,y+5.8,85,56 if top else 51)
    box=(334,487,3968 if top else 3975,4065)
    frame(a,box)
    draw(a,L,ink,.4)
    if top and letter=='a':scale(a,339,3977,20)
    if letter=='a':north(a,342,4046,8)
    return a
def text(x,y,s,**kw):
    return f.text(x/180,1-y/211,s,**kw)
def bar(x,y,w,norm,cm,ticks,label):
    cax=ax(x,y,w,2.4)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=cax,orientation='horizontal',ticks=ticks,extend='both',extendfrac=.035)
    cb.ax.tick_params(labelsize=6.7,pad=1.4,length=1.6)
    cb.outline.set_linewidth(.38)
    text(x-2,y+1.1,label,ha='right',va='center',size=7.1)
def key(x,y,col,label):
    f.add_artist(Rectangle((x/180,1-(y+2.4)/211),3.1/180,2.4/211,transform=f.transFigure,fc=col,ec='#546673',lw=.27))
    text(x+4.3,y+1.25,label,va='center',size=6.7)
def colored(data,norm,cmap,lost=None):
    im=cmap(norm(data),bytes=True)
    if lost is not None:im[lost]=[76,83,91,255]
    return im
A=map_ax(2,2,'a','Baseline IC at 30 m',True)
ic,t=read(sdir/'adaptive_base/ic.tif')
sh=ic.shape
valid=mask(L,t,sh)
ic[~valid]=np.nan
lo,hi=np.nanpercentile(ic,[2,98])
log['a']={'p2':lo,'p98':hi}
norm=mc.Normalize(lo,hi)
view(A,ic,t,cmap='viridis',norm=norm)
bar(22,65,57,norm,'viridis',np.arange(-6.5,-3.0,.5),'IC')
B=map_ax(93,2,'b','Tiling error and lost reachability',True)
z=np.load(rev/'新证据/R1m12_maps/large30_unit_fixed5km2_M1_M3.npz')
i1,i3,r1,r3=[z[k].reshape(sh) for k in ('ic1','ic3','reach1','reach3')]
both=valid & np.isfinite(i1) & np.isfinite(i3)
diff=np.where(both,i3-i1,np.nan)
lost=valid&r1&~r3
limit=np.percentile(np.abs(diff[both]),99.9)
div=mc.LinearSegmentedColormap.from_list('div',['#153784','#538ec3','#bed9e9','#f9f8f3','#f8ce9a','#dc6a3d','#9c2716'],N=513)
norm=mc.Normalize(-limit,limit)
view(B,colored(diff,norm,div,lost),t)
# Densest window among predetermined grid-aligned candidate windows. No pixels are modified.
rh,cw=48,120
candidates=[]
changed=both&(diff!=0)
for r in range(512,sh[0]-rh//2,512):
    for c in range(0,sh[1]-cw+1,12):
        block=np.s_[r-rh//2:r+rh//2,c:c+cw]
        if both[block].mean()<.50 or lost[block].sum()==0:continue
        candidates.append((int(changed[block].sum()),r-rh//2,c))
_,r,c=max(candidates,key=lambda p:p[0])
sel=np.s_[r:r+rh,c:c+cw]
u=t*rio.transform.Affine.translation(c,r)
extent_zoom=extent(u,(rh,cw))
x0,x1,y0,y1=extent_zoom
log['b']={'lost':int(lost.sum()),'common':int(both.sum()),'nonzero':int(changed.sum()),'p99.9abs':float(limit),'inset_Albers_km':extent_zoom,'origin_row_col':[r,c],'inset_nonzero':int(changed[sel].sum())}
highlight='#973253'
B.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,fc='none',ec=highlight,lw=.97,zorder=8,path_effects=halo(2.2)))
inset=B.inset_axes([.286,.022,.355,.224])
view(inset,colored(diff[sel],norm,div,lost[sel]),u)
frame(inset,extent_zoom)
for sp in inset.spines.values():sp.set_linewidth(.77);sp.set_color(highlight)
inset.set_zorder(11)
scale(inset,x0+.14,y0+.10,0.5,5.8)
scale(B,339,3977,20)
B.add_artist(ConnectionPatch(xyA=(x0,y0),coordsA=B.transData,xyB=(.5,1),coordsB=inset.transAxes,ls=(0,(2,2)),color=highlight,lw=.68,zorder=10,path_effects=halo(1.3)))
bar(109,65,39,norm,div,[-.4,-.2,0,.2,.4],'M3 − M1')
key(152,65,'#4c535b','Lost reachability')
del i1,i3,r1,r3,both,changed,lost,diff
rows={r['candidate']:r for r in csv.DictReader((E3/'E3_comparisons.csv').open(encoding='utf-8-sig')) if r['reference']=='30km'}
with rio.open(root/'30m/30m.tif') as s:
    base=s.transform;N=s.width
    assert s.crs==crs
ref=np.load(E3/'state_30km.npz')
gid=ref['gids']; icref=ref['ic']
rr,cc=np.divmod(gid,N)
tb=base*rio.transform.Affine.translation(int(cc.min()),int(rr.min()))
rr-=rr.min();cc-=cc.min()
sh2=(rr.max()+1,cc.max()+1)
bound=float(rows['B0']['p99_abs'])
nc=mc.Normalize(-bound,bound)
for tag,x,letter,lab in [('B0',2,'c','Basin mask minus 30 km buffer'),('10km',93,'d','10 km minus 30 km buffer')]:
    a=map_ax(x,76,letter,lab)
    z=np.load(E3/('state_'+tag+'.npz'))
    assert np.array_equal(z['gids'],gid)
    cand=z['ic']
    common=np.isfinite(icref)&np.isfinite(cand)
    delta=cand[common]-icref[common]
    assert len(delta)==int(rows[tag]['n_common_finite']) and abs(delta.mean()-float(rows[tag]['mean_diff']))<1e-8
    diff=np.full(sh2,np.nan,dtype=np.float32)
    diff[rr[common],cc[common]]=delta
    missed=~np.isfinite(cand)&np.isfinite(icref)
    lost=np.zeros(sh2,bool)
    lost[rr[missed],cc[missed]]=1
    view(a,colored(diff,nc,div,lost),tb)
    log[letter]={'candidate':tag,'finite_only_at_ref':int(lost.sum()),'common':len(delta),'p99_abs':float(np.percentile(abs(delta),99)),'share_beyond_limits_pct':100*(abs(delta)>bound).mean(),'mean_diff':float(delta.mean())}
    scale(a,339,3980,20)
bar(35,135,65,nc,div,[-.1,-.05,0,.05,.1],'IC difference')
key(111,135,'#4c535b','Finite only at 30 km')
del lost,delta,diff,icref,gid,rr,cc,common
a=map_ax(2,146,'e','Hotspot overlap on the 500 m grid')
g=large/'common_grid/adaptive_base'
v,tg=read(g/'30m_hotspot_fraction_500m.tif')
def get(s):
    source = here.parent/'data'/'RT1_12.5m_large_adaptive_500m.tif' if s=='12.5m_ic_500m.tif' else g/s
    d,tr=read(source)
    assert tr==tg and d.shape==v.shape
    return d
ok=np.logical_and.reduce([np.isfinite(get(name+'_ic_500m.tif')) for name in ['12.5m','30m','90m','500m']])
w=get('90m_hotspot_fraction_500m.tif')
hot30=ok&(v>=.5); hot90=ok&(w>=.5)
inter=int((hot30&hot90).sum());union=int((hot30|hot90).sum())
assert (ok.sum(),hot30.sum(),hot90.sum())==(20878,1123,659)
assert abs(inter/union-.163185)<1e-6
log['e']={'common':int(ok.sum()),'30m':int(hot30.sum()),'90m':int(hot90.sum()),'intersection':inter,'union':union,'Jaccard':inter/union}
classes=np.where(ok,hot30*1+hot90*2,np.nan)
colors=['#e5e8e9','#c44d0b','#008981','#27204b']
view(a,classes,tg,cmap=mc.ListedColormap(colors),vmin=-.5,vmax=3.5)
a.text(339,3982,f'Jaccard = {inter/union:.3f}',fontsize=7,weight='bold')
for x,col,label in zip([3,24,46,67],colors,['Neither','30 m only','90 m only','Both']):key(x,205.5,col,label)
title(93,146,'f','Hotspot agreement with the 30 km reference')
a=ax(108,154,67.8,42)
x=np.arange(5)
for i,(field,col,ls,mark,name) in enumerate([('hotspot_jaccard',blue,'-','o','Jaccard'),('hotspot_recall',orange,'--','^','Recall')]):
    y=[float(rows[tag][field]) for tag in ['B0','5km','10km','15km','20km']]
    log[field]=y
    a.plot(x,y,color=col,ls=ls,marker=mark,ms=4,lw=1.15,label=name,markeredgecolor='white',mew=.38)
a.spines[['top','right']].set_visible(False)
a.grid(axis='y',color='#d3dcdf',lw=.4)
a.set_yticks(np.arange(980,1001,5)/1000);a.set_ylim(.979,1.0004)
a.set_xticks(x,['B0','5','10','15','20'])
a.set_xlim(-.15,4.2)
a.set_xlabel('Buffer width (km)',labelpad=2.5)
a.set_ylabel('Agreement',labelpad=2)
a.legend(loc='lower right',frameon=False,fontsize=7.4)
print(json.dumps(log,indent=2))
(Path(__file__).resolve().parents[1] / 'data' / 'Figure_10_checks.json').write_text(json.dumps(log,indent=2),encoding='utf8')
save('Figure_10')
