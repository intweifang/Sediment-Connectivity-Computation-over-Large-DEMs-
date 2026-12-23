"""Rebuild the two panels from the project archives. Run terrain.py first."""
from pathlib import Path
import os,sys,csv,json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, patheffects as pe, colors as mc,ticker
from matplotlib.patches import Rectangle,Patch
from matplotlib.lines import Line2D
import rasterio as rio, geopandas as gpd
from rasterio import features
from pyproj import Transformer
from scipy import ndimage as nd
from PIL import Image
here=Path(__file__).resolve().parent
os.chdir(here)
root=Path(os.environ['GULLYCONN_DATA_ROOT']).expanduser().resolve()
rev=root/'返修'
E1=rev/'本轮执行/E1_第二研究区'
E3=rev/'本轮执行/E3_输入范围'
large=root/'result_大流域'
sdir=large/'resolutions/30m/scenarios'
ink='#172f3d';gray='#526770';line='#a3b1b6';teal='#006f70';orange='#b44b14'
blue='#135c9a'
mpl.rcParams.update({'font.family':'Times New Roman','font.size':7.3,'axes.labelsize':7.3,'xtick.labelsize':6.9,'ytick.labelsize':6.9,'legend.fontsize':7,'text.color':ink,'axes.edgecolor':ink,'axes.labelcolor':ink,'axes.linewidth':.5,'xtick.color':ink,'ytick.color':ink,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,'mathtext.fontset':'stix','path.simplify':False})
bds=[gpd.read_file(root/f'大中小流域实验数据/{t}流域/边界_albers.shp') for t in '大中小']+[gpd.read_file(E1/'hailiutu_boundary_albers.shp')]
crs=bds[0].crs
L,M,S,H=[b.to_crs(crs).geometry.union_all() for b in bds]
proj=Transformer.from_crs(4326,crs,always_xy=True)
station=np.array(proj.transform(109.15,38.07))/1000
assert M.difference(L).area<1 and S.difference(M).area<1
def canvas(w,h):
    global W,Y,f
    W,Y=w,h
    f=plt.figure(figsize=(W/25.4,Y/25.4),facecolor='white')
def ax(x,y,w,h):return f.add_axes([x/W,1-(y+h)/Y,w/W,h/Y])
def title(x,y,letter,t):
    f.text(x/W,1-y/Y,'('+letter+')',weight='bold',size=9.5,va='top')
    f.text((x+6.8)/W,1-y/Y,t,weight='bold',size=9.2,va='top')
def draw(ax,g,c=ink,lw=.52,z=5,fill=None):
    xx,yy=np.array(g.exterior.xy)/1000
    if fill:ax.fill(xx,yy,facecolor=fill,edgecolor=c,lw=lw,zorder=z)
    else:ax.plot(xx,yy,color=c,lw=lw,zorder=z)
def frame(a,b):
    a.set_xlim(*b[:2]);a.set_ylim(*b[2:]);a.set_aspect('equal')
    a.set_xticks([]);a.set_yticks([])
    for sp in a.spines.values():sp.set_color('#93a5aa');sp.set_linewidth(.42)
def halo(w=1.7):return [pe.withStroke(linewidth=w,foreground='white')]
def scale(a,x,y,l,sz=6.6):
    dy=np.ptp(a.get_ylim())*.011
    a.plot([x,x,x+l,x+l],[y+dy,y,y,y+dy],lw=.92,color=ink,solid_capstyle='butt',zorder=9,path_effects=halo())
    a.text(x+l*.5,y+dy*1.6,str(l)+' km',ha='center',va='bottom',size=sz,path_effects=halo(),zorder=9)
def north(a,x,y,h):
    a.fill([x-h*.18,x,x+h*.18,x],[y,y+h,y,y+h*.22],color=ink,ec='white',lw=.5,zorder=9)
    a.text(x,y+h*1.1,'N',weight='bold',size=6.8,ha='center',va='bottom',path_effects=halo(),zorder=9)
def save(n):
    out=here.parent/'figures'; out.mkdir(exist_ok=True)
    f.savefig(out/(n+'.pdf'),dpi=600)
    f.savefig(out/(n+'.png'),dpi=600)
    with Image.open(here.parent/'figures'/(n+'.png')) as im:
        im.thumbnail((1480,1800),Image.Resampling.LANCZOS)
        im.convert('RGB').save(here.parent/'figures'/(n+'_preview.png'))
    plt.close(f)
def read(p):
    with rio.open(p) as s:
        assert s.crs==crs
        return s.read(1,masked=True).astype('float32').filled(np.nan),s.transform
def extent(t,sh):return (t.c/1e3,(t.c+sh[1]*t.a)/1e3,(t.f+sh[0]*t.e)/1e3,t.f/1e3)
def view(a,v,t,**kw):
    return a.imshow(v,extent=extent(t,v.shape),origin='upper',interpolation='nearest',**kw)
def mask(g,t,sh):
    return features.rasterize([(g,1)],out_shape=sh,transform=t,fill=0,dtype='uint8').astype(bool)
def relief(box,nx,step):
    x,X,y,Y=box
    with rio.open(root/'FABDEM/LP1_DEM_Project.tif',GEOREF_SOURCES='WORLDFILE') as s:
        win=rio.windows.from_bounds(x*1000,y*1000,X*1000,Y*1000,s.transform)
        ny=round(nx*(Y-y)/(X-x))
        ar=s.read(1,window=win,out_shape=(ny,nx),resampling=rio.enums.Resampling.bilinear,masked=True)
        assert ar.count()==ar.size
        t=rio.transform.from_bounds(x*1000,y*1000,X*1000,Y*1000,nx,ny)
    z=ar.data.astype('float32')
    grad=np.gradient(nd.gaussian_filter(z,.72),t.a)
    shade=np.tanh(step*(grad[1]+grad[0]*-.85))
    return z,t,shade
def tint(rgb,sh):
    return np.uint8(np.clip(rgb+sh[:,:,None],0,1)*255)
def scatter_streams(a,m,t):
    rr,cc=np.nonzero(m)
    a.scatter((t.c+(cc+.5)*t.a)/1000,(t.f+(rr+.5)*t.e)/1000,s=.095,marker='s',color='#155388',linewidths=0,rasterized=True,zorder=4)
def fig1():
    canvas(180,146)
    title(7,2,'a','Regional setting in northern China')
    title(76,2,'b','Nested domains in the Dali River region')
    title(7,78,'c','Hailiutu River basin')
    title(76,78,'d','Slope distributions at 30 m')
    a=ax(7.5,8,61.5,61.5)
    box=[271,521,3950,4200]
    z,t,sh=relief(box,1570,5)
    rgb=mc.LinearSegmentedColormap.from_list('land',['#bdcfd1','#e3e8dc','#f2ebd9','#d6c4a7'])(np.clip((z-530)/1240,0,1))[...,:3]
    a.imshow(tint(rgb,sh*.127),extent=box)
    frame(a,box)
    for lo in [108.5,109,109.5,110,110.5,111]:
        xx,yy=np.array(proj.transform(np.full(80,lo),np.linspace(36,40,80)))/1000
        a.plot(xx,yy,ls=(0,(3,3)),color=gray,alpha=.56,lw=.4)
        if lo in (108.5,109.5,110.5):a.text(np.interp(3950,yy,xx),3943,f'{lo}°E',ha='center',va='top',size=6.6)
    for la in [37,37.5,38,38.5,39]:
        xx,yy=np.array(proj.transform(np.linspace(108,112,80),np.full(80,la)))/1000
        a.plot(xx,yy,ls=(0,(3,3)),color=gray,alpha=.56,lw=.4)
        if la!=39:a.text(265,np.interp(271,xx,yy),f'{la:g}°N',rotation=90,va='center',ha='right',size=6.5)
    for g,c,col in [(H,orange,'#eda461'),(L,teal,'#5aafa1')]:
        draw(a,g,c,.76,fill=mc.to_rgba(col,.83))
    a.text(376,4143,'Hailiutu',weight='bold',color='#8b3d10',size=8,path_effects=halo())
    a.text(406,4074,'Dali region',weight='bold',color='#004d4a',size=8,path_effects=halo())
    north(a,497,4154,20);scale(a,285,3962,50)
    b=ax(76,8,102,61.5)
    box=[332,489,3973,4067.66]
    z,t,sh=relief(box,2530,2.5)
    rgb=np.empty(z.shape+(3,),np.float32);rgb[:]=mc.to_rgb('#f1f0ec')
    cols=['#d9dfbd','#91c7b9','#379c91']
    gain=np.full(z.shape,.066,dtype='float32')
    for g,col in zip([L,M,S],cols):
        inside=mask(g,t,z.shape);rgb[inside]=mc.to_rgb(col);gain[inside]=.133
    b.imshow(tint(rgb,sh*gain),extent=box)
    frame(b,box)
    for g in [L,M,S]:draw(b,g,'#27444a',.46)
    trgt,tx=read(sdir/'fixed_5km2_w1/target_used.tif')
    scatter_streams(b,trgt>0,tx)
    for x,y,s in [(395,4043,'S1'),(470,4010,'S2'),(425,4015,'S3')]:
        b.text(x,y,s,weight='bold',ha='center',va='center',size=10,zorder=9,path_effects=halo(2))
    north(b,481.5,4052,7);scale(b,337,3978,20)
    b.text(408,3980,'S = S3      M = S2 + S3      L = S1 + S2 + S3',va='center',ha='center',size=7.1,weight='bold',path_effects=halo())
    b.legend(handles=[Patch(facecolor=v,edgecolor='#364e52',lw=.4,label=lab) for v,lab in zip(cols,['S1','S2','S3'])]+[Line2D([],[],color='#155388',lw=1,label='Channel network')],loc='lower center',bbox_to_anchor=(.5,-.098),ncol=4,handlelength=1.55,columnspacing=1.6,frameon=False,borderaxespad=0)
    c=ax(7.5,84,61.5,60)
    box=[285,392,4079,4183.39]
    z,t,sh=relief(box,1550,5)
    inside=mask(H,t,z.shape)
    warm=mc.LinearSegmentedColormap.from_list('warm',['#fdf1ce','#f5cc85','#e49854','#af522c','#703321'])
    rgb=warm(np.clip((z-1000)/500,0,1))[...,:3]
    rgb[~inside]=mc.to_rgb('#f2f1ec')
    c.imshow(tint(rgb,sh*np.where(inside,.12,.046)),extent=box)
    draw(c,H,'#873f19',.6)
    frame(c,box)
    with rio.open(E1/'hailiutu_fabdem_30m.tif') as s: ht=s.transform
    scatter_streams(c,np.load(here.parent/'data'/'Hailiutu_routing.npz')['target'],ht)
    c.plot(*station,marker='*',markersize=9,mfc=ink,mec='white',mew=.65,zorder=10)
    c.annotate('Hanjiamao',station,xytext=(347,4093),ha='right',va='center',arrowprops=dict(arrowstyle='-',lw=.68,shrinkB=3,color=ink),size=7.3,zorder=11,path_effects=halo())
    north(c,384,4165,8);scale(c,291,4084,20)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=mc.Normalize(1000,1500),cmap=warm),cax=ax(11,113.5,1.7,18),ticks=[1000,1250,1500])
    cb.ax.tick_params(labelsize=6.2,length=1.6,pad=1)
    c.text(289,4137,'Elevation (m)',size=6.6)
    d=ax(89,85,87,47)
    d.set_xscale('log');d.set_xlim(.0043,2.05);d.set_ylim(0,103)
    d.set_xticks([.005,.01,.025,.05,.1,.25,.5,1,2],['0.005','0.01','0.025','0.05','0.1','0.25','0.5','1','2'])
    d.xaxis.set_minor_locator(ticker.NullLocator())
    d.set_yticks(range(0,101,20))
    d.grid(axis='y',lw=.42,color='#d6dfe1')
    d.spines[['top','right']].set_visible(False)
    d.set_xlabel('Slope tangent (log scale)',labelpad=3);d.set_ylabel('Cumulative share of cells (%)',labelpad=3)
    d.axvline(.005,color=gray,ls=':',lw=.65)
    for fname,col,lab,ls in [('Hailiutu',orange,'Hailiutu','-'),('DaliMiddle',teal,'Dali middle','--')]:
        x,v=np.loadtxt(here.parent/'data'/(fname+'_ECDF.csv'),delimiter=',',skiprows=1).T
        d.plot(np.r_[x[0],x],np.r_[0,v],color=col,lw=1.48,ls=ls,label=lab)
        d.scatter([x[0]],[v[0]],s=13,color=col,zorder=6,clip_on=False)
        d.text(.007,v[0]+1.8,'%.2f%%'%v[0],va='bottom',color=col,weight='bold',size=7.1)
    d.text(.011,87,'Hailiutu',size=8,weight='bold',color=orange)
    d.text(.138,70,'Dali middle',size=8,weight='bold',color=teal,ha='center')
    save('Figure_1')
if __name__=='__main__' and '1' in sys.argv:fig1()
