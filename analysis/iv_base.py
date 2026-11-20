"""Instrument geometry shared by the IV scripts: anchors, straight segments, and randomly shifted (placebo) segments."""
from base import *
import geopandas as gpd
from shapely.geometry import LineString
from shapely import affinity
s=pd.read_pickle('stations_v2.pkl').set_index('name')
from segments import SEG, PL
P=gpd.GeoSeries(gpd.points_from_xy(s.lon,s.lat),index=s.index,crs=4326).to_crs(32639)
g=gpd.read_file('../data/tehran_grid_with_metro_buffers_finall_1.gpkg'); c=g.geometry.centroid
anchors=sorted({a for _,a,_,_ in SEG}|{b for _,_,b,_ in SEG})
Danc=np.stack([c.distance(P[a]).values for a in anchors],1).min(1)
yrs=np.array([y for *_,y in SEG],float)
def gz_from(lines,R):
    D=np.stack([c.distance(L).values for L in lines],1)
    gz=np.where(D<=R,yrs[None,:],np.inf).min(1); gz[np.isinf(gz)]=np.nan
    return pd.Series(gz,index=g.grid_id.values)
def shifted(rng):
    out=[]
    for _,a,b,_ in SEG:
        A,B=P[a],P[b]; dx,dy=B.x-A.x,B.y-A.y; L=np.hypot(dx,dy); nx,ny=-dy/L,dx/L
        d=rng.uniform(1500,3000)*rng.choice([-1,1])
        out.append(LineString([(A.x+nx*d,A.y+ny*d),(B.x+nx*d,B.y+ny*d)]))
    return out
real=[LineString([P[a],P[b]]) for _,a,b,_ in SEG]
def shifted2(rng,lo=3000,hi=5000):
    out=[]
    for _,a,b,_ in SEG:
        A,Bp=P[a],P[b]; dx,dy=Bp.x-A.x,Bp.y-A.y; L=np.hypot(dx,dy); nx,ny=-dy/L,dx/L
        d=rng.uniform(lo,hi)*rng.choice([-1,1])
        out.append(LineString([(A.x+nx*d,A.y+ny*d),(Bp.x+nx*d,Bp.y+ny*d)]))
    return out
