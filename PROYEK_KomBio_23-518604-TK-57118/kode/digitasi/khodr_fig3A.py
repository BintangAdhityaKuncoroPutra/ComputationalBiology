"""Digitise Khodr 2016 Fig. 3A SAL circles by two independent rules (A: half-level edge, B: masked template)."""
import cv2,csv,numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
im=cv2.imread('khodr_fig3_screenshot.jpg',0).astype(float)
ys=(-0.09056482,23.91991304); X=lambda i:604.3495+0.78357*i
val=lambda y:ys[0]*y+ys[1]
S=lambda y,x:map_coordinates(im,[np.atleast_1d(y),np.atleast_1d(x)],order=1)
def centroid(x,y):          # centre of the fully visible legend symbol, by outer half-level edges
    r=np.arange(3,10,.02); o=[]
    for d,s in (((0,1),1),((0,1),-1),((1,0),1),((1,0),-1)):
        p=S(y+s*d[0]*r,x+s*d[1]*r); o.append(r[np.where((p<128)&(r<8.5))[0][-1]])  # last dark sample = outer edge
    return x+(o[0]-o[1])/2,y+(o[2]-o[3])/2
F=centroid(618,60);O=centroid(618,43);print('legend centres filled/open',F,O)
def edge(x,y0,kind,dxs):    # filled: bright->dark going down; open: outline dark->white interior going down
    o=[]
    for d in dxs:
        r=np.arange(y0-10,y0+1,.02);p=S(r,np.full(len(r),x+d))
        if kind=='f': k=[i for i in range(1,len(r)) if p[i-1]>128>=p[i]]
        else: k=[i for i in range(1,len(r)) if p[i-1]<128<=p[i] and r[i]>y0-7]
        if k:o.append(r[k[-1]])
    return np.array(o) if len(o)==len(dxs) else None
D={'f':[-4,-3,-2,2,3,4],'o':[-3,-2,2,3]}
def A(x,y0,kind,dxs=None):
    dxs=dxs or D[kind];ref=F if kind=='f' else O
    e=edge(x,y0,kind,dxs);r=edge(ref[0],ref[1],kind,dxs)
    return None if e is None or r is None else float(np.mean(e-r)+ref[1])
def B(x,y0,kind,rows,cols=None):
    ref=F if kind=='f' else O
    g=[(r,c) for r in rows for c in (cols if cols is not None else range(-6,7))]
    g=np.array(g,float);t=S(ref[1]+g[:,0],ref[0]+g[:,1])
    f=lambda q:np.mean((S(q[0]+g[:,0],q[1]+g[:,1])-t)**2)
    b=min((minimize(f,[y0+k,x],method='Powell',bounds=[(y0-3.5,y0+3.5),(x-1.2,x+1.2)]) for k in (-1.5,-.5,.5,1.5)),key=lambda s:s.fun)
    return float(b.x[0]),float(np.sqrt(b.fun)),float(b.x[1]-x)
print('CONTROL: visible Tg circles; centre from bottom edge, vs A and B')
for i,y in [(200,172),(225,157),(250,144),(275,128),(300,115)]:
    x=X(i); r=np.arange(y,y+10,.02)
    fb=lambda x0,y0:np.mean([(lambda q:q[np.where(S(q,np.full(len(q),x0+d))>128)[0][0]])(np.arange(y0,y0+10,.02)) for d in (2,3)])
    c=fb(x,y)-fb(*F)+F[1]
    a=A(x,y,'f',[-4,-3,3,4]);b=B(x,y,'f',np.arange(-7,1),[-6,-5,-4,-3,3,4,5,6])
    print(i,'bottom %.3f A %.3f B %.3f'%(val(c),val(a) if a else np.nan,val(b[0])),'rms',round(b[1]))
def sideA(x,y0,rows,right=True):
    # centre from side edges alone (used at Tg 100 pA, where the error-bar cap hides the top edge)
    def prof(cx,cy):
        r=np.arange(3,9,.02);o=[]
        for q in rows:
            for s in ((-1,1) if right else (-1,)):
                p=S(np.full(len(r),cy+q),cx+s*r);k=np.where(p>128)[0];o.append(s*r[k[0]] if len(k) else np.nan)
        return np.array(o)
    ref=prof(*F);best=[]
    for cy in np.arange(y0-2,y0+2,.05):
        d=prof(x,cy)-ref;best.append((np.nanmean((d-np.nanmean(d))**2),cy))
    return min(best)
print('CONTROL side',[(i,round(val(sideA(X(i),y,np.arange(-3.5,0,.5))[1]),3)) for i,y in [(200,172),(225,157),(250,144),(275,128),(300,115)]])
print('Tg100 side',[(rt,sideA(X(100),234.2,np.arange(-3.5,0,.5),rt),val(sideA(X(100),234.2,np.arange(-3.5,0,.5),rt)[1])) for rt in (True,False)])
print('TARGETS')
for g,k,i,y,rows,cols,dx in [
 ('Tg','f',50,260,np.arange(-8,-2),None,None),('Tg','f',75,248,np.arange(-8,-1),None,None),
 ('Tg','f',100,234,np.arange(-4,2),[-8,-7,-6,-5,5,6,7],[-7]),
 ('nonTg','o',50,263,np.arange(-6,-3),[-4,-3,-2,2,3,4],None),('nonTg','o',75,255,np.arange(-5,-2),[-4,-3,-2,-1,0,1,2,3,4],None),('nonTg','o',100,243.5,np.arange(-5,-2),[-4,-3,-2,-1,0,1,2,3,4],None)]:
    x=X(i);a=A(x,y,k,dx);b=B(x,y,k,rows,cols)
    print(g,i,'A',None if a is None else (round(a,2),round(val(a),3)),'B',round(b[0],2),round(val(b[0]),3),'rms %.0f dx %.2f'%b[1:])
r=np.arange(226.5,230.3,.02);c=[]
for d in (-6,-5):
    p=np.clip(250-S(r,np.full(len(r),X(100)+d)),0,None);p[r>229.6]=0;c.append((p*r).sum()/p.sum())
print('Tg100 cap y',c,'spikes',val(np.mean(c)))
print('EXTENSION 125-300')
for i,yt,yo in [(125,221,232),(150,207,217),(175,192,206),(200,172,192),(225,157,178),(250,144,167),(275,128,157),(300,115,145)]:
    x=X(i)
    a=A(x,yt,'f',[-4,-3,3,4]);b=B(x,yt,'f',np.arange(-7,1),[-6,-5,-4,-3,3,4,5,6]);
    s=sideA(x,yt,np.arange(-3.5,0,.5),False)
    print('Tg',i,'A',None if a is None else round(val(a),2),'B',round(val(b[0]),2),'rms',round(b[1]),'side',round(val(s[1]),2))
print('OPEN 150,200,225')
def outer(x,y0,dxs):
    o=[]
    for c in ((x,y0),O):
        e=[]
        for d in dxs:
            r=np.arange(c[1]-10,c[1]-3,.02);p=S(r,np.full(len(r),c[0]+d));e.append(r[np.where(p<128)[0][0]])
        o.append(np.array(e))
    return float(np.mean(o[0]-o[1])+O[1])
for i,y in [(150,217),(200,192),(225,178)]:
    x=X(i);b=B(x,y,'o',np.arange(-5,-3) if i==150 else np.arange(-8,-4),[-3,-2,-1,0,1,2,3])
    try:a=A(x,y,'o')
    except Exception as e:a=None
    print(i,'inner A',None if a is None else round(val(a),2),'outer A',round(val(outer(x,y,[-3,-2,-1,0,1,2])),2) if i>150 else None,'B',round(val(b[0]),2),'rms',round(b[1]),round(b[2],2))
