import cv2,numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
im=cv2.imread('wayman_fig3.png',0).astype(float)
S=lambda y,x:map_coordinates(im,[np.atleast_1d(y),np.atleast_1d(x)],order=1)
yv=np.polyfit([398.36,620.44,842.45,1064.54],[6,4,2,0],1);V=lambda y:np.polyval(yv,y)
P={('Tg',25):(245,1050),('Tg',50):(378.7,931.2),('Tg',75):(512.4,790.6),('Tg',100):(645.7,672.3),
('nonTg',25):(245,1064.5),('nonTg',50):(378.7,1031),('nonTg',75):(512.4,909.6),('nonTg',100):(645.7,787.3)}
def pts(x,y,angs):
    o=[]
    for a in angs:
        r=np.arange(14.5,6,-.02);p=S(y+r*np.sin(a),x+r*np.cos(a));k=np.where(p<128)[0]
        if len(k) and k[0]>5:o.append((x+r[k[0]]*np.cos(a),y+r[k[0]]*np.sin(a)))
    return np.array(o)
def circ(x,y,angs,R=None):
    q=pts(x,y,angs)
    if R is None: f=lambda p:np.hypot(q[:,0]-p[0],q[:,1]-p[1])-p[2];s=least_squares(f,[x,y,10],loss='soft_l1',f_scale=.3)
    else: f=lambda p:np.hypot(q[:,0]-p[0],q[:,1]-p[1])-R;s=least_squares(f,[x,y],loss='soft_l1',f_scale=.3)
    return s.x,len(q)
tmpl={}
def B(x,y,kind,angsmask):
    # masked synthetic-symbol match: disc (filled) or ring+white core (open), blurred
    R=11.3; yy,xx=np.mgrid[-14:15,-14:15]
    A=np.arctan2(yy,xx);m=angsmask(A)&(np.hypot(xx,yy)<14)
    def mod(p):
        d=np.hypot(xx-p[1],yy-p[0]);o=255/(1+np.exp(-(d-p[2])/.7))
        if kind=='o':o=o+255/(1+np.exp((d-(p[2]-3.5))/.7))
        return np.clip(o,0,255)
    I=S((yy+y).ravel(),(xx+x).ravel()).reshape(yy.shape)
    s=least_squares(lambda p:((mod(p)-I)[m]).ravel()/255,[0,0,10.5],loss='soft_l1',f_scale=.2)
    return y+s.x[0],s.x[2]
res={}
for (g,i),(x,y) in P.items():
    up=(g,i)==('Tg',25)
    a=np.radians(np.r_[-175:-110:5,-70:-5:5] if up else np.r_[-65:-50:5,20:160:5] if g=='Tg' else np.r_[25:155:5,-65:-50:5,-130:-115:5])
    p,n=circ(x,y,a,R=None if not up else 9.9)
    f=(lambda A:(A<-0.2)&(abs(A+np.pi/2)>.35)&(A>-2.9)) if up else (lambda A:(abs(A+np.pi/2)>.5)&(abs(np.sin(A))>.35))
    b=B(x,y,'f' if g=='Tg' else 'o',f)
    # SEM cap: horizontal line above symbol
    xs=np.r_[x-9:x-5,x+5:x+9];prof=np.array([S(np.arange(y-95,y-13,.1),np.full(820,q)) for q in xs]).mean(0)
    d=np.clip(190-prof,0,None);yy=np.arange(y-95,y-13,.1);k=np.where(d>60)[0]
    caps=[]
    if len(k):
        for grp in np.split(k,np.where(np.diff(k)>3)[0]+1):caps.append(round(float((d[grp]*yy[grp]).sum()/d[grp].sum()),1))
    res[g,i]=(V(p[1]),V(b[0]));print(g,i,'A %.3f'%V(p[1]),'R',None if len(p)<3 else round(p[2],2),'B %.3f'%V(b[0]),'R %.2f'%b[1],'caps',[(c,round(V(c)-V(p[1]),2)) for c in caps])
# Tg 25 pA: its top is hidden by the error-bar cap and its bottom by the control symbol, so use the two sides only.
def side_points(x,y,rows):
    L=[];Rr=[]
    for q in rows:
        r=np.arange(5,15,.02)
        for s,o in ((-1,L),(1,Rr)):
            p=S(np.full(len(r),y+q),x+s*r);k=np.where(p>128)[0]
            if len(k):o.append((x+s*r[k[0]],y+q))
    return np.array(L),np.array(Rr)
print('SIDE FIT: control on fully visible symbols, then Tg 25')
for (g,i),(x,y) in [(k,v) for k,v in P.items() if k[0]=='Tg'][1:]+[(('Tg',25),P['Tg',25])]:
    out=[]
    for rows in (np.arange(-5,4.1,.5),np.arange(-4,3.1,.5)):
        l,r=side_points(x,y,rows);q=np.vstack([l,r])
        f=lambda p:np.hypot(q[:,0]-p[0],q[:,1]-p[1])-9.9
        s=least_squares(f,[x,y],loss='soft_l1',f_scale=.3);out.append(round(float(V(s.x[1])),3))
    print(g,i,out)
