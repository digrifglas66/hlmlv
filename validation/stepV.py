import vlib, geo, numpy as np, time, sys
from multiprocessing import Pool
from synchalc_geom import MLC, Layer
PROX=[(-0.15,-0.15)]*8+[(-1.5,1.5)]*13+[(-0.15,-0.15)]*8     # physical positions at mid-plane (IPOS=1)
DIST=[(2.4,2.4)]*9+[(-1.2,1.2)]*10+[(2.4,2.4)]*9
def vmlc():
    prox=Layer(nl=29,zmn=27.0,zthick=7.7,wprj=1.0,yoff=-14.5,gap=0.01,rtip=0.0,llen=20.0)
    dist=Layer(nl=28,zmn=35.5,zthick=7.7,wprj=1.0,yoff=-14.0,gap=0.01,rtip=0.0,llen=20.0)
    m=MLC([prox,dist],zfoc=0.0,ziso=100.0,ipos=1,rmax=20.0); m.set_positions([PROX,DIST]); return m
def edit(t):
    t=t.replace('0, 0, 0, 2, ORIENT, MODE, IPOS, NLAY','1, 0, 1, 2, ORIENT, MODE, IPOS, NLAY')
    t=t.replace('0.01, 8.0, 20.0, WPRJ','0.01, 0.0, 20.0, WPRJ')
    L=t.split('\n'); i=[k for k,l in enumerate(L) if 'proximal pairs 1-8' in l][0]
    L[i:i+6]=['-0.15, -0.15, 8','-1.5, 1.5, 13','-0.15, -0.15, 8','2.4, 2.4, 9','-1.2, 1.2, 10','2.4, 2.4, 9']
    return '\n'.join(L)
h=0.1; R=8.0; nb=int(2*R/h); xc=np.linspace(-R,R,nb+1); xc=0.5*(xc[1:]+xc[:-1])
offa=(np.arange(3)+0.5)/3*h-h/2; offb=(np.arange(20)+0.5)/20*h-h/2
def row(i):
    """Python leaf paths for iso x = xc[i] (across leaves) and every iso y (leaf travel).
    For ORIENT=1 the model's a coordinate is iso y and b is iso x."""
    m=vmlc()
    return np.array([[geo.wpath(m, xc[j]+da, xc[i]+db) for da in offa for db in offb] for j in range(nb)])
if __name__=='__main__':
    if 'run' in sys.argv:
        names=[f'vV_{i}' for i in range(4)]
        for k,n in enumerate(names): vlib.make(n,ncase=5000000,seeds=(3000+k,3100+k),ecut=2.0,pcut=0.01,extra=edit)
        print(vlib.run(names),flush=True)
        for l in open(vlib.AD+'vV_0.egslst'):
            if 'Leaves travel' in l or 'Leaf positions' in l or 'flat leaf' in l: print(l.rstrip())
    P=np.concatenate([vlib.primaries(vlib.phsp(f'vV_{i}'),1.25) for i in range(4)])
    H,_,_=np.histogram2d(P['x'],P['y'],bins=nb,range=[[-R,R],[-R,R]])
    with Pool(4) as p: L=np.array(p.map(row,range(nb)))
    X,Y=np.meshgrid(xc,xc,indexing='ij'); core=(np.abs(X)<2.0)&(np.abs(Y)<2.5); rho=H[core].mean()
    mu=1.0558*1.007; E=rho*np.exp(-mu*L).mean(axis=2)
    for lo,hi,lab in [(20,1e9,'E>20'),(2,20,'2<E<20'),(0,2,'E<2')]:
        s=(E>=lo)&(E<hi); print(f'{lab:8s} bins {s.sum():6d} obs {H[s].sum():9.0f} exp {E[s].sum():11.1f} chi2/bin {(((H-E)**2/np.maximum(E,1e-9))[s]).mean():.3f}')
    def e50(p,x):
        m=p.max(); return [round(x[k]+(m/2-p[k])/(p[k+1]-p[k])*(x[k+1]-x[k]),3) for k in range(len(x)-1) if (p[k]-m/2)*(p[k+1]-m/2)<0]
    sx=(np.abs(xc-0.3)<0.06)|(np.abs(xc+0.3)<0.06)
    print('y (leaf travel) 50% edges  MC',e50(H[sx,:].sum(0),xc),' python',e50(E[sx,:].sum(0),xc))
    sy=np.abs(xc)<0.3
    print('x (across leaves) 50% edges MC',e50(H[:,sy].sum(1),xc),' python',e50(E[:,sy].sum(1),xc))
