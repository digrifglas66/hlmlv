import vlib, geo, numpy as np
from multiprocessing import Pool
mu=1.0558*1.007
xc=np.linspace(-6,6,49); xc=0.5*(xc[1:]+xc[:-1])
cs=np.linspace(-6.5,6.5,651)
def T_for_c(c):
    m=geo.example_mlc()
    m.set_positions([[(c-0.5,c+0.5)]*29,[(c-0.5,c+0.5)]*28])
    return [np.mean([np.exp(-mu*geo.wpath(m,x+dx,y)) for dx in (-0.08,0.0,0.08) for y in (0.25,0.75,-2.3)]) for x in xc]
if __name__=='__main__':
    with Pool(4) as p: T=np.array(p.map(T_for_c,cs))
    pred=T.mean(0)
    names=[f'v5b_{i}' for i in range(4)]
    P=np.concatenate([vlib.primaries(vlib.phsp(n),1.25) for n in names])
    x,y=P['x'].astype(float),P['y'].astype(float); w=((x*x+y*y+1e4)/1e4)**1.5
    sel=(np.abs(y)<13)
    h,_=np.histogram(x[sel],bins=48,range=(-6,6),weights=w[sel]); n,_=np.histogram(x[sel],bins=48,range=(-6,6))
    k=(h*pred).sum()/(pred*pred).sum()   # scale
    z=(h-k*pred)/(h/np.sqrt(n))
    print('  x    MC/mean  python/mean   z')
    for xi,a,b,zi in zip(xc,h/h.mean(),pred/pred.mean(),z): print('%6.3f  %.4f  %.4f  %5.2f'%(xi,a,b,zi))
    print('chi2/dof vs python shape: %.2f   vs flat: %.2f'%((z**2).sum()/47, (((h-h.mean())/(h/np.sqrt(n)))**2).sum()/47))
