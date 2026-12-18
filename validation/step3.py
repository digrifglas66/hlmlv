import vlib, geo, numpy as np
pts=[(0.0,0.3),(3.05,0.3),(3.2,0.3),(3.5,0.3),(4.0,0.3),(4.6,0.3),(-3.3,-2.7),(0.0,5.5),(1.0,-5.6),(-2.0,6.2),(3.02,0.0),(0.0,4.99)]
N=2000000; h=0.0005
names=[]
for k,(x,y) in enumerate(pts):
    n=f'v3_{k}'; names.append(n)
    vlib.make(n,ncase=N,seeds=(5+k,77+k),ecut=2.0,pcut=0.01,src=(x/4-h,x/4+h,y/4-h,y/4+h))
for i in range(0,len(names),4): vlib.run(names[i:i+4])
m=geo.example_mlc(); mu=1.0558
cnt=[len(vlib.primaries(vlib.phsp(n),1.25)) for n in names]
T0=cnt[0]/N
print(' point          N_prim   T/T_open     L_BEAMnrc(cm)        L_python   (python: min..max over the 0.002 cm spot)')
for (x,y),c in zip(pts,cnt):
    T=c/N/T0; Lmc=-np.log(T)/mu if c>0 else np.inf; s=1/np.sqrt(max(c,1))/mu
    Ls=[geo.wpath(m,x+dx,y+dy) for dx in (-0.002,0,0.002) for dy in (-0.002,0,0.002)]
    Lp=-np.log(np.mean(np.exp(-mu*np.array(Ls))))/mu
    print('(%5.2f,%5.2f) %8d   %.5f   %7.3f +- %.3f   %7.3f   (%.3f..%.3f)'%(x,y,c,T,Lmc,s,Lp,min(Ls),max(Ls)))
