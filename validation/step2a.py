import vlib, geo, numpy as np, time
P=np.concatenate([vlib.primaries(vlib.phsp(f'v2_{i}'),1.25) for i in range(4)])
A=np.concatenate([vlib.phsp(f'v2_{i}') for i in range(4)])
print('all particles',len(A),' unscattered primaries',len(P))
h=0.1; R=8.0; nb=int(2*R/h)
H,xe,ye=np.histogram2d(P['x'],P['y'],bins=nb,range=[[-R,R],[-R,R]])
# open density from the clear centre
xc=0.5*(xe[1:]+xe[:-1]); X,Y=np.meshgrid(xc,xc,indexing='ij')
core=(np.abs(X)<2.5)&(np.abs(Y)<4.5)
rho=H[core].mean(); print('open counts/bin',rho,'+-',H[core].std(),' Poisson sd',np.sqrt(rho))
# Python tungsten path on a 3x3 sub-grid per bin
m=geo.example_mlc(); t=time.time()
Lmap=np.zeros((nb,nb,9))
off=np.array([-1,0,1])*h/3
for i in range(nb):
    for j in range(nb):
        k=0
        for dx in off:
            for dy in off:
                Lmap[i,j,k]=geo.wpath(m,xc[i]+dx,xc[j]+dy); k+=1
print('python paths',time.time()-t,'s')
np.savez('step2.npz',H=H,L=Lmap,xc=xc,rho=rho)
