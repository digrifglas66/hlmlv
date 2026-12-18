import numpy as np
d=np.load('step2.npz'); H=d['H']; L=d['L']; xc=d['xc']; rho=float(d['rho'])
def expect(mu): return rho*np.exp(-mu*L).mean(axis=2)
def nll(mu):
    E=expect(mu)+1e-12; return (E-H*np.log(E)).sum()
g=np.linspace(0.8,1.4,61); mu=g[np.argmin([nll(v) for v in g])]
g=np.linspace(mu-0.01,mu+0.01,201); mu=g[np.argmin([nll(v) for v in g])]
E=expect(mu); print('fitted mu = %.4f /cm  (mu/rho = %.5f cm2/g for rho=19.3)'%(mu,mu/19.3))
for lo,hi,lab in [(20,1e9,'E>20'),(2,20,'2<E<20'),(0,2,'E<2')]:
    s=(E>=lo)&(E<hi)
    print(f'{lab:8s} bins {s.sum():6d}  obs {H[s].sum():9.0f}  exp {E[s].sum():11.1f}  chi2/bin {(((H-E)**2/np.maximum(E,1e-9))[s]).mean():.3f}')
X,Y=np.meshgrid(xc,xc,indexing='ij')
# worst bins
r=(H-E)/np.sqrt(np.maximum(E,1))
idx=np.argsort(-np.abs(r).ravel())[:8]
for k in idx: i,j=np.unravel_index(k,H.shape); print(' x=%6.2f y=%6.2f obs %5d exp %8.2f z=%5.1f'%(xc[i],xc[j],H[i,j],E[i,j],r[i,j]))
np.save('E.npy',E)
