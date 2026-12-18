import geo, numpy as np, time
from multiprocessing import Pool
d=np.load('step2.npz'); xc=d['xc']; h=0.1; nb=len(xc)
offx=(np.arange(3)+0.5)/3*h-h/2; offy=(np.arange(20)+0.5)/20*h-h/2
def row(i):
    m=geo.example_mlc(); out=np.zeros((nb,60))
    for j in range(nb):
        out[j]=[geo.wpath(m,xc[i]+dx,xc[j]+dy) for dx in offx for dy in offy]
    return out
if __name__=='__main__':
    t=time.time()
    with Pool(4) as p: L=np.array(p.map(row,range(nb)))
    print(L.shape,time.time()-t)
    np.savez('step2.npz',H=d['H'],L=L,xc=xc,rho=d['rho'])
