import vlib, numpy as np, re, time, sys
J=1.602176634e-13
cfg={'A':dict(ecut=2.0,pcut=0.01,N=2000000),'B':dict(ecut=0.7,pcut=0.01,N=1000000),'C':dict(ecut=0.521,pcut=0.01,N=1000000,p5=True)}
which=sys.argv[1:] or list(cfg)
for c in which:
    k=cfg[c]; names=[f'v4{c}_{i}' for i in range(4)]
    for i,n in enumerate(names): vlib.make(n,ncase=k['N'],seeds=(300+i,400+i),ecut=k['ecut'],pcut=k['pcut'],extra=vlib.dosezones,pegs521=k.get('p5',False))
    t=time.time(); rc=vlib.run(names,pegs='521icru' if k.get('p5') else '700icru'); print(c,'rc',rc,'wall %.0fs'%(time.time()-t),flush=True)
