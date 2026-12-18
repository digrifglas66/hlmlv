import vlib,time
names=[f'v4D_{i}' for i in range(4)]
for i,n in enumerate(names): vlib.make(n,ncase=100000,seeds=(500+i,600+i),ecut=0.521,pcut=0.01,iqin=-1,energy=6.0,extra=vlib.dosezones,pegs521=True)
t=time.time(); print(vlib.run(names,pegs='521icru'),'%.0fs'%(time.time()-t))
