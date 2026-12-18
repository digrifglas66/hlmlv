import vlib,time
names=[f'v2_{i}' for i in range(4)]
for i,n in enumerate(names): vlib.make(n, ncase=5000000, seeds=(11+i,201+7*i), ecut=2.0, pcut=0.01)
t=time.time(); print(vlib.run(names), time.time()-t)
