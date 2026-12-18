import vlib, numpy as np, time, re
def seqpath(t): return re.sub(r'^\$EGS_HOME/BEAM_HALCMLC_TEST/sweep_gap.seq', vlib.AD+'sweep_gap.seq', t, flags=re.M)
import shutil; shutil.copy(vlib.EX+'sweep_gap.seq', vlib.AD)
names=[f'v5b_{i}' for i in range(4)]
for i,n in enumerate(names): vlib.make(n,base='dynamic',ncase=50000000,seeds=(2000+i,2100+i),ecut=2.0,pcut=0.01,extra=seqpath)
t=time.time(); print(vlib.run(names),'%.0fs'%(time.time()-t))
P=np.concatenate([vlib.primaries(vlib.phsp(n),1.25) for n in names])
A=np.concatenate([vlib.phsp(n) for n in names])
for lab,S in [('primaries',P),('all photons',A[((A['lat']>>29)&3)==0])]:
    sel=(np.abs(S['y'])<13)
    h,e=np.histogram(S['x'][sel],bins=48,range=(-6,6))
    m=h.mean(); chi=((h-m)**2/m).sum()
    sl=np.polyfit(0.5*(e[1:]+e[:-1]),h/m,1)[0]
    print('%-12s 0.25-cm bins over |x|<6: mean %.0f  rel.sd %.4f (Poisson %.4f)  chi2/dof %.2f  slope %.5f /cm  min/max %.4f %.4f'%(lab,m,h.std()/m,1/np.sqrt(m),chi/47,sl,h.min()/m,h.max()/m))
hy,ey=np.histogram(P['y'][np.abs(P['x'])<6],bins=26,range=(-13,13)); print('y-profile (1-cm bins, relative):',np.round(hy/hy.mean(),3))
