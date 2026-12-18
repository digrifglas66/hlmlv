import vlib, step4e, subprocess, time, shutil
def common(t):
    t=t.replace('Boundary crossing algorithm= PRESTA-I','Boundary crossing algorithm= EXACT').replace('Skin depth for BCA= 0','Skin depth for BCA= 3')
    return t.replace('20.0, RMAX','9.0, RMAX')
def solid64(t):
    t=step4e.solidmlc(t)
    t=t.replace('29, 27.0, 7.7','64, 27.0, 7.7').replace('28, 35.5, 7.7','64, 35.5, 7.7')
    t=t.replace('1.0, -14.5, 0.0, 8.0, 20.0','1.0, -32.0, 0.0, 8.0, 40.0').replace('1.0, -14.0, 0.0, 8.0, 20.0','1.0, -32.0, 0.0, 8.0, 40.0')
    t=t.replace('18.0, 18.0, 29,','18.0, 18.0, 64,').replace('18.0, 18.0, 28,','18.0, 18.0, 64,')
    return common(t)
def ref(t): return common(step4e.slabref(t)).replace('1, 2,  SCORING INPUT','1, 1,  SCORING INPUT')
kw=step4e.kw
names=[f'v4F_{i}' for i in range(4)]; refs=[f'v4G_{i}' for i in range(4)]
for i in range(4):
    vlib.make(names[i],ncase=200000,seeds=(900+i,950+i),extra=solid64,**kw)
    vlib.make(refs[i],ncase=200000,seeds=(900+i,950+i),extra=ref,**kw)
    shutil.move(vlib.AD+refs[i]+'.egsinp', vlib.EH+'BEAM_SLABREF/'+refs[i]+'.egsinp')
import sys
t=time.time()
if 'mlc' in sys.argv: print(vlib.run(names,pegs='521icru'),'%.0fs'%(time.time()-t))
if 'ref' in sys.argv:
    ps=[subprocess.Popen(['BEAM_SLABREF','-i',n,'-p','521icru'],cwd=vlib.EH+'BEAM_SLABREF',env=vlib.ENV,stdout=open(vlib.EH+'BEAM_SLABREF/'+n+'.log','w'),stderr=subprocess.STDOUT) for n in refs]
    print([p.wait() for p in ps],'%.0fs'%(time.time()-t))
