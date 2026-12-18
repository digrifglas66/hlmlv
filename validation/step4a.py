import vlib, numpy as np, re, sys, glob
J=1.602176634e-13; AD=vlib.AD
def zones(n):
    t=open(AD+n+'.egslst').read()
    i=t.index('DOSE     MASS'); out={}
    for m in re.finditer(r'^\s+(\d)\s+([\d.E+-]+)\s+[\d.E+-]+\+/-\s*[\d.]+%\s+([\d.E+-]+)\+/-\s*([\d.]+)%',t[i:],re.M):
        out[int(m.group(1))]=(float(m.group(3))/J, float(m.group(4)), float(m.group(2)))
    return out
def ncase(n):
    return float(re.search(r'(\d+)\s*$',re.search(r'# INCIDENT[\s\S]*?\n\s*\n\s+1\s+1\s+.*',open(AD+n+'.egslst').read()).group(0)).group(1)) if False else None
def summary(prefix,N,e0,iq0=0):
    names=sorted(glob.glob(AD+prefix+'_?.egslst')); names=[x.split('/')[-1][:-7] for x in names]
    Z=np.array([[zones(n)[k][0] for k in (1,2,3,4)] for n in names])
    ph=[];cpu=[];warn=0
    for n in names:
        a=vlib.phsp(n); E=np.abs(a['e']).astype(float)
        q=(a['lat']>>29)&3    # 0 photon, 1 electron, 2 positron
        ke=np.where(q==0,E,E-0.511)
        ph.append((ke*a['wt']).sum()/N)
        lg=open(AD+n+'.egslst').read()+open(AD+n+'.log').read()
        cpu.append(float(re.search(r'CPUTIME per history =\s*([\d.E+-]+)',lg).group(1)))
        warn+=len(re.findall(r'(?i)HOWFAR_\w+ error|warning.*ustep|negative ustep|stuck|history .* lost',lg))
    Zm=Z.mean(0); dep=Zm.sum(); P=np.mean(ph)
    print('%-5s  air %.5f  layer1 %.5f  layer2 %.5f  below %.5f | deposited %.5f  phsp %.5f  sum %.5f  (of %.3f MeV)  escaped %.5f  sd(sum) %.5f  cpu/hist %.2e s  warnings %d'%(
        prefix,*Zm,dep,P,dep+P,e0,e0-dep-P,np.std(Z.sum(1)+np.array(ph))/2,np.mean(cpu),warn))
for p,N,e0 in [(a,int(b),float(c)) for a,b,c in (x.split(':') for x in sys.argv[1:])]: summary(p,N,e0)
