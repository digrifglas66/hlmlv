import os, re, subprocess, numpy as np
# Needs a configured EGSnrc: EGS_HOME, EGS_CONFIG and HEN_HOUSE set, and the
# accelerators BEAM_HALCMLC_TEST (and BEAM_SLABREF for step 4) built.
EH=os.environ['EGS_HOME'].rstrip('/')+'/'; AD=EH+'BEAM_HALCMLC_TEST/'
ENV=dict(os.environ)
EX=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','examples')+'/'
def make(name, base='static', ncase=1000000, seeds=(33,97), src=(-3.4,3.4,-3.4,3.4),
         ecut=None, pcut=None, iqin=0, energy=1.25, dist=25.0, rbeam=-1.0, extra=None, pegs521=False):
    t=open(EX+f'HALCMLC_TEST_{base}.egsinp').read()
    L=t.split('\n')
    L[3]=f'{ncase}, {seeds[0]}, {seeds[1]}, 99.0, 0, 0, 0, 0,  NCASE ETC.'
    L[4]=f'{iqin}, 1, {dist}, {rbeam}, 0.0, {src[0]:.6f}, {src[1]:.6f}, {src[2]:.6f}, {src[3]:.6f}, 0.0,  IQIN, ISOURCE + OPTIONS'
    L[6]=f'{energy}'
    t='\n'.join(L)
    if ecut is not None:
        t=re.sub(r'^0, 0, 0\.7, 0\.01,', f'0, 0, {ecut}, {pcut},', t, flags=re.M)
        t=re.sub(r'^0\.7, 0\.01, ', f'{ecut}, {pcut}, ', t, flags=re.M)
        t=t.replace('56.79, 0.7, 0.01,', f'56.79, {ecut}, {pcut},')
        t=t.replace('Global ECUT= 0.7', f'Global ECUT= {ecut}').replace('Global PCUT= 0.01', f'Global PCUT= {pcut}')
    if pegs521: t=t.replace('700ICRU','521ICRU')
    if extra: t=extra(t)
    open(AD+name+'.egsinp','w').write(t)
def run(names, timeout=3000, pegs='700icru'):
    ps=[subprocess.Popen(['BEAM_HALCMLC_TEST','-i',n,'-p',pegs],cwd=AD,env=ENV,
        stdout=open(AD+n+'.log','w'),stderr=subprocess.STDOUT) for n in names]
    return [p.wait(timeout) for p in ps]
def phsp(name):
    d=open(AD+name+'.egsphsp1','rb').read()
    assert d[:5]==b'MODE0'
    n=int(np.frombuffer(d[5:9],np.int32)[0])
    return np.frombuffer(d[28:28+n*28],dtype=np.dtype([('lat','<i4'),('e','<f4'),('x','<f4'),('y','<f4'),('u','<f4'),('v','<f4'),('wt','<f4')]))
def primaries(a, e0, z=100.0, tol=2e-4):
    """unscattered photons from the point source at the origin"""
    E=np.abs(a['e']); w=np.sqrt(np.maximum(0,1-a['u']**2-a['v']**2))
    ok=(np.abs(E-e0)<1e-5)
    r=np.sqrt(a['x']**2+a['y']**2+z*z)
    ok&=(np.abs(a['u']-a['x']/r)<tol)&(np.abs(a['v']-a['y']/r)<tol)
    return a[ok]
def dosezones(t):
    t=re.sub(r', 0, 0, AIR:', ', 1, 0, AIR:', t)
    t=re.sub(r', 0, 1, LAYER 1', ', 2, 1, LAYER 1', t)
    t=re.sub(r', 0, 2, LAYER 2', ', 3, 2, LAYER 2', t)
    t=re.sub(r'^(56\.79, [0-9.]+, [0-9.]+), 0, 0, 0', r'\1, 4, 0, 0', t, flags=re.M)
    return t
