import vlib, re, subprocess, time
def solidmlc(t):
    t=vlib.dosezones(t)
    t=t.replace('1.0, -14.5, 0.01, 8.0','1.0, -14.5, 0.0, 8.0').replace('1.0, -14.0, 0.01, 8.0','1.0, -14.0, 0.0, 8.0')
    L=t.split('\n'); i=[k for k,l in enumerate(L) if 'proximal pairs 1-8' in l][0]
    L[i:i+6]=['18.0, 18.0, 29, proximal all closed, tips far outside the beam','18.0, 18.0, 28, distal all closed']
    return '\n'.join(L)
def slabref(t):
    t=vlib.dosezones(t)
    a=t.index('*********** start of CM SYNCHALC'); b=t.index('*********************end of all CMs')
    e,p='0.521','0.01'
    cm=f'''*********** start of CM SLABS with identifier REF  ***********
20.0, RMAX
solid tungsten slabs equivalent to the closed MLC
5, NSLABS
25.0, ZMIN
2.0, {e}, {p}, 1, 0, 0
AIR521ICRU
7.7, {e}, {p}, 2, 0, 0
W521ICRU
0.8, {e}, {p}, 1, 0, 0
AIR521ICRU
7.7, {e}, {p}, 3, 0, 0
W521ICRU
56.8, {e}, {p}, 4, 0, 0
AIR521ICRU
'''
    return t[:a]+cm+t[b:]
kw=dict(ecut=0.521,pcut=0.01,iqin=-1,energy=6.0,pegs521=True,src=(-1,1,-1,1))
