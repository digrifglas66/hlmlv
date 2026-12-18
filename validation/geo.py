import sys, math, numpy as np
import os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','tests'))
from synchalc_geom import MLC, Layer
def example_mlc(positions='static'):
    prox=Layer(nl=29,zmn=27.0,zthick=7.7,wprj=1.0,yoff=-14.5,gap=0.01,rtip=8.0,llen=20.0)
    dist=Layer(nl=28,zmn=35.5,zthick=7.7,wprj=1.0,yoff=-14.0,gap=0.01,rtip=8.0,llen=20.0)
    m=MLC([prox,dist],zfoc=0.0,ziso=100.0,ipos=0,rmax=20.0)
    p=[(-0.5,-0.5)]*8+[(-5.0,5.0)]*13+[(-0.5,-0.5)]*8
    d=[(6.0,6.0)]*9+[(-3.0,3.0)]*10+[(6.0,6.0)]*9
    m.set_positions([p,d]); return m
def wpath(m,x,y):
    d=np.array([x,y,100.0]); u=d/np.linalg.norm(d); p=[0.0,0.0,0.0]; tot=0.0
    for L,lay in enumerate(m.layers):
        jc=int(math.floor(y-lay.yoff))      # leaf index (0-based) at iso
        for j in range(max(0,jc-1),min(lay.nl,jc+2)):
            for ib in range(2):
                iv=m.lfint(L,j,ib,p,list(u))
                if iv: tot+=iv[1]-iv[0]
    return tot
