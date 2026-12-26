import sys,time,json
sys.path.insert(0,'.')
from fe import *
modes=[('1S11',11,2347.58),('2S16',16,3443.51),('2S25',25,5398.3),('3S26',26,5620.57)]
grav = sys.argv[1]=='cowling'
fine=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
el=make_mesh(fine=fine)
print('elements',len(el),'grav',grav,flush=True)
shells={'core_100':(3380,3480),'h0_100':(3480,3580),'h100_391':(3580,3871),'h0_50':(3480,3530)}
out={}
for name,l,ft in modes:
    t=time.time()
    M=Model(el); f0,frac,near=find_mode(M,l,ft,grav)
    res={'f':f0,'frac':frac}
    eps=1e-3
    for sh,(r1,r2) in shells.items():
        fp=find_mode(Model(el,(r1,r2,eps)),l,f0,grav,iters=2)[0]
        fm=find_mode(Model(el,(r1,r2,-eps)),l,f0,grav,iters=2)[0]
        res[sh]=(fp-fm)/(2*eps)
    res['w100']=res['h0_100']/(res['h0_100']+res['h100_391'])
    out[name]=res
    print(name, {k:round(v,4) for k,v in res.items()}, 'near', [round(x,1) for x in near], round(time.time()-t),'s',flush=True)
