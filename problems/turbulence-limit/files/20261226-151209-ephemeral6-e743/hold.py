import numpy as np
P=np.load('P.npy',allow_pickle=True).item()
Re=dict(B=495.6,C=1132.2,D=1972.0,E=3026.8,F=6006.4,G=12054.5)
Yp={549:7.59121,998:7.96943,2001:8.52247,5197:None}
import sys
Yp[5197]=float(sys.argv[1])
IY=Yp[5197]-(Yp[549]+Yp[998]+Yp[2001])/3
for law,f in [('log',np.log),('inv4',lambda r:-r**-0.25)]:
    X=np.c_[np.ones(4),[f(Re[k]) for k in 'BCDE']]; b=np.linalg.lstsq(X,[P[k] for k in 'BCDE'],rcond=None)[0]
    pr=lambda r:b[0]+b[1]*f(r)
    IYp=pr(5197)-(pr(549)+pr(998)+pr(2001))/3
    eF=P['F']-pr(Re['F']); eG=P['G']-pr(Re['G']); eY=IY-IYp
    # offset calibrated Y5197
    off=np.mean([Yp[r]-pr(r) for r in (549,998,2001)])
    print(law,'coef',np.round(b,5),'Y5197abs %.5f err %.5f'%(pr(5197),Yp[5197]-pr(5197)),'IYpred %.5f IY %.5f eY %+.5f eF %+.5f eG %+.5f D %+.5f  offsetpred %.5f'%(IYp,IY,eY,eF,eG,eG-eY,pr(5197)+off))
