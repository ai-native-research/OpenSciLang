import csv,sys,collections
D={}
for r in csv.DictReader(open(sys.argv[1])):
    D[(r['model'],float(r['gamma']),r['cut'],float(r['x']),r['stat'])]=(float(r['value']),float(r['se']) if r['se']!='nan' else float('nan'))
for m in ['thermal','uniform','a1.32','circ']:
  for g in [-1.0,-1.5]:
    b=D[(m,g,'none',0.0,'median')][0]; f=D[(m,g,'none',0.0,'f12')]
    print("%s g=%g baseline median=%.4f f12=%.6f(se %.1g)"%(m,g,b,f[0],f[1]))
    for cut in ['sharp','exp']:
      for x in [0.01,0.03,0.1,0.2,0.3,0.5]:
        md=D[(m,g,cut,x,'median')][0]-b; ff=(D[(m,g,cut,x,"f12")][0]/f[0]-1) if f[0]>0 else float("nan"); tv=D[(m,g,cut,x,'tv_theta')][0]
        print("   %s x=%g dmedian=%+.4f df12=%+.1f%% tv_theta=%.4g"%(cut,x,md,100*ff,tv))
