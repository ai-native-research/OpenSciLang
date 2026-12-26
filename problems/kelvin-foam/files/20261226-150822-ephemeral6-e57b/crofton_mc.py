import numpy as np, itertools, math
rng=np.random.default_rng(7)
def run(V,E,name,N=400000):
    V=np.array(V,float); c=V.mean(0); V=V-c; R=np.linalg.norm(V,axis=1).max()
    u=rng.normal(size=(N,3)); u/=np.linalg.norm(u,axis=1)[:,None]; t=rng.uniform(-R,R,N)
    h=V@u.T - t  # (nv,N)
    m=np.zeros(N)
    for i,j in E: m+= (np.sign(h[i])!=np.sign(h[j]))
    hit=m>0
    # measure of planes hitting: (1/2)*4pi*2R*frac
    Mest=0.5*4*math.pi*2*R*hit.mean()
    L=sum(np.linalg.norm(V[i]-V[j]) for i,j in E)
    print(name,"mean m=%.4f+-%.4f  piL/M_est=%.4f  M_est=%.4f  min m=%d"%(m[hit].mean(),m[hit].std()/math.sqrt(hit.sum()),math.pi*L/Mest,Mest,m[hit].min()))
cube=list(itertools.product([0,1],repeat=3)); E=[(i,j) for i in range(8) for j in range(i+1,8) if sum(abs(a-b) for a,b in zip(cube[i],cube[j]))==1]
run(cube,E,"cube (expect 4, M=3pi=%.4f)"%(3*math.pi))
T=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]; ET=list(itertools.combinations(range(4),2))
a=math.sqrt(8); M=0.5*6*a*(math.pi-math.acos(1/3))
run(T,ET,"tetra (expect %.4f, M=%.4f)"%(math.pi*6*a/M,M))
