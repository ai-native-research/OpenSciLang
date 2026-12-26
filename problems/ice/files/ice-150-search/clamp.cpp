// Swap proton orientations by molecule ID, then relax only orientations.
// Test what is lost if a ring reversal cannot move the oxygens.
// dainuofei, CC BY 4.0.
#include "field.h"

double torque(Vec& g){
    // Validate the translational derivatives before imposing the constraint.
    for(double x:g)check_number(x,"nonfinite clamp derivative");
    for(int k=0;k<int(g.size());k+=6)g[k]=g[k+1]=g[k+2]=0.;
    return maxabs(g);
}
#ifndef ICE150_TORQUE_TEST
int main(int argc,char** argv) try {
    if(argc!=6||!choose(argv[1]))return 1;
    string model=argv[1];
    Cluster m=read_start(argv[2]), other=read_start(argv[3]);
    if(m.size()!=other.size())return 1;
    for(size_t i=0;i<m.size();i++){
        m[i].z=other[i].z;
        m[i].x=other[i].x;
    }
    Vec g,h,d; Cluster trial=m;
    double e=exactFG(m,g);
    double step=.002;
    int it=0;
    for(;it<4000 && torque(g)>3e-6;it++){
        double slope=inner(g,g);
        check_number(slope,"nonfinite clamp slope");
        bool accept=false;
        for(int bt=0;bt<30;bt++){
            for(size_t i=0;i<m.size();i++)trial[i]=step6(m[i],&g[6*i],-step/SCALE);
            double en=exactFG(trial,h);
            if(en<=e-.0001*step*slope+1e-10){
                // Keep the update below a local instability at small gradient.
                step=min(.005,1.1*step);
                e=en;g.swap(h);m.swap(trial);accept=true;break;
            }
            step*=.5;
        }
        if(!accept)break;
    }
    double top=torque(g);
    if(top>2e-5 || !isfinite(e) || !connected(m))throw runtime_error("torque did not converge");
    xyz(argv[4],m,model,"fixed_O=1",e);
    Min opt(m.size());
    opt.solve(m,2200,1e-6);
    double r=exactFG(m,g);
    if(!isfinite(r)||maxabs(g)>5e-6||!connected(m))throw runtime_error("release did not converge");
    xyz(argv[5],m,model,"released=1",r);
    cout<<it<<" "<<top<<" "<<maxabs(g)<<" "<<cpu()<<endl;
    return 0;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
#endif
