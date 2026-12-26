// All pairs, no field approximation. One model per process.
// dainuofei, CC BY 4.0.
#include "field.h"
int main(int argc,char** argv) try {
    if(argc!=4 || !choose(argv[1])){
        cerr<<"Usage: polish model source.xyz target.xyz\n";
        return 1;
    }
    Cluster m=read_start(argv[2]);
    Min opt(m.size());
    Vec g;
    opt.solve(m,2000,1e-6);
    double e=exactFG(m,g);
    if(!isfinite(e) || !all_of(g.begin(),g.end(),[](double x){return isfinite(x);})
        || maxabs(g)>5e-6 || !connected(m))throw runtime_error("Failed to converge");
    xyz(argv[3],m,argv[1],"full=1",e);
    cout<<setprecision(15)<<e<<" "<<maxabs(g)<<" "<<core(m)<<" "<<exact_calls<<' '<<cpu()<<endl;
    return 0;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
