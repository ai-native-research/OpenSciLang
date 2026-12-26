// Mechanism control on the Tu path from the broader enumeration.
// dainuofei, CC BY 4.0. No changes to the original Graph::flip geometry.
#define ICE_PATH_RING
#include "sweep.cpp"
int main(int argc,char** argv) try {
    if(argc!=3 || !choose("tip4p"))return 1;
    Cluster m=read_start(argv[1]);
    if(m.size()!=150 || !connected(m))throw NumericError("bad input");
    Graph origin(m,true);
    vector<int> p{110,30,91,40,128,77,111};
    if(origin.to[111][1]!=-1 || origin.to[111][0]<0)throw NumericError("end");
    Cluster t=origin.flip(m,p,false);
    Min opt(t.size());
    Vec g;
    opt.solve(t,2200,4e-6);
    double e=exactFG(t,g);
    if(maxabs(g)>5e-5 || !connected(t))throw NumericError("convergence");
    xyz(argv[2],t,"tip4p","control=one_arm",e);
    return 0;
} catch(const exception& e) {
    cerr<<"failed: "<<e.what()<<endl;
    return 2;
}
