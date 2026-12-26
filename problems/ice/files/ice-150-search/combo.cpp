// Simultaneous path and cycle on the saved winner. dainuofei, CC BY 4.0.
// Reuse the same graph, rigid moves, acceptance and exact relaxation as sweep.
#define ICE_PATH_RING
#include "sweep.cpp"

int main(int argc,char** argv) try {
    bool audit=argc>1 && string(argv[argc-1])=="--audit";
    if(audit)--argc;
    if((argc!=6 && argc!=7) || !choose(argv[1]))return 1;
    string model=argv[1],prefix=argv[3];
    double target[2]={stod(argv[4]),stod(argv[5])};
    for(double x:target)check_number(x,"nonfinite target");
    double best[2]={target[0],target[1]};
    Cluster m=read_start(argv[2]);
    Min solver(m.size()); Vec g;
    solver.solve(m,2000,1e-6);
    double ref=exactFG(m,g);
    int base=core(m);
    if(!isfinite(ref)||maxabs(g)>5e-6||!connected(m)||abs(ref-target[base>=CORE])>2e-6)
        throw runtime_error("base state");
    Graph graph(m,true);
    Group paths,cycles;
    graph.enumerate(10,[&](const vector<int>& p,bool loop){
        (loop?cycles:paths).push_back(p);
    });
    int tested=0,failed=0,lower=0,gain=0,changed=0,matched=0;
    Audit trace(audit,prefix,model);
    ofstream log(prefix+".csv");
    if(!log)throw runtime_error("cannot write trial log");
    log<<"move,core,lower,gain,changed,graph_match\n";
    for(const auto& p:paths){
        if(p.size()>8)continue;  // at most seven path edges, cycle length >= 3
        vector<bool> busy(m.size());
        for(int v:p)busy[v]=true;
        for(const auto& c:cycles) {
            if(p.size()-1+c.size()>10 ||
               any_of(c.begin(),c.end(),[&](int v){return busy[v];}))continue;
            string code=label(p,false)+"+"+label(c,true);
            if(argc==7 && code!=argv[6])continue;  // a single specified control
            if(!trace.want(code))continue;
            Cluster trial=graph.flip(graph.flip(m,p,false),c,true);
            tested++;
            double e;
            try {
                solver.solve(trial,2200,4e-6);
                e=exactFG(trial,g);
                if(maxabs(g)>5e-5||!connected(trial))throw NumericError("gradient or geometry");
            } catch(const NumericError& err){
                cerr<<code<<" failed: "<<err.what()<<endl;
                failed++;
                log<<code<<",-1,,,,\n";
                continue;
            }
            auto ideal=graph.edges;
            auto reverse=[&](const vector<int>& a,bool loop){
                for(int h=0;h<int(a.size())-1+int(loop);h++){
                    int i=a[h],j=a[(h+1)%a.size()];
                    ideal.erase({i,j});ideal.emplace(j,i);
                }
            };
            reverse(p,false);reverse(c,true);
            Graph after(trial,false);
            int n=core(trial), k=(n>=CORE);
            trace.record(code,trial,e,g,n);
            bool down=e<ref-1e-5, better=e<target[k]-1e-5;
            bool cross=k!=(base>=CORE), same=ideal==after.edges;
            lower+=down;gain+=better;changed+=cross;matched+=same;
            log<<code<<","<<n<<","<<down<<","<<better<<","<<cross<<","<<same<<"\n";
            if(better && e<best[k]-1e-6){
                best[k]=e;
                xyz(prefix+(k?"-i.xyz":"-u.xyz"),trial,model,"move="+code,e);
            }
            if(tested%200==0)cout<<"progress "<<tested<<" "<<failed<<" "<<lower<<" "
                                  <<gain<<" "<<changed<<" "<<cpu()<<endl;
        }
    }
    cout<<"end "<<tested<<" "<<failed<<" "<<lower<<" "<<gain<<" "<<changed
        <<" "<<matched<<" "<<exact_calls<<" "<<setprecision(12)<<cpu()<<endl;
    trace.finish();
    log.close();
    return !log||failed||tested==0 ? 2 : 0;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
