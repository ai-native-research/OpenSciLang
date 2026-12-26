// Carve independent 150-molecule starts out of larger published clusters.
// dainuofei. CC BY 4.0.
#include "moves.h"
int main(int argc,char** argv) try {
    if(argc!=7 || !choose(argv[1]))return 1;
    Cluster init=read_start(argv[2]);
    string dest=argv[3];
    int bound=stoi(argv[4]),seed=stoi(argv[5]),tries=stoi(argv[6]);
    if(init.size()!=175||tries<1||bound < -150||bound>150)return 1;
    rng.seed(seed);
    int good=0,count=0,wrong_class=0,bad_gradient=0,bad_geometry=0;
    double best=1e30;
    for(int trial=1;trial<=tries;trial++){
        try {
            Cluster m=init;
            // A random cap bias. Penalize the deletion of members of the
            // current ice component only in a positive-core run.
            V axis=direction();
            double fac=(trial%4==0?0:trial%4==1?.6:trial%4==2?1.6:3.);
            double temp=1.5+6*uniform();
            int batch=(trial%3==0?1:trial%3==1?5:25);
            while(m.size()>150){
                vector<char> protectedCore;
                core(m,&protectedCore);
                for(int a=0;a<batch;a++){
                    Sites nodes(m);
                    int k=-1;
                    double top=-1e40;
                    for(int i=0;i<int(m.size());i++){
                        double e=nodes.one(i,m[i])+fac*dot(axis,m[i].o)
                              -temp*log(-log(max(1e-16,uniform())));
                        if(bound>0&&protectedCore[i]) e-=70;
                        check_number(e,"nonfinite deletion score");
                        if(e>top){top=e;k=i;}
                    }
                    if(k<0)throw NumericError("no removal candidate");
                    m.erase(m.begin()+k);
                    protectedCore.erase(protectedCore.begin()+k);
                }
                Min opt(m.size());
                opt.solve(m,40,.3,5.2,20);
                if(batch>1||m.size()%5==0){
                    m=Network(m).anneal(int(m.size())*10,6.,1.);
                    opt.solve(m,70,.2,5.6,18);
                }
            }
            Min opt(m.size());
            double e=opt.solve(m,260,.06,6.,20);
            auto valid=[&](){int c=core(m);return bound>0?c>=bound:c<=-bound;};
            if(!valid() || e>best+8)continue;
            opt.solve(m,2300,4e-6);Vec g;
            e=exactFG(m,g);
            count++;
            if(!valid()){wrong_class++;continue;}
            if(maxabs(g)>5e-5){bad_gradient++;continue;}
            if(!connected(m)){bad_geometry++;continue;}
            good++;
            if(e<best-1e-5){
                best=e;
                cout<<"best "<<trial<<" -1 "<<setprecision(14)<<e<<" "<<core(m)<<" "<<maxabs(g)<<" "<<cpu()<<endl;
                xyz(dest,m,argv[1],"seed="+to_string(seed)+" cut="+to_string(trial),e);
            }
        } catch(const NumericError& err){
            cerr<<"cut "<<trial<<" failed, stopping run: "<<err.what()<<endl;
            return 2;
        }
    }
    cout<<"reject screened_out "<<tries-count<<" class "<<wrong_class
        <<" gradient "<<bad_gradient<<" geometry "<<bad_geometry<<"\n";
    cout<<"end "<<tries<<" "<<count<<" "<<good<<" "<<exact_calls<<" "<<near_calls<<" "<<cpu()<<endl;
    return good?0:2;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
