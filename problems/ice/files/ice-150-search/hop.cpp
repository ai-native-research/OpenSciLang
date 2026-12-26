// dainuofei, CC BY 4.0. Single-process paired structure search.
#include "moves.h"
int main(int argc,char** argv) try {
    if(argc!=8){
        cerr<<"Usage: hop model start.xyz out.xyz min_or_negative_max_core seed attempts temperature\n";
        return 1;
    }
    string model=argv[1],out=argv[3];
    if(!choose(model))return 1;
    Cluster m=read_start(argv[2]); int n=m.size();
    Min opt(n); Vec g;
    int rule=stoi(argv[4]),seed=stoi(argv[5]),attempts=stoi(argv[6]);
    auto valid=[&](const Cluster& v){
        int c=core(v);
        return rule>0 ? c>=rule : c<=-rule;
    };
    double heat=stod(argv[7]);
    check_number(heat,"invalid temperature");
    if(heat<=0||attempts<1||rule < -n||rule>n||n<5)return 1;
    rng.seed(seed);
    cout<<fixed<<setprecision(9);
    opt.solve(m,1800,4e-6);
    double e=exactFG(m,g);
    if(!valid(m)||maxabs(g)>5e-5||!connected(m)){ cerr<<"invalid start class, gradient or geometry\n";return 1;}
    double low=e;
    Cluster best=m;
    auto show=[&](int t,int op){
        cout<<"best "<<t<<" "<<op<<" "<<low<<" "<<core(best)<<" "<<maxabs(g)<<" "<<cpu()<<endl;
        xyz(out,best,model,"seed="+to_string(seed)+" proposal="+to_string(t),low);
    };
    show(0,-1);
    int tried[6]={},npass[6]={},acc[6]={},imp[6]={},bad=0,nreset=0;
    int last=0,wrong_class=0,bad_gradient=0,bad_geometry=0;
    for(int t=1;t<=attempts;t++){
        if(t-last>1800){
            m=best;e=low;last=t;nreset++;
        }
        try {
            Cluster p=m;
            double r=uniform();
            int op=(r<.25?0:r<.35?1:r<.55?2:r<.72?3:r<.86?4:5);
            tried[op]++;
            if(op==0){
                Net net(p);
                if(!net.reverse(p))continue;
                if(uniform()<.23)Net(p).reverse(p);
            }
            if(op==1)Net(p).switch2(p);
            if(op==2||op==3)surface(p,op==2);
            if(op==4)pulse(p);
            bool anneal=(op==5 || ((op==2||op==3||op==4)&&uniform()<.42));
            if(op>=1&&op<=4){
                separate(p);
                if(anneal)opt.solve(p,36,.38,5.0,18);
            }
            check_state(p);
            if(anneal){
                double hot[4]={1.6,3.,5.,10.};
                p=Network(p).anneal(n*(below(3)==0?14:5),hot[below(4)],.7);
            }
            double beta=heat*(t%1800<400?1.24:t%1800<1300?1.:.68);
            double limit=e-beta*log(max(1e-16,uniform()));
            check_number(limit,"nonfinite acceptance cutoff");
            double f=opt.solve(p,54,.16,5.1,18);
            if(!(f<limit+3.0))continue;
            npass[op]++;
            f=opt.solve(p,100,.044,6.1,25);
            if(!(f<limit+.2))continue;
            f=exactFG(p,g);
            if(!(f<=limit) || abs(f-e)<.0005)continue;
            if(!valid(p)){wrong_class++;bad++;continue;}
            if(f<low+.01){
                f=opt.solve(p,1800,5e-6);
                f=exactFG(p,g);
                if(!valid(p)){wrong_class++;bad++;continue;}
                if(maxabs(g)>.00005){bad_gradient++;bad++;continue;}
                if(!connected(p)){bad_geometry++;bad++;continue;}
                if(f<low-1e-5){
                    low=f;best=p;imp[op]++;last=t;show(t,op);
                }
            }
            m.swap(p);e=f;acc[op]++;
        } catch(const NumericError& err){
            cerr<<"proposal "<<t<<" failed, stopping run: "<<err.what()<<endl;
            return 2;
        }
    }
    for(int j=0;j<6;j++)cout<<"move "<<j<<" "<<tried[j]<<" "<<npass[j]<<" "<<acc[j]<<" "<<imp[j]<<"\n";
    cout<<"reject class "<<wrong_class<<" gradient "<<bad_gradient<<" geometry "<<bad_geometry<<"\n";
    cout<<"end "<<attempts<<" "<<bad<<" "<<nreset<<" "<<exact_calls<<" "<<near_calls<<" "<<cpu()<<endl;
    return 0;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
