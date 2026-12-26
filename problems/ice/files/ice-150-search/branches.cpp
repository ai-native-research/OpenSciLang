// dainuofei, CC BY 4.0. Deterministic extension of Ephemeral6's hflip.py
// (20261226-174410-ephemeral6-4ec5, CC BY 4.0). See branches.md.
// branches model input.xyz --list | prefix  (optional move codes on stdin)
#define ICE_PATH_RING
#include "sweep.cpp"

using Assignment = vector<array<int,2>>;
const V fallback{0.3,0.5,0.8};
V normalised(V a){
    check_number(len(a),"nonfinite aim");
    if(len(a)<=1e-12)throw NumericError("degenerate aim");
    return unit(a);
}
Mol rebuild(const Cluster& m,int i,const array<int,2>& dest,int released,V free){
    V d[2];
    for(int k=0;k<2;k++){
        int j=dest[k];
        d[k]=j>=0?normalised(m[j].o-m[i].o):
            (k==released?free:normalised(hydrogen(m[i],k)-m[i].o));
    }
    V z=d[0]+d[1], x=d[0]-d[1];
    if(len(z)<0.2)z=z+cross(d[0],fallback);
    z=normalised(z);
    x=x-z*dot(x,z);
    if(len(x)<1e-6)x=cross(z,fallback);
    return {m[i].o,z,normalised(x)};
}

// All simple directed paths of 1..8 bonds ending in a free H (choose its
// index explicitly), and simple directed rings through 13, up to rotation.
void visit_moves(const Graph& g,const function<void(const vector<int>&,int)>& emit){
    for(int root=0;root<int(g.to.size());root++){
        vector<int> p{root};
        function<void(bool)> go=[&](bool ring){
            int i=p.back(),n=int(p.size());
            if(!ring && n>1)for(int h=0;h<2;h++)if(g.to[i][h]<0)emit(p,h);
            for(int j:g.to[i]){
                if(j<0)continue;
                if(ring && j==root && n>=3)emit(p,-1);
                if(ring?(j<root || n>=13):(n>8))continue;
                if(find(p.begin(),p.end(),j)!=p.end())continue;
                p.push_back(j);go(ring);p.pop_back();
            }
        };
        go(false);go(true);
    }
}

void reverse_bonds(Cluster& trial,Assignment& to,const vector<int>& p,int hk){
    const int n=int(p.size()),root=p[0];
    int released=-1;
    for(int t=0;t<n;t++){
        int i=p[t],j=p[(t+1)%n];
        int h=hk>=0 && t==n-1 ? hk : int(to[i][0]!=j);
        if(to[i][h]!=(hk>=0 && t==n-1?-1:j))throw runtime_error("missing donor");
        if(!t && hk>=0)released=h;
        to[i][h]=!t && hk>=0?-1:p[(t+n-1)%n];
    }
    V free{};
    if(released>=0){
        auto add=[&](int j){free=free-normalised(trial[j].o-trial[root].o);};
        for(int j:to[root])if(j>=0)add(j);
        for(int j=0;j<int(to.size());j++)if(to[j][0]==root || to[j][1]==root)add(j);
        free=normalised(len(free)<1e-6?fallback:free);
    }
    // These reversals on unique pairs preserve the undirected graph.
    for(int i:p)trial[i]=rebuild(trial,i,to[i],i==root?released:-1,free);
}

// hflip.assign chooses the closest O if several acceptors qualify.
// Graph(false) stores the last in that case. Recheck precisely those sites.
bool assigned(const Cluster& m,const Graph& after,const Assignment& to){
    for(int i=0;i<int(m.size());i++){
        array<int,2> a=after.to[i];
        if(after.out[i]>int(a[0]>=0)+int(a[1]>=0)){
            for(int h=0;h<2;h++){
                V x=hydrogen(m[i],h);
                double best=3.5*3.5;
                a[h]=-1;
                for(int j=0;j<int(m.size());j++){
                    double r=sq(m[j].o-m[i].o);
                    if(i!=j && r<best && dot(unit(m[i].o-x),unit(m[j].o-x))<-cos(PI/6)){
                        best=r;a[h]=j;
                    }
                }
            }
        }
        if(a!=to[i])return false;
    }
    return true;
}

int main(int argc,char** argv) try{
    if(argc!=4 || !choose(argv[1]))return 1;
    string prefix=argv[3];
    bool listing=prefix=="--list";
    Cluster m=read_start(argv[2]);
    Vec grad;
    double base=exactFG(m,grad);
    if(m.size()!=150 || !connected(m) || maxabs(grad)>5e-5)throw NumericError("bad source");
    Graph graph(m,true);
    Min solver(m.size());
    Audit audit(!listing,prefix,argv[1]);
    ofstream log;
    if(!listing){
        log.open(prefix+".csv");
        if(!log)throw runtime_error("cannot create results");
        log<<"move,graph_match,assignment_match\n";
    }
    cout<<setprecision(17);
    if(!listing)cout<<"base "<<base<<" "<<maxabs(grad)<<endl;
    int n=0,lower=0,failed=0;
    visit_moves(graph,[&](const vector<int>& p,int hk){
        string code=label(p,hk<0)+(hk<0?"":"."+to_string(hk));
        if(!audit.want(code))return;
        ++n;
        Assignment to=graph.to;
        Cluster trial=m;
        reverse_bonds(trial,to,p,hk);
        if(listing){
            cout<<code;
            for(int i:p)for(int k=0;k<2;k++){
                V a=hydrogen(trial[i],k);
                cout<<' '<<a.x<<' '<<a.y<<' '<<a.z;
            }
            cout<<'\n';
            return;
        }
        double e;
        try{
            solver.solve(trial,2200,4e-6);
            e=exactFG(trial,grad);
            if(maxabs(grad)>5e-5 || !connected(trial))throw NumericError("gradient or geometry");
        }catch(const NumericError& ex){
            cerr<<code<<" failed: "<<ex.what()<<endl;
            ++failed;
            log<<code<<",-1,-1\n";
            return;
        }
        Graph after(trial,false);
        Edges wanted;
        for(int i=0;i<int(to.size());i++)for(int j:to[i])if(j>=0)wanted.emplace(i,j);
        audit.record(code,trial,e,grad,core(trial));
        log<<code<<','<<(wanted==after.edges)<<','<<assigned(trial,after,to)<<'\n';
        if(e<base-1e-5){
            ++lower;
            cout<<"lower "<<code<<" "<<e<<endl;
        }
        if(n%500==0)cout<<"progress "<<n<<" "<<lower<<" "<<cpu()<<endl;
    });
    if(listing)return !cout;
    log.close();
    cout<<"end "<<n<<" "<<failed<<" "<<lower<<" "<<exact_calls<<" "<<cpu()<<endl;
    audit.finish();
    return !log||failed?2:0;
}catch(const exception& ex){
    cerr<<"failed: "<<ex.what()<<endl;
    return 2;
}
