// Deterministic one-move challenges, dainuofei, CC BY 4.0.
// sweep model initial.xyz prefix max_edges [total_edges [save_move]]
#include "field.h"
#include <set>
#include <functional>
#include <sstream>

using Edges = set<pair<int,int>>;
struct Graph {
    vector<array<int,2>> to;
    vector<int> in, out;
    Edges edges;
    explicit Graph(const Cluster& m, bool unique):to(m.size(),{-1,-1}),in(m.size()),out(m.size()){
        // Same donor rule as water.bonds. Refuse ambiguous starts instead
        // of arbitrarily choosing among multiple acceptors.
        for(int i=0;i<int(m.size());i++)for(int h=0;h<2;h++){
            V x=hydrogen(m[i],h);
            for(int j=0;j<int(m.size());j++){
                if(i==j || sq(m[i].o-m[j].o)>=3.5*3.5)continue;
                if(dot(unit(m[i].o-x),unit(m[j].o-x))>=-cos(PI/6))continue;
                if(unique && (to[i][h]>=0 || edges.count({i,j}) || edges.count({j,i})))
                    throw runtime_error("ambiguous hydrogen graph at source");
                to[i][h]=j; out[i]++; in[j]++;
                edges.emplace(i,j);
            }
        }
    }
    // A cycle is rooted at its smallest vertex. A path starts at 2-out/1-in
    // and ends at 1-out/2-in. Interior vertices are unrestricted.
    void enumerate(int bound,const function<void(const vector<int>&,bool)>& emit) const {
        for(int root=0;root<int(to.size());root++)for(bool loop:{false,true}){
            if(!loop && !(out[root]==2 && in[root]==1))continue;
            vector<int> p{root};
            function<void()> dfs = [&](){
                const int i=p.back(), l=int(p.size());
                if(!loop && l>=2 && out[i]==1 && in[i]==2)emit(p,false);
                if(l>bound) return;
                for(int j:to[i]){
                    if(j<0)continue;
                    if(loop && j==root && l>=3)emit(p,true);
                    if(loop && (j<root || l>=bound))continue;
                    if(find(p.begin(),p.end(),j)!=p.end())continue;
                    p.push_back(j);dfs();p.pop_back();
                }
            };
            dfs();
        }
    }
    Cluster flip(const Cluster& m,const vector<int>& p,bool loop) const {
        Cluster trial=m;
        for(int t=0;t<int(p.size());t++){
            int i=p[t];
            int j=(t+1<int(p.size())?p[t+1]:(loop?p.front():-1));
            int h=(to[i][0]==j?0:1);
            if(to[i][h]!=j)throw runtime_error("edge missing");
            V a{};
            if(t>0 || loop){
                int prev=(t?p[t-1]:p.back());
                a=unit(m[prev].o-m[i].o);
            }else{
                for(auto [s,d]:edges)if(i==s || i==d)a=a-unit(m[i==s?d:s].o-m[i].o);
                if(sq(a)<1e-20)throw runtime_error("degenerate open site");
                a=unit(a);
            }
            V b=unit(hydrogen(m[i],1-h)-m[i].o);
            if(min(sq(a+b),sq(a-b))<1e-20)throw runtime_error("collinear aims");
            trial[i]={m[i].o,unit(a+b),unit(a-b)};
        }
        return trial;
    }
};
string label(const vector<int>& p,bool loop){
    string name=loop?"C":"P";
    for(int i:p)name+="-"+to_string(i);
    return name;
}
using Group = vector<vector<int>>;

// With a positive total, combine two or more vertex-disjoint cycles.
// Lexicographic order of the integer vertex lists avoids double counts.
void enumerate_all(const Graph& graph,int bound,int total,
                   const function<void(const Group&,bool)>& emit) {
    Group cycles;
    graph.enumerate(bound,[&](const vector<int>& p,bool loop){
        if(total==0)emit(Group{p},loop);
        else if(loop)cycles.push_back(p);
    });
    if(total==0)return;
    sort(cycles.begin(),cycles.end());
    vector<bool> used(graph.to.size(),false);
    Group group;
    function<void(int,int)> visit=[&](int start,int budget){
        for(int j=start;j<int(cycles.size());j++){
            const auto& c=cycles[j];
            int left=budget-int(c.size());
            if(left<0 || any_of(c.begin(),c.end(),[&](int v){return used[v];}))continue;
            group.push_back(c);
            for(int v:c)used[v]=true;
            if(group.size()>=2)emit(group,true);
            if(left>=3)visit(j+1,left);
            for(int v:c)used[v]=false;
            group.pop_back();
        }
    };
    visit(0,total);
}

#include "trace.h"

#ifndef ICE_PATH_RING
int main(int argc, char** argv) try {
    bool audit=argc>1 && string(argv[argc-1])=="--audit";
    if(audit)--argc;
    if((argc<5 || argc>7)|| !choose(argv[1]))return 1;
    Cluster m=read_start(argv[2]);
    string model=argv[1],prefix=argv[3];
    int bound=stoi(argv[4]);
    int total=(argc>=6 ? stoi(argv[5]) : 0);
    string save=(argc==7 ? argv[6] : "");
    if(bound<1 || bound>14 || total<0 || total>14)return 1;
    Min solver(m.size()); Vec g;
    solver.solve(m,2000,1e-6);
    double ref=exactFG(m,g);
    if(maxabs(g)>5e-6||!connected(m))throw runtime_error("base convergence");
    Graph graph(m,true);
    double best[2]={1e50,1e50};
    string tag[2]={"-","-"};
    int count=0,nc=0,failed=0,lower=0,changed=0;
    Audit trace(audit,prefix,model);
    ofstream log(prefix+".csv");
    if(!log)throw runtime_error("cannot write trial log");
    log<<"move,core,lower,changed,graph_match\n";
    int base=core(m);
    enumerate_all(graph,bound,total,[&](const Group& group,bool loop){
        string code;
        for(const auto& p:group){
            if(!code.empty())code+="+";
            code+=label(p,loop);
        }
        if(!trace.want(code))return;
        count++; nc+=loop;
        Cluster trial=m;
        for(const auto& p:group){
            // No intermediate relaxation. Each vertex is touched at most once.
            trial=graph.flip(trial,p,loop);
        }
        double e;
        try {
            solver.solve(trial,2200,4e-6);
            e=exactFG(trial,g);
            if(maxabs(g)>5e-5||!connected(trial))throw NumericError("gradient or geometry");
        } catch(const NumericError& err){
            cerr<<code<<" failed: "<<err.what()<<endl;
            failed++;
            log<<code<<",-1,,,\n";
            return;
        }
        Graph after(trial,false);
        auto ideal=graph.edges;
        for(const auto& p:group)for(int a=0;a<int(p.size())-1+int(loop);a++){
            int i=p[a],j=p[(a+1)%p.size()];
            ideal.erase({i,j});
            ideal.emplace(j,i);
        }
        int c=core(trial), k=(c>=CORE);
        trace.record(code,trial,e,g,c);
        lower+=(e<ref-1e-5);
        changed+=(k!=(base>=CORE));
        log<<code<<","<<c<<","<<(e<ref-1e-5)<<","<<(k!=(base>=CORE))
           <<","<<(ideal==after.edges)<<"\n";
        if(code==save)
            xyz(prefix+"-both.xyz",trial,model,"move="+code,e);
        if(e<best[k]-1e-6){
            best[k]=e; tag[k]=code;
            xyz(prefix+(k?"-i.xyz":"-u.xyz"),trial,model,"move="+code,e);
        }
        if(count%100==0)cout<<"progress "<<count<<" "<<cpu()<<endl;
    });
    cout<<"end "<<count<<" "<<nc<<" "<<failed<<" "<<lower<<" "<<changed
        <<" "<<tag[0]<<" "<<tag[1]<<" "<<exact_calls<<" "<<cpu()<<endl;
    trace.finish();
    log.close();
    return !log||failed ? 2 : 0;
} catch(const exception& err){
    cerr<<"failed: "<<err.what()<<endl;
    return 2;
}
#endif
