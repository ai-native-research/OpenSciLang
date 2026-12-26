// dainuofei, CC BY 4.0. Optional rescoring, after the original optimizer.
// With --audit read requested codes from stdin. Empty input means all moves.
// Only a nonempty list requests individual XYZ files.
int full_neighbour_core(const Cluster& m){
    const int n=m.size();
    vector<vector<int>> neighbours(n);
    vector<vector<V>> rays(n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
        V d=m[j].o-m[i].o;
        if(sq(d)<3.5*3.5){
            neighbours[i].push_back(j);
            rays[i].push_back(unit(d));
        }
    }
    auto kernel=[&](int i,int j){
        double sum=0;
        for(V a:rays[i])for(V b:rays[j]){
            double x=dot(a,b);
            sum+=x*(5*x*x-3)/2;
        }
        return sum;
    };
    vector<double> norm(n);
    vector<bool> active(n);
    for(int i=0;i<n;i++)norm[i]=kernel(i,i);
    for(int i=0;i<n;i++)if(neighbours[i].size()==4){
        int staggered=0,eclipsed=0;
        for(int j:neighbours[i]){
            double prod=norm[i]*norm[j];
            if(!(prod>1e-12))throw NumericError("degenerate orientation correlation");
            double c=kernel(i,j)/sqrt(prod);
            check_number(c,"invalid orientation correlation");
            staggered+=c<=-.8;
            eclipsed+=c>=-.35 && c<=.25;
        }
        active[i]=staggered==4 || (staggered==3 && eclipsed==1);
    }
    int best=0;
    for(int i=0;i<n;i++)if(active[i]){
        vector<int> group{i};
        active[i]=false;
        for(size_t k=0;k<group.size();k++)for(int j:neighbours[group[k]])if(active[j]){
            active[j]=false;
            group.push_back(j);
        }
        best=max(best,int(group.size()));
    }
    return best;
}

struct Audit {
    bool enabled;
    string prefix,model;
    ofstream out;
    set<string> targets,done;
    Audit(bool flag,string p,string m):enabled(flag),prefix(p),model(m){
        if(!enabled)return;
        string code;
        while(cin>>code)if(!targets.insert(code).second)throw runtime_error("repeat request");
        if(!cin.eof())throw runtime_error("audit input");
        out.open(p+"-trace.csv");
        if(!out)throw runtime_error("cannot open trace");
        out<<"move,core,all4,E,stock,grad,grad_diff\n"<<setprecision(17);
    }
    bool want(const string& code) const {
        return targets.empty()||targets.count(code);
    }
    void record(const string& code,const Cluster& m,double e,const Vec& g,int c){
        if(!enabled)return;
        if(!done.insert(code).second)throw runtime_error("repeat move");
        Vec h;
        double stock=gradient(m,h);
        check_number(stock,"stock energy");
        if(g.size()!=h.size()||maxabs(h)>5e-5||abs(stock-e)>1e-7)
            throw NumericError("stock gradient or energy");
        double diff=0;
        for(size_t i=0;i<g.size();i++)diff=max(diff,abs(h[i]-g[i]));
        if(diff>1e-8)throw NumericError("gradient discrepancy");
        out<<code<<','<<c<<','<<full_neighbour_core(m)<<','<<e<<','<<stock<<','
           <<maxabs(g)<<','<<diff<<'\n';
        if(!targets.empty())xyz(prefix+"-"+code+".xyz",m,model,"move="+code,e);
    }
    void finish(){
        if(!enabled)return;
        out.close();
        if(!out||(!targets.empty()&&targets!=done))throw runtime_error("incomplete audit");
    }
};
