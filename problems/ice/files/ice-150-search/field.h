// dainuofei, CC BY 4.0. Include the unmodified repository implementation
// for its input, model constants, geometric primitives and ice classifier.
// The renamed main is never reached. Unlike main itself the C++ compiler
// expects an explicit return from it.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "Finite-value checks require ordinary floating-point semantics"
#endif
#define main stock_main
#include "search.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#include <cstdint>
#include <iomanip>
#include <numeric>
#include <stdexcept>
using namespace std;
using State = array<V,4>;
using Vec = vector<double>;
// A nonfinite evaluation is never an acceptable step or a convergence test.
// The original fast build is kept separately for historical replay only.
struct NumericError : runtime_error { using runtime_error::runtime_error; };
void check_number(double x,const char* where){
    if(!isfinite(x))throw NumericError(where);
}
void check_point(V v){
    check_number(v.x,"nonfinite x");check_number(v.y,"nonfinite y");check_number(v.z,"nonfinite z");
}
void check_state(const Cluster& m){
    if(m.empty())throw NumericError("empty cluster");
    for(const auto& a:m){
        check_point(a.o);check_point(a.z);check_point(a.x);
        check_point(hydrogen(a,0));check_point(hydrogen(a,1));check_point(a.o+a.z*OM);
    }
}
Cluster read_start(const string& path){
    // Reject bad H coordinates before the stock unit()/aimed() fallbacks
    // can conceal them. Retain the original arithmetic for valid inputs.
    ifstream f(path);
    int count;
    string line;
    if(!(f>>count)||count<3||count%3)throw NumericError("invalid atom count");
    getline(f,line);getline(f,line);
    Cluster m;
    for(int i=0;i<count/3;i++){
        V a[3];
        for(int j=0;j<3;j++){
            auto& v=a[j];
            if(!(f>>line>>v.x>>v.y>>v.z)||line!=(j?"H":"O"))
                throw NumericError("invalid OHH record");
            check_point(v);
        }
        V u=a[1]-a[0],v=a[2]-a[0];
        check_number(len(u),"bad OH");check_number(len(v),"bad OH");
        if(min(len(u),len(v))<=1e-12||len(cross(unit(u),unit(v)))<=1e-10)
            throw NumericError("degenerate OHH");
        m.push_back(aimed(a[0],unit(u),unit(v)));
    }
    if(f>>line)throw NumericError("expected one XYZ frame");
    check_state(m);
    return m;
}
double sq(V x){ return dot(x,x); }
State sites(const Mol& a) {
    return {a.o,hydrogen(a,0),hydrogen(a,1),a.o+a.z*OM};
}
// Derivatives are with respect to positions, not forces.
inline double pair4(const State& a, const State& b, State& da, State& db) {
    V r=a[0]-b[0];
    double u=1/sq(r), h=u*u*u, e=h*(LJA*h-LJC);
    V w=r*(u*h*(6*LJC-12*LJA*h));
    da[0]=da[0]+w;
    db[0]=db[0]-w;
    const double k=COULOMB*Q*Q;
    for(int i=1;i<=3;i++) for(int j=1;j<=3;j++){
        V d=a[i]-b[j];
        double z=1/sqrt(sq(d));
        double t=k*(i==3?-2:1)*(j==3?-2:1)*z;
        V g=d*(t*z*z);
        da[i]=da[i]-g;
        db[j]=db[j]+g;
        e+=t;
    }
    return e;
}

long long exact_calls=0, near_calls=0;
const double SCALE=1.35; // a unit increment turns by SCALE radians
double maxabs(const Vec& x){
    double a=0;
    for(double b:x){
        check_number(b,"nonfinite vector component");
        a=max(a,abs(b));
    }
    return a;
}
double inner(const Vec& x,const Vec& y){
    return inner_product(x.begin(),x.end(),y.begin(),0.);
}

// With a positive cutoff only, first-order expansion of the distant site
// energies around ref. No pair list changes during an individual line search.
struct Field {
    int n;
    vector<State> p,ref,grad,far;
    vector<pair<int,int>> pairs;
    double offset;
    bool exact;
    explicit Field(int size):n(size),p(n),ref(n),grad(n),far(n){}
    void build(const Cluster& m,double radius){
        check_state(m);
        exact=(radius==0);
        if(exact) return;
        exact_calls++;
        offset=0;
        for(int i=0;i<n;i++) ref[i]=sites(m[i]);
        fill(far.begin(),far.end(),State{});
        pairs.clear();
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            if(sq(m[i].o-m[j].o)<radius*radius) pairs.emplace_back(i,j);
            else offset+=pair4(ref[i],ref[j],far[i],far[j]);
        }
    }
    double value(const Cluster& m,Vec& g, double scale=SCALE) {
        if(m.size()!=size_t(n))throw NumericError("wrong molecule count");
        check_state(m);
        double e=0;
        for(int i=0;i<n;i++) p[i]=sites(m[i]);
        if(exact){
            exact_calls++;
            fill(grad.begin(),grad.end(),State{});
            for(int i=1;i<n;i++)for(int j=0;j<i;j++)
                e+=pair4(p[i],p[j],grad[i],grad[j]);
        }else{
            near_calls++;
            e=offset;
            grad=far;
            for(int i=0;i<n;i++) for(int a=0;a<4;a++)
                e+=dot(p[i][a]-ref[i][a],far[i][a]);
            for(auto [i,j]:pairs) e+=pair4(p[i],p[j],grad[i],grad[j]);
        }
        check_number(e,"nonfinite energy");
        g.resize(6*n);
        for(int i=0;i<n;i++){
            V t=grad[i][0],r{};
            for(int a=1;a<=3;a++){
                t=t+grad[i][a];
                r=r+cross(p[i][a]-p[i][0],grad[i][a]);
            }
            double *q=&g[6*i];
            q[0]=t.x; q[1]=t.y; q[2]=t.z;
            q[3]=r.x*scale; q[4]=r.y*scale; q[5]=r.z*scale;
        }
        for(double value:g)check_number(value,"nonfinite translation or rotation derivative");
        return e;
    }
};
double exactFG(const Cluster& m, Vec& g){
    Field f(int(m.size()));
    f.build(m,0);
    return f.value(m,g,1.);
}
Mol step6(const Mol& m, const double* u,double a) {
    V w=V{u[3],u[4],u[5]}*(a*SCALE);
    // Cayley rotation with rotation vector w to first order.
    auto turn=[&](V v){ return v+cross(w,v+cross(w,v)*0.5)*(1/(1+sq(w)*0.25)); };
    V z=unit(turn(m.z)), x=turn(m.x);
    return {m.o+V{u[0],u[1],u[2]}*a,z,unit(x-z*dot(x,z))};
}
struct Min {
    int n;
    static constexpr int K=10;
    Vec g,d,gn,s[K],y[K];
    double rho[K],alpha[K];
    Field f;
    Cluster next;
    explicit Min(int nat):n(6*nat),g(n),d(n),gn(n),f(nat),next(nat){
        for(int k=0;k<K;k++) s[k].resize(n),y[k].resize(n);
    }
    // Incremental quasi-Newton steps in the lab frame. Returns the energy
    // in the *last* field, which is approximate whenever radius > 0.
    double solve(Cluster& m,int steps,double tol,double radius=0,int refresh=25){
        double e=0;
        int used=0;
        for(int it=0;it<steps;it++){
            if(!it || (radius>0 && it%refresh==0)){
                f.build(m,radius);
                e=f.value(m,g);
            }
            if(maxabs(g)<tol)break;
            const int lo=max(0,used-K);
            for(int i=0;i<n;i++)d[i]=-g[i];
            for(int l=used-1;l>=lo;l--){
                int k=l%K;
                alpha[k]=rho[k]*inner(s[k],d);
                for(int i=0;i<n;i++) d[i]-=alpha[k]*y[k][i];
            }
            if(used){
                int k=(used-1)%K;
                double h=1/(rho[k]*inner(y[k],y[k]));
                for(double& a:d) a*=h;
            }
            for(int l=lo;l<used;l++){
                int k=l%K;
                double c=alpha[k]-rho[k]*inner(y[k],d);
                for(int i=0;i<n;i++)d[i]+=c*s[k][i];
            }
            double dg=inner(g,d);
            check_number(dg,"nonfinite directional derivative");
            if(!(dg<0)){ used=0; continue; }
            double a=min(1.,0.22/maxabs(d)),en=0;
            bool ok=false;
            for(int bt=0;bt<20;bt++){
                for(int i=0;i<n/6;i++) next[i]=step6(m[i],&d[6*i],a);
                en=f.value(next,gn);
                if(en<=e+1e-4*a*dg+2e-10){ok=true;break;}
                a*=0.45;
            }
            if(!ok){ if(!used)break; used=0; continue; }
            double sy=0;
            for(int i=0;i<n;i++)sy+=d[i]*a*(gn[i]-g[i]);
            check_number(sy,"nonfinite curvature");
            if(sy>1e-16){
                int k=used%K;
                for(int i=0;i<n;i++){
                    s[k][i]=d[i]*a;
                    y[k][i]=gn[i]-g[i];
                }
                rho[k]=1/sy;
                used++;
            }
            e=en;g.swap(gn);m.swap(next);
        }
        return e;
    }
};
double cpu(){return double(clock())/CLOCKS_PER_SEC;}
void xyz(const string& path, const Cluster& m,const string& model,const string& label,double e){
    check_state(m);
    check_number(e,"nonfinite XYZ energy");
    ofstream out(path);
    if(!out)throw runtime_error("cannot write "+path);
    out<<3*m.size()<<"\nmodel="<<model<<" n="<<m.size()<<" "<<label<<" E="<<fixed<<setprecision(10)<<e<<" kJ/mol\n";
    out<<fixed<<setprecision(12);
    for(const Mol& a:m){
        State r=sites(a);
        for(int i=0;i<3;i++)out<<(i?"H ":"O ")<<r[i].x<<' '<<r[i].y<<' '<<r[i].z<<'\n';
    }
    out.close();
    if(!out)throw runtime_error("incomplete XYZ "+path);
}

bool connected(const Cluster& m) {
    check_state(m);
    vector<int> todo{0};
    vector<int> seen(m.size());seen[0]=1;
    for(int i=1;i<int(m.size());i++)for(int j=0;j<i;j++)
        if(sq(m[i].o-m[j].o)<2.3*2.3)return false;
    for(size_t a=0;a<todo.size();a++)for(int j=0;j<int(m.size());j++)
        if(!seen[j] && sq(m[todo[a]].o-m[j].o)<16)seen[j]=1,todo.push_back(j);
    return todo.size()==m.size();
}
