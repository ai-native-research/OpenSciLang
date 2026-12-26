// dainuofei, CC BY 4.0.
// Trial geometries and orientations only. No validation energy is computed here.
#include "field.h"

// When an oxygen is removed, use its index as a temporary vacancy. A donor
// direction has one best-aligned acceptor or is dangling. Also store incoming edges.
struct Net {
    const Cluster& m;
    int n;
    vector<array<int,2>> gives;
    vector<vector<int>> takes;
    Net(const Cluster& a,int omit=-1):m(a),n(a.size()),gives(n,{-1,-1}),takes(n){
        for(int i=0;i<n;i++)if(i!=omit){
            V u[2]={unit(hydrogen(a[i],0)-a[i].o),unit(hydrogen(a[i],1)-a[i].o)};
            double c[2]={.8,.8};
            for(int j=0;j<n;j++)if(i!=j&&j!=omit){
                V d=a[j].o-a[i].o;
                if(sq(d)>3.35*3.35)continue;
                d=unit(d);
                for(int h=0;h<2;h++)if(dot(d,u[h])>c[h]){
                    c[h]=dot(d,u[h]);
                    gives[i][h]=j;
                }
            }
            for(int j:gives[i])if(j>=0)takes[j].push_back(i);
        }
    }
    V way(int i,int other) const { return unit(m[other].o-m[i].o); }
    V open(int i) const {
        vector<V> d;
        for(int j:takes[i])d.push_back(way(i,j));
        for(int l=0;l<2;l++)if(gives[i][l]>=0)d.push_back(way(i,gives[i][l]));
        V s{};
        for(V v:d)s=s+v;
        if(d.size()>=3)return unit(s*-1.);
        if(d.size()==2)return unit(unit(s)*-1.+unit(cross(d[0],d[1]))*(below(2)?1.45:-1.45));
        return unit(cross(s,direction())-s*.3);
    }
    Mol place(int i,int h,V v) const {
        V w=gives[i][1-h]<0?unit(hydrogen(m[i],1-h)-m[i].o):way(i,gives[i][1-h]);
        return aimed(m[i].o,v,w);
    }
    bool reverse(Cluster& p) const {
        // Reverse an open directed path or a cycle. The extra proton moves
        // from one dangling site to another. Preserve off-path donors.
        for(int t=0;t<80;t++){
            int i=below(n);
            bool cycle=below(3)==0;
            if(!cycle && (takes[i].size()>=2 || gives[i][0]<0 || gives[i][1]<0))continue;
            vector<int> path,h;
            int start=-1;
            while(path.size()<=16){
                path.push_back(i);
                int w=below(2);
                h.push_back(w);
                int j=gives[i][w];
                if(j<0)break;
                auto it=find(path.begin(),path.end(),j);
                if(it!=path.end()){ start=int(it-path.begin());break; }
                i=j;
            }
            if(path.size()>16 || path.size()<2 || (start<0 && cycle)) continue;
            if(start==-1 && gives[path.back()][h.back()]>=0) continue;
            if(start>=0 && int(path.size())-start<3)continue;
            for(int l=max(0,start);l<int(path.size());l++){
                int u=path[l];
                V v=(l==start?way(u,path.back()):l==0?open(u):way(u,path[l-1]));
                p[u]=place(u,h[l],v);
            }
            return true;
        }
        return false;
    }
    // Exchange one target of each donor (oriented edge switch).
    void switch2(Cluster& p) const {
        for(int t=0;t<50;t++){
            int i=below(n),h=below(2),j=gives[i][h];
            if(j<0)continue;
            int a=gives[i][1-h],b=below(2),k=gives[j][b];
            if(a<0||k<0||a==k||i==k||sq(m[i].o-m[k].o)>24||sq(m[j].o-m[a].o)>24)continue;
            V u=m[k].o-m[i].o,v=m[a].o-m[j].o;
            p[i]=place(i,1-h,unit(u));
            p[j]=place(j,b,unit(v));
            p[i].o=p[i].o+unit(u)*.57;
            p[j].o=p[j].o+unit(v)*.57;
            return;
        }
        reverse(p);
    }
};

int weak(const Cluster& m, double temp) {
    // Fluctuate the ranking of molecule interaction energies.
    Sites s(m);
    double high=-1e40; int best=0;
    for(int i=0;i<int(m.size());i++){
        double e=s.one(i,m[i])-temp*log(-log(max(1e-16,uniform())));
        check_number(e,"nonfinite surface score");
        if(e>high){high=e;best=i;}
    }
    return best;
}
// A prospective attachment uses an unoccupied tetrahedral direction at
// a surface molecule. Include free OH and free acceptor directions.
struct End { int i,h; V dir; };
bool bridge(Cluster& m,int b) {
    Net n(m,b);
    vector<End> ends;
    for(int i=0;i<n.n;i++) if(i!=b){
        for(int h=0;h<=1;h++) if(n.gives[i][h]<0)
            ends.push_back({i,h,unit(hydrogen(m[i],h)-m[i].o)});
        if(n.takes[i].size()<2){
            V s{};
            for(int j:n.takes[i])s=s+n.way(i,j);
            for(int j:n.gives[i])if(j>=0)s=s+n.way(i,j);
            if(n.takes[i].size()+(n.gives[i][0]>=0)+(n.gives[i][1]>=0)>=3)
                ends.push_back({i,-1,unit(s*-1.)});
            else for(int sign:{-1,1})
                ends.push_back({i,-1,unit(m[i].z*-.59+cross(m[i].z,m[i].x)*(.81*sign))});
        }
    }
    double best=-1e80;
    V pos,ri,rj;
    int bi=-1,bj=-1;
    double noise=uniform()<.6?.13:.38;
    for(int i=0;i<(int)ends.size();i++)for(int j=0;j<i;j++){
        const auto& a=ends[i];const auto& z=ends[j];
        if(a.i==z.i)continue;
        V A=m[a.i].o,B=m[z.i].o,d=B-A;
        double u=sq(d);
        if(u<8 || u>32)continue;
        V v=a.dir+z.dir; v=unit(v-d*(dot(v,d)/u));
        V c=(A+B)*.5+v*sqrt(max(1.,7.7-u*.25));
        if(sq(c-m[b].o)<1.)continue;
        V x=unit(c-A),y=unit(c-B);
        double oa=dot(x,a.dir),ob=dot(y,z.dir);
        if(min(oa,ob)<.25)continue;
        double score=oa+ob-abs(dot(x,y)+.30)*.45;
        bool good=true;
        for(int k=0;k<n.n;k++) if(k!=b&&k!=z.i&&k!=a.i){
            double f=sq(c-m[k].o);
            if(f<4.3){good=false;break;}
            if(f<6.6)score-=.3*(6.6-f);
            else if(f<10)score+=.08;
        }
        if(!good)continue;
        score-=noise*log(-log(max(1e-16,uniform())));
        check_number(score,"nonfinite bridge score");
        if(score>best){best=score; pos=c;ri=x;rj=y;bi=i;bj=j;}
    }
    if(bi<0)return false;
    const End& a=ends[bi];const End& z=ends[bj];
    V u=ri*-1.,v=rj*-1.;
    if(a.h>=0)m[a.i]=n.place(a.i,a.h,ri);
    if(z.h>=0)m[z.i]=n.place(z.i,z.h,rj);
    if(a.h<0&&z.h<0)m[b]=aimed(pos,u,v);
    else if(a.h>=0&&z.h>=0){
        V f=unit((u+v)*-1.),g=unit(cross(u,v));
        m[b]={pos,f,g};
    }else{
        V h=a.h<0?u:v;
        V other=unit(unit(u+v)*-1.+unit(cross(u,v))*(below(2)?1.4:-1.4));
        m[b]=aimed(pos,h,other);
    }
    return true;
}
void surface(Cluster& m,bool graft){
    double temp=uniform()<.55?4:12;
    int k=1;
    while(k<5&&uniform()<.40)k++;
    while(k--){
        check_state(m);
        int b=weak(m,temp);
        if(!graft || !bridge(m,b)){
            m.erase(m.begin()+b);
            insert(m,4.);
            Mol add=m.back();m.pop_back();
            m.insert(m.begin()+b,add);
        }
    }
}
void pulse(Cluster& m){
    V c=m[below(int(m.size()))].o;
    double radius=3.1+uniform()*2.1;
    for(auto& a:m)if(sq(a.o-c)<radius*radius){
        a.o=a.o+direction()*(uniform()*1.4);
        V r=direction()*(uniform()*2.5);
        a.z=turned(a.z,r); a.x=turned(a.x,r);
    }
}
void separate(Cluster& m){
    for(int iter=0;iter<8;iter++){
        bool ok=true;
        for(int i=1;i<(int)m.size();i++)for(int j=0;j<i;j++){
            V d=m[i].o-m[j].o;
            if(sq(d)<2.35*2.35){
                V u=unit(d)*((2.38-len(d))*.5);
                m[i].o=m[i].o+u;m[j].o=m[j].o-u;ok=false;
            }
        }
        if(ok)break;
    }
}
