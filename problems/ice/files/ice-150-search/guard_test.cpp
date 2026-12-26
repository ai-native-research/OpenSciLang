// Nonfinite inputs are parsed at run time. dainuofei, CC BY 4.0.
#define ICE150_TORQUE_TEST
#include "clamp.cpp"

template<class F> void rejected(F test){
    try { test(); }
    catch(const NumericError&){ return; }
    throw runtime_error("numeric guard did not trip");
}
int main(int argc,char** argv) try {
    if(argc!=6||!choose("tip4p"))return 1;
    auto m=read_start(argv[1]);
    if(m.size()!=150||maxabs({1,-3,2})!=3)return 1;
    Vec g;
    double e=exactFG(m,g);
    if(maxabs(g)>5e-6||!isfinite(e))return 1;
    for(int j=3;j<argc;j++){
        double z=stod(argv[j]);
        rejected([&]{maxabs({1,z,2});});
        rejected([&]{xyz(argv[2],m,"tip4p","invalid",z);});
        for(int k=0;k<6;k++){
            Vec probe(6);probe[k]=z;
            rejected([&]{torque(probe);});
        }
        Field field(m.size());
        field.build(m,0);
        rejected([&]{field.value(m,g,z);});
        for(int k=0;k<3;k++){
            auto bad=m;
            V* sites[]={&bad[0].o,&bad[0].z,&bad[0].x};
            sites[k]->x=z;
            rejected([&]{exactFG(bad,g);});
            rejected([&]{xyz(argv[2],bad,"tip4p","invalid",e);});
        }
        cout<<argv[j]<<" rejected in maxabs, energy output, six torque inputs, "
              "gradient, state and coordinate output"<<endl;
    }
    auto overlap=m;
    overlap[1]=overlap[0];
    rejected([&]{exactFG(overlap,g);});
    cout<<"collision rejected"<<endl;
    return 0;
} catch(const exception& e){
    cerr<<e.what()<<endl;
    return 2;
}
