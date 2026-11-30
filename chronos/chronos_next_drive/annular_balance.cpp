// Annular 2PM coefficient evolution, not a nonlinear spacetime or matter solver.
#define main nonlinear_annular_main
#include "annular_gh.cpp"
#undef main

namespace balance {
using Field=std::array<double,20>; // trace-reversed metric and momentum
using Pair=std::array<Seed,2>;     // (P, Px, Py, Pxx, Pxy, Pyy, rho/f, div(rho/f grad P)) per polarity
using Four=std::array<double,4>;
using Ten=std::array<double,10>;
struct Phase { Pulse w[2]; double F[2],J[2]; };
struct Drive { Ten S{}; Four B{},Bt{}; };
constexpr double eta[4]={-1.,1.,1.,1.};
constexpr int diagonal[4]={0,4,7,9};

Drive source(const Pair& pencil,const Phase& a){
    Drive out;
    if(pencil[0]==pencil[1]||(a.w[0].f==0.&&a.w[1].f==0.))return out;
    const auto& u=a.w[0];const auto& v=a.w[1];
    const double uv=u.f*v.f;
    for(int s=0;s<2;s++){
        const auto& p=pencil[s];
        const double sign=s?-1.:1., P=p[0],P2=P*P,r=p[6],div=p[7],g=p[1]*p[1]+p[2]*p[2];
        const double uu=16*pi*(-r*P*u.d*a.F[1]-.5*u.f*a.J[1]*div)-4*P2*u.dd*v.f;
        const double vv=16*pi*(-r*P*v.d*a.F[0]-.5*v.f*a.J[0]*div)-4*P2*v.dd*u.f;
        const double us=-6*P2*u.d*v.d+(2*g-32*pi*r*P)*uv;
        const double tr=-4*us+4*g*uv;
        out.S[0]+=sign*(uu+vv+2*us+.5*tr);
        out.S[3]+=sign*(vv-uu);
        out.S[4]+=sign*(4*p[1]*p[1]*uv-.5*tr);
        out.S[5]+=sign*4*p[1]*p[2]*uv;
        out.S[7]+=sign*(4*p[2]*p[2]*uv-.5*tr);
        out.S[9]+=sign*(uu+vv-2*us-.5*tr);
        for(int i=1;i<3;i++){
            const double su=p[i]*(-16*pi*r*u.f*a.F[1]-2*P*u.d*v.f);
            const double sv=p[i]*(-16*pi*r*v.f*a.F[0]-2*P*v.d*u.f);
            out.S[i]+=sign*(su+sv);
            out.S[comp[i][3]]+=sign*(sv-su);
            out.B[i]+=sign*4*P*p[i]*uv;
            out.Bt[i]+=sign*4*P*p[i]*(u.d*v.f+u.f*v.d);
        }
        out.B[0]-=sign*2*P2*(u.d*v.f+u.f*v.d);
        out.B[3]+=sign*2*P2*(u.d*v.f-u.f*v.d);
        out.Bt[0]-=sign*2*P2*(u.dd*v.f+2*u.d*v.d+u.f*v.dd);
        out.Bt[3]+=sign*2*P2*(u.dd*v.f-u.f*v.dd);
    }
    return out;
}

struct CellGrid {
    int n;double h,norm,nu;bool enforced,composed,staggered;
    Primitive prim;
    std::vector<Pair> seeds;
    std::vector<Phase> time_wave;
    std::vector<Field> state,stage,rhs,next;
    CellGrid(int n_,double h_,double f,double q,bool b,bool c,bool stagger=false):n(n_),h(h_),norm(f),nu(q),enforced(b),composed(c),staggered(stagger),
        prim(f),seeds(n*n*(stagger?4:1)),time_wave(n*(stagger?2:1)),state(n*n*n),stage(n*n*n),rhs(n*n*n),next(n*n*n){}
    static int mask(int l){
        constexpr int shift[4]={0,1,2,4};
        return shift[first[l%10]]^shift[second[l%10]];
    }
    Drive drive(int x,int y,int z,int m=0) const {
        if(!staggered)m=0;
        return source(seeds[((m&3)*n+y)*n+x],time_wave[(m>>2)*n+z]);
    }
    int idx(const int X[3]) const {return (X[2]*n+X[1])*n+X[0];}
    double val(const std::vector<Field>& A,const int X[3],int l,int a,int d,int b=-1,int e=0) const {
        int Y[3]={X[0],X[1],X[2]},s=1;
        Y[a]+=d;if(b>=0)Y[b]+=e;
        for(int i=0;i<3;i++){
            if(Y[i]<0){
                const int sign=Grid::sign(first[l%10],second[l%10],i+1);
                Y[i]=-Y[i]-(staggered&&sign<0);s*=sign;
            }
            if(Y[i]>=n)return 0.;
        }
        return s*A[idx(Y)][l];
    }
    double grad(const std::vector<Field>& A,const int X[3],int l,int a) const {
        if(staggered){
            const int k=(mask(l)&(1<<a))?-1:0;
            return (27*(val(A,X,l,a,k+1)-val(A,X,l,a,k))-val(A,X,l,a,k+2)+val(A,X,l,a,k-1))/(24*h);
        }
        return (8*(val(A,X,l,a,1)-val(A,X,l,a,-1))-val(A,X,l,a,2)+val(A,X,l,a,-2))/(12*h);
    }
    double lap(const std::vector<Field>& A,const int X[3],int l,int a) const {
        const double c=A[idx(X)][l],s1=val(A,X,l,a,1)+val(A,X,l,a,-1),s2=val(A,X,l,a,2)+val(A,X,l,a,-2);
        if(staggered)return (-1460*c+783*s1-54*s2+val(A,X,l,a,3)+val(A,X,l,a,-3))/(576*h*h);
        if(!composed)return (16*s1-s2-30*c)/(12*h*h);
        return (-130*c+16*s1+64*s2-16*(val(A,X,l,a,3)+val(A,X,l,a,-3))
                 +val(A,X,l,a,4)+val(A,X,l,a,-4))/(144*h*h);
    }
    double ko(const std::vector<Field>& A,const int X[3],int l) const {
        if(nu==0)return 0.;
        double s=0.;
        for(int a=0;a<3;a++)s+=val(A,X,l,a,2)+val(A,X,l,a,-2)-4*(val(A,X,l,a,1)+val(A,X,l,a,-1))+6*A[idx(X)][l];
        return -nu*s/h;
    }
    double div(const std::vector<Field>& A,const int X[3],int b) const {
        double s=0.;
        for(int i=0;i<3;i++)s+=grad(A,X,comp[i+1][b],i);
        return s;
    }
    void fill_rhs(std::vector<Field>& A,double t){
        for(int k=0;k<int(time_wave.size());k++){
            auto& p=time_wave[k];
            const double z=(k%n+.5*(k/n))*h;
            for(int j=0;j<2;j++){
                const double x=t+(j?1.:-1.)*z;
                p.w[j]=window(x,norm);p.F[j]=prim.integral(0,x);p.J[j]=prim.twice(x);
            }
        }
        planes(n-2,[&](int z){for(int y=0;y<n-2;y++)for(int x=0;x<n-2;x++){
            const int X[3]={x,y,z},k=idx(X);
            const auto d=drive(x,y,z);
            // Momentum projection only reads positions, so independent cells can update in parallel.
            if(enforced)for(int b=0;b<4;b++)A[k][10+b]=div(A,X,b)+
                (staggered&&b?drive(x,y,z,mask(b)).B[b]:d.B[b]);
            for(int l=0;l<10;l++){
                rhs[k][l]=A[k][10+l]+ko(A,X,l);
                if(enforced&&l<4)rhs[k][10+l]=0.;
            }
        }});
        planes(n-2,[&](int z){for(int y=0;y<n-2;y++)for(int x=0;x<n-2;x++){
            const int X[3]={x,y,z},k=idx(X);
            const auto d=drive(x,y,z);
            for(int l=enforced?4:0;l<10;l++){
                const int m=mask(l);
                double a=(staggered&&m?drive(x,y,z,m).S[l]:d.S[l])+ko(A,X,10+l);
                for(int j=0;j<3;j++)a+=lap(A,X,l,j);
                rhs[k][10+l]=a;
            }
        }});
    }
    double trace_invert(const Ten& x,int b) const {
        double tr=0.;
        for(int a=0;a<4;a++)tr+=eta[a]*x[diagonal[a]];
        return x[diagonal[b]]-.5*eta[b]*tr;
    }
    void observe(double t,bool source_check,std::ostream& out) const {
        const int X[3]={0,0,0};
        Ten dxx{},dyy{},dzz{},acc{};
        const auto bg=drive(0,0,0);
        for(int l=0;l<10;l++){
            dxx[l]=lap(state,X,l,0);dyy[l]=lap(state,X,l,1);dzz[l]=lap(state,X,l,2);
            acc[l]=(enforced&&l<4?div(rhs,X,l)+(staggered&&l?drive(0,0,0,mask(l)).Bt[l]:bg.Bt[l]):rhs[0][10+l])+ko(rhs,X,l);
        }
        const double direct=grad(rhs,X,comp[0][3],2)-.5*(trace_invert(dzz,0)+trace_invert(acc,3));
        constexpr int k[4]={-2,-1,1,2},w[4]={1,-8,8,-1},ks[4]={-2,-1,0,1},ws[4]={1,-27,27,-1};
        const int* shifts=staggered?ks:k;
        const int* weights=staggered?ws:w;
        double mixed=0.;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)mixed+=weights[i]*weights[j]*val(state,X,comp[1][2],0,shifts[i],1,shifts[j]);
        const double transverse=.5*(trace_invert(dxx,2)+trace_invert(dyy,1))-mixed/((staggered?576:144)*h*h);
        std::vector<double> C(n),Cgeom(n),diff(n),scale(n);
        // Audit the interior on a source-active snapshot only; this is not a boundary certificate.
        planes(n-2,[&](int z){for(int y=0;y<n-2;y++)for(int x=0;x<n-2;x++){
            const int Y[3]={x,y,z},p=idx(Y);
            for(int b=0;b<4;b++){
                const auto d=drive(x,y,z,mask(b));
                const double divq=div(state,Y,b)+d.B[b];
                C[z]=std::max(C[z],std::abs(-state[p][10+b]+divq));
                Cgeom[z]=std::max(Cgeom[z],std::abs(-rhs[p][b]+divq));
                if(source_check&&x<n-6&&y<n-6&&z<n-6){
                    const double dP=enforced?div(rhs,Y,b)+d.Bt[b]:rhs[p][10+b];
                    double S=dP-ko(state,Y,10+b);
                    for(int j=0;j<3;j++)S-=lap(state,Y,b,j);
                    diff[z]+=(S-d.S[b])*(S-d.S[b]);scale[z]+=d.S[b]*d.S[b];
                }
            }
        }});
        double error=0.,base=0.;
        for(int z=0;z<n;z++){error+=diff[z];base+=scale[z];}
        const double constraint=*std::max_element(C.begin(),C.end());
        if(!std::isfinite(direct)||!std::isfinite(transverse)||!std::isfinite(constraint))throw std::runtime_error("nonfinite coefficient");
        out<<t<<','<<direct<<','<<transverse<<','<<constraint<<','<<*std::max_element(Cgeom.begin(),Cgeom.end())
           <<','<<(base>0?std::sqrt(error/base):-1.)<<'\n';
    }
    void run(double duration,double cfl,std::ostream& out){
        const int steps=int(std::ceil(duration/(cfl*h)));
        const double dt=duration/steps;
        out<<"t,E_direct,E_transverse,C_max,C_geometric,temporal_source_relative_l2\n"<<std::setprecision(16);
        for(int i=0;i<=steps;i++){
            fill_rhs(state,i*dt);
            observe(i*dt,std::abs(i*dt-.75)<=dt/2,out);
            if(i==steps)break;
            constexpr double a[3]={0.,.75,1./3},b[3]={1.,.25,2./3},c[3]={0.,1.,.5};
            for(int s=0;s<3;s++){
                auto& U=s?stage:state;
                if(s)fill_rhs(U,(i+c[s])*dt);
                planes(n-2,[&](int z){for(int y=0;y<n-2;y++)for(int x=0;x<n-2;x++){
                    const int X[3]={x,y,z},k=idx(X);
                    for(int l=0;l<20;l++)next[k][l]=a[s]*state[k][l]+b[s]*(U[k][l]+dt*rhs[k][l]);
                }});
                if(s<2)stage.swap(next);else state.swap(next);
            }
        }
    }
};
}

#ifndef ANNULAR_BALANCE_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc!=11)throw std::runtime_error("seed n h norm duration cfl raw|balanced native|square|staggered ko output");
        int n=std::stoi(argv[2]);
        double h=std::stod(argv[3]),norm=std::stod(argv[4]),duration=std::stod(argv[5]),cfl=std::stod(argv[6]),nu=std::stod(argv[9]);
        const std::string mode=argv[7],stencil=argv[8];
        if(!(n>=9&&n<=100&&h>0&&norm>0&&duration>0&&cfl>0&&cfl<=.34&&nu>=0&&nu<=.03)
           ||(mode!="raw"&&mode!="balanced")||(stencil!="native"&&stencil!="square"&&stencil!="staggered"))throw std::runtime_error("invalid balance inputs");
        balance::CellGrid g(n,h,norm,nu,mode=="balanced",stencil=="square",stencil=="staggered");
        std::ifstream in(argv[1],std::ios::binary);
        if(!in.read(reinterpret_cast<char*>(g.seeds.data()),g.seeds.size()*sizeof(balance::Pair))||in.peek()!=EOF)
            throw std::runtime_error("invalid paired seed");
        for(const auto& pair:g.seeds)for(const auto& seed:pair)for(double value:seed)
            if(!std::isfinite(value))throw std::runtime_error("nonfinite seed");
        std::ofstream out(argv[10]);
        if(!out)throw std::runtime_error("cannot open coefficient result");
        g.run(duration,cfl,out);
        if(!out)throw std::runtime_error("cannot write coefficient result");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
    return 0;
}
#endif
