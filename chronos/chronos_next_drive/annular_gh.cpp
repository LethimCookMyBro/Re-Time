// Local Einstein--two-null-dust experiment. Coordinate wave gauge, H_a=0.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

using S=std::array<double,24>;
using F=std::array<double,6>;
using Seed=std::array<double,8>; // potential, x, y, xx, xy, yy, point and averaged density
using Mat=std::array<std::array<double,4>,4>;
constexpr double pi=3.14159265358979323846;
constexpr int first[10]={0,0,0,0,1,1,1,2,2,3};
constexpr int second[10]={0,1,2,3,1,2,3,2,3,3};
constexpr int comp[4][4]={{0,1,2,3},{1,4,5,6},{2,5,7,8},{3,6,8,9}};

template<class Fn>
void planes(int n,Fn fn){
    static const int cap=[](){
        const char* v=std::getenv("OMP_NUM_THREADS");
        return v?std::clamp(std::atoi(v),1,16):4;
    }();
    const int threads=std::min(n,cap);
    std::vector<std::thread> work;
    for(int s=1;s<threads;s++)work.emplace_back([&,s]{for(int z=s;z<n;z+=threads)fn(z);});
    for(int z=0;z<n;z+=threads)fn(z);
    for(auto& th:work)th.join();
}

struct Pulse { double f=0,d=0,dd=0,b=1,db=0,ddb=0; };
Pulse window(double t,double norm) {
    if(t<=.001||t>=.999) return {};
    const double a=1/(t*(1-t)), b=(2*t-1)*a*a;
    const double f=std::exp(-a)/norm;
    return {f,-b*f,(b*b-2*a*a-2*(2*t-1)*(2*t-1)*a*a*a)*f};
}

struct Primitive {
    static constexpr int n=16384;
    long double half,step;
    std::vector<long double> f,I,J;
    explicit Primitive(double norm):Primitive(1.,[norm](double x){return window(x,norm).f;}) {}
    template<class Fn> Primitive(double end,Fn fn):half(end*.5L),step(half/n),f(n+1),I(n+1),J(n+1) {
        for(int i=0;i<=n;i++){
            f[i]=fn(double(i*step));
            if(i){
                I[i]=I[i-1]+step*(f[i-1]+f[i])/2;
                J[i]=J[i-1]+step*I[i-1]+step*step*(2*f[i-1]+f[i])/6;
            }
        }
    }
    long double lower(double x) const {
        if(x<=0)return 0.;
        if(x>=half)return I[n];
        int i=int(x/step);
        const auto d=x-i*step;
        return I[i]+d*(f[i]+d*(f[i+1]-f[i])/(2*step));
    }
    double integral(double a,double b) const {
        if(b<a)return -integral(b,a);
        // Match the legacy binary's double argument rounding at the reflection.
        const double mid=double(half),end=2*mid;
        if(a>=mid)return double(lower(end-a)-lower(end-b));
        if(b<=mid)return double(lower(b)-lower(a));
        return double((I[n]-lower(a))+(I[n]-lower(end-b)));
    }
    double twice(double x) const {
        if(x<=0)return 0.;
        if(x>=1)return double(2*I[n]*(x-.5));
        if(x>.5)return twice(1-x)+double(2*I[n]*(x-.5));
        if(x==.5)return double(J[n]);
        const int i=int(x/step);
        const auto d=x-i*step;
        return double(J[i]+d*(I[i]+d*(f[i]/2+d*(f[i+1]-f[i])/(6*step))));
    }
};

// Exact null reparametrization on a finite box, u -> u+lambda*integral(f du).
// The tabulated primitive is used only to invert the map or integrate cell means.
Pulse mapped_window(double q,double lambda,double norm,const Primitive& primitive) {
    if(q<=0||q>=1+lambda)return {};
    if(q>(1+lambda)/2){
        auto p=mapped_window((1+lambda)-q,lambda,norm,primitive);
        p.d=-p.d;p.db=-p.db;return p;
    }
    double l=std::max(0.,q-lambda),r=std::min(.5,q),s=(l+r)/2;
    for(int j=0;j<60;j++){
        const auto w=window(s,norm);
        const double a=1+lambda*w.f,err=s+lambda*primitive.integral(0.,s)-q;
        if(std::abs(err)<4e-14){
            const double b=1/a,db=-lambda*w.d*b*b*b;
            const double ddb=(-lambda*w.dd*b*b-3*lambda*w.d*db)*b*b;
            return {w.f*b*b,w.d*b*b*b+2*w.f*b*db,
                w.dd*b*b*b*b+5*w.d*b*b*db+2*w.f*(db*db+b*ddb),b,db,ddb};
        }
        if(err>0)r=s;else l=s;
        const double next=s-err/a;
        s=(next>l&&next<r)?next:(l+r)/2;
    }
    throw std::runtime_error("incoming null map did not invert");
}

std::array<double,4> flat_hessian(const Pulse W[2]){
    const double l=W[0].ddb*W[1].b,r=W[0].b*W[1].ddb,m=2*W[0].db*W[1].db;
    return {l+m+r,r-l,l-m+r,W[0].b*W[1].b}; // TT,TZ,ZZ,B
}

Mat prescribed_stress(const Seed& s,double div,const Pulse w[2],const double F1[2],const double F2[2],double eps) {
    Mat T{};
    for(int j=0;j<2;j++){
        const int k=j^1;
        const double direction=j?1.:-1.;
        const double p[4]={1.,0.,0.,direction};
        const double v=s[0]*w[k].f;
        const double dp[4]={-v,-s[1]*F1[k],-s[2]*F1[k],direction*v};
        const double r1=s[6]*w[j].f;
        const double r2=-s[6]*w[j].d*s[0]*F1[k]-.5*w[j].f*F2[k]*div;
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)
            T[a][b]+=(eps*r1+eps*eps*r2)*p[a]*p[b]+eps*eps*r1*(dp[a]*p[b]+p[a]*dp[b]);
    }
    return T;
}

double axial_tidal(double g00,double gzz,double g00_t,double gzz_t,double g0z_z,
                   double g0z_tz,double g00_zz,double gzz_tt) {
    const double r=g0z_tz-.5*(g00_zz+gzz_tt)+.25*(gzz_t*gzz_t/gzz
                         -g00_t*(2*g0z_z-gzz_t)/g00);
    return r/(-g00*gzz);
}

struct Geometry {
    enum Issue { none, pivot_nonfinite, pivot_small, determinant, time_normal, optical_norm, cell_mass, issues };
    Mat g{},inv{};
    double D[4][4][4]{}, B[4][4]{}, rho[2]{}, pt[2]{}, spatial[2][3]{}, vel[2][3]{};
    double alpha=1,det=-1;
    bool ok=true;
    Issue issue=none;
    int component=-1;
    double rejected_value=0.;
};

struct Grid {
    int n; double h,norm,eps;
    double damping_rate=1.;
    bool compatible=false;
    Primitive primitive;
    double chart_lambda=0., start_time=0.;
    std::unique_ptr<Primitive> mapped_integral;
    struct ChartStats {
        double min_normal=1e100,all_constraint=0.,metric_change=0.,mass_change=0.;
        std::array<double,3> speed{};
    } chart_stats;
    std::vector<Seed> seed;
    std::vector<double> stress_div; // nonempty only in the prescribed 2PM diagnostic
    std::vector<F> flux,vel,anti,bgface,high;
    using Two=std::array<double,2>;
    std::vector<Two> total,lo_mass,candidate,theta;
    std::vector<Two> shadow,shadow_stage,shadow_next;
    std::vector<double> feedback;
    std::vector<std::array<double,3>> spatial_constraint;
    double min_cfl_margin=1.,max_mass_defect=0.;
    int limited_stages=0;
    std::vector<S> state,A,K,acc;
    Grid(int n_,double h_,double norm_,double eps_):n(n_),h(h_),norm(norm_),eps(eps_),
       primitive(norm),seed(n*n),flux(n*n*n),vel(n*n*n),anti(n*n*n),bgface(n*n*n),high(n*n*n),
       total(n*n*n),lo_mass(n*n*n),candidate(n*n*n),theta(n*n*n),
       state(n*n*n),A(n*n*n),K(n*n*n),acc(n*n*n) {}
    int idx(int x,int y,int z) const {return (z*n+y)*n+x;}
    static int sign(int a,int b,int axis) {return ((a==axis)!=(b==axis))?-1:1;}

    void enable_audit() {
        shadow.resize(state.size());shadow_stage.resize(state.size());shadow_next.resize(state.size());
        feedback.resize(state.size());
    }

    void enable_chart(double lambda,double start){
        chart_lambda=lambda;start_time=start;
        mapped_integral=std::make_unique<Primitive>(1+lambda,[&](double q){return pulse(q).f;});
        enable_audit();
    }
    Pulse pulse(double q) const {
        return chart_lambda?mapped_window(q,chart_lambda,norm,primitive):window(q,norm);
    }
    const Primitive& background_integral() const {return mapped_integral?*mapped_integral:primitive;}

    template<class T> double at(const std::vector<T>& U,int x,int y,int z,int l) const {
        int ax[3]={x,y,z};
        int s=1;
        for(int i=0;i<3;i++){
            if(ax[i]>=n) return 0.;
            if(ax[i]<0){
                ax[i]=-ax[i];
                if constexpr(std::is_same_v<T,S>){
                    if(l<20) s*=sign(first[l%10],second[l%10],i+1);
                    else if(i==2) l^=1; // longitudinal reflection interchanges streams
                }
            }
        }
        return s*U[idx(ax[0],ax[1],ax[2])][l];
    }
    template<class T> double val(const std::vector<T>& U,const int X[3],int l,int a,int d,int b=-1,int e=0) const {
        int p[3]={X[0],X[1],X[2]};p[a]+=d;if(b>=0)p[b]+=e;
        return at(U,p[0],p[1],p[2],l);
    }
    double grad(const std::vector<S>& U,const int X[3],int l,int a) const {
        return (8*(val(U,X,l,a,1)-val(U,X,l,a,-1))-val(U,X,l,a,2)+val(U,X,l,a,-2))/(12*h);
    }
    template<class T> double second_d(const std::vector<T>& U,const int X[3],int l,int a,int b) const {
        if(a!=b) return (val(U,X,l,a,1,b,1)-val(U,X,l,a,-1,b,1)
                         -val(U,X,l,a,1,b,-1)+val(U,X,l,a,-1,b,-1))/(4*h*h);
        if(compatible){
            constexpr int weights[5]={-130,16,64,-16,1}; // square of the centered fourth-order gradient
            double sum=weights[0]*at(U,X[0],X[1],X[2],l);
            for(int j=1;j<=4;j++)sum+=weights[j]*(val(U,X,l,a,j)+val(U,X,l,a,-j));
            return sum/(144*h*h);
        }
        return (16*(val(U,X,l,a,1)+val(U,X,l,a,-1))-val(U,X,l,a,2)
                -val(U,X,l,a,-2)-30*at(U,X[0],X[1],X[2],l))/(12*h*h);
    }
    double mixed4(const std::vector<S>& U,const int X[3],int l,int a,int b) const {
        constexpr int shift[4]={-2,-1,1,2},w[4]={1,-8,8,-1};
        double r=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            r+=w[i]*w[j]*val(U,X,l,a,shift[i],b,shift[j]);
        return r/(144*h*h);
    }
    template<class T> double ko(const std::vector<T>& U,const int X[3],int l) const {
        double r=0.;
        const double center=at(U,X[0],X[1],X[2],l);
        for(int a=0;a<3;a++)
            r+=val(U,X,l,a,2)+val(U,X,l,a,-2)-4*(val(U,X,l,a,1)+val(U,X,l,a,-1))+6*center;
        return -.012*r/h;
    }

    void advance_shadow(int stage,double a,double b,double dt) {
        const auto& U=stage?shadow_stage:shadow;
        planes(n-2,[&](int z){for(int y=0;y<n-2;y++)for(int x=0;x<n-2;x++){
            const int X[3]={x,y,z},p=idx(x,y,z);
            double accel=damping_rate*feedback[p]+ko(U,X,1);
            for(int k=0;k<3;k++)accel+=second_d(U,X,0,k,k);
            shadow_next[p]={a*shadow[p][0]+b*(U[p][0]+dt*(U[p][1]+ko(U,X,0))),
                            a*shadow[p][1]+b*(U[p][1]+dt*accel)};
        }});
        if(stage<2)shadow_stage.swap(shadow_next);else shadow.swap(shadow_next);
    }
    double get_flux(const int X[3],int d,int a,int j) const {
        int p[3]={X[0],X[1],X[2]};p[a]+=d;
        int s=1;
        if(p[a]>=n) return 0;
        if(p[a]<0){p[a]=-p[a];if(a==2)j^=1;s=-1;}
        return s*flux[idx(p[0],p[1],p[2])][2*a+j];
    }
    double face(const std::vector<F>& f,const int X[3],int a,int j,bool left) const {
        int p[3]={X[0],X[1],X[2]};
        if(left && --p[a]<0){
            p[a]=0;
            return -f[idx(p[0],p[1],p[2])][2*a+(a==2?(j^1):j)];
        }
        return f[idx(p[0],p[1],p[2])][2*a+j];
    }
    double bg_shape(double t,int z,int j) const {
        double q=t+(j?1.:-1.)*z*h;
        return background_integral().integral(q-h/2,q+h/2)/h;
    }

    Geometry geom(const std::vector<S>& U,const int X[3],const Pulse P[2],const Two& avg) const {
        Geometry o;
        auto reject=[&](Geometry::Issue issue,int component,double value){
            o.ok=false;o.issue=issue;o.component=component;o.rejected_value=value;
            return o;
        };
        const S& u=U[idx(X[0],X[1],X[2])];
        const Seed& s=seed[X[1]*n+X[0]];
        for(int j=0;j<2;j++){
            const double z=j?1.:-1.;
            const double v[4]={1.,0.,0.,z};
            const auto p=P[j];
            const double first_d[4]={s[0]*p.d,s[1]*p.f,s[2]*p.f,z*s[0]*p.d};
            for(int a:{0,3})for(int b:{0,3}){
                o.g[a][b]+=eps*s[0]*p.f*v[a]*v[b];
                for(int l=0;l<4;l++)o.D[l][a][b]+=eps*first_d[l]*v[a]*v[b];
            }
        }
        if(chart_lambda){
            const double B=P[0].b*P[1].b,dL=P[0].db*P[1].b,dR=P[0].b*P[1].db;
            for(int a:{0,3}){
                const double sgn=a?1.:-1.;
                o.g[a][a]+=sgn*(B-1);
                o.D[0][a][a]+=sgn*(dL+dR);
                o.D[3][a][a]+=sgn*(dR-dL);
            }
        }
        for(int l=0;l<10;l++){
            int a=first[l],b=second[l];
            o.g[a][b]+=u[l]+(a==b?(a==0?-1.:1.):0.);
            o.g[b][a]=o.g[a][b];
            o.D[0][b][a]=o.D[0][a][b]+=u[10+l];
            for(int d=0;d<3;d++)o.D[d+1][b][a]=o.D[d+1][a][b]+=grad(U,X,l,d);
        }
        Mat g=o.g;
        o.det=1.;
        for(int j=0;j<4;j++)o.inv[j][j]=1.;
        for(int a=0;a<4;a++){
            const double d=g[a][a];
            if(!std::isfinite(d))return reject(Geometry::pivot_nonfinite,a,d);
            if(std::abs(d)<1e-9)return reject(Geometry::pivot_small,a,d);
            o.det*=d;
            for(int b=0;b<4;b++){g[a][b]/=d;o.inv[a][b]/=d;}
            for(int k=0;k<4;k++)if(k!=a){
                const double m=g[k][a];
                for(int b=0;b<4;b++){g[k][b]-=m*g[a][b];o.inv[k][b]-=m*o.inv[a][b];}
            }
        }
        if(!(o.det<0))return reject(Geometry::determinant,-1,o.det);
        if(!(o.inv[0][0]<0))return reject(Geometry::time_normal,-1,o.inv[0][0]);
        const auto& inv=o.inv;
        o.alpha=std::sqrt(-1./inv[0][0]);
        if(!stress_div.empty())return o;
        const double sqrtgamma=std::sqrt(-o.det)/o.alpha;
        for(int j=0;j<2;j++){
            double p[3],gip[3]={},omega2=0;
            double bdot=0;
            for(int i=0;i<3;i++) p[i]=o.spatial[j][i]=grad(U,X,20+j,i)+(i==2?(j?1.:-1.):0.);
            for(int i=0;i<3;i++){
                bdot-=inv[0][i+1]*p[i]/inv[0][0];
                for(int k=0;k<3;k++)gip[i]+=(inv[i+1][k+1]-inv[0][i+1]*inv[0][k+1]/inv[0][0])*p[k];
                omega2+=gip[i]*p[i];
            }
            if(!(omega2>0))return reject(Geometry::optical_norm,j,omega2);
            const double om=std::sqrt(omega2);
            o.pt[j]=bdot+o.alpha*om;
            const double mass=eps*s[7]*avg[j]+u[22+j];
            if(mass<0||!std::isfinite(mass))return reject(Geometry::cell_mass,j,mass);
            // Limit the point reconstruction about the nonnegative cell mean;
            // the conservative density is never clipped or replaced by it.
            const double correction=eps*(s[6]*P[j].f-s[7]*avg[j]);
            o.rho[j]=(mass+std::max(correction,-mass))/(sqrtgamma*om);
            for(int i=0;i<3;i++)
                o.vel[j][i]=inv[0][i+1]/inv[0][0]-o.alpha*gip[i]/om;
        }
        return o;
    }

    void describe_geometry(std::ostream& msg,const Geometry& o,const std::vector<S>& U,const int X[3],
                           const Pulse* w,const Two& avg) const {
        constexpr const char* names[]={"none","pivot_nonfinite","pivot_small","determinant","time_normal","optical_norm","cell_mass"};
        const auto& s=seed[X[1]*n+X[0]];
        const auto& u=U[idx(X[0],X[1],X[2])];
        msg<<" reason="<<names[o.issue]<<" node="<<X[0]<<','<<X[1]<<','<<X[2]<<" component="<<o.component
           <<" value="<<o.rejected_value<<" det_accumulated="<<o.det<<" inv00_accumulated="<<o.inv[0][0]
           <<" alpha="<<o.alpha<<" seed_P="<<s[0]<<" pulse0="<<w[0].f<<" pulse1="<<w[1].f
           <<" averaged_background="<<eps*s[7]*avg[0]<<','<<eps*s[7]*avg[1]
           <<" density_perturbation="<<u[22]<<','<<u[23]<<" optical_p=";
        for(int i=0;i<2;i++)for(int j=0;j<3;j++)msg<<(i||j?",":"[")<<o.spatial[i][j];
        msg<<"] g=";
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)msg<<(i||j?",":"[")<<o.g[i][j];
        msg<<']';
    }

    double rhs(const std::vector<S>& U,std::vector<S>& V,double t,double& bound,double& density_min,
               int stage=0,int step=-1) {
        const bool prescribed=!stress_div.empty();
        std::vector<std::array<Pulse,2>> W(n);
        std::vector<Two> avg(n),F1(n),F2(n);
        for(int z=0;z<n;z++){
            const double u=t-z*h,v=t+z*h;
            W[z]={pulse(u),pulse(v)};
            if(prescribed){
                F1[z]={primitive.integral(0,u),primitive.integral(0,v)};
                F2[z]={primitive.twice(u),primitive.twice(v)};
            }else avg[z]={bg_shape(t,z,0),bg_shape(t,z,1)};
        }
        struct Failure { int x=0,y=0,count=0; };
        std::vector<std::array<Failure,Geometry::issues>> bad(n);
        std::vector<double> Cmax(n),rhomin(n);
        std::vector<ChartStats> chart_planes(chart_lambda?n:0);
        planes(n,[&](int z){for(int y=0;y<n;y++)for(int x=0;x<n;x++){
            int p=idx(x,y,z), X[3]={x,y,z};
            const auto& w=W[z];
            const Seed& s=seed[y*n+x];
            V[p].fill(0.);
            flux[p].fill(0.);
            vel[p].fill(0.);
            vel[p][4]=1.;vel[p][5]=-1.;
            if(!prescribed)for(int j=0;j<2;j++)total[p][j]=eps*s[7]*avg[z][j]+U[p][22+j];
            if(x>=n-2||y>=n-2||z>=n-2)continue;
            auto o=geom(U,X,w.data(),avg[z]);
            if(!o.ok){
                auto& f=bad[z][o.issue];
                if(f.count++==0){f.x=x;f.y=y;}
                continue;
            }
            const auto &inv=o.inv,&g=o.g;
            const auto &D=o.D;
            double C[4]{},lo[4][4][4]{},rr[4][4][4]{},gg[4][4][4]{};
            for(int m=0;m<4;m++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){
                lo[m][a][b]=.5*(D[a][b][m]+D[b][a][m]-D[m][a][b]);
                C[m]+=inv[a][b]*lo[m][a][b];
            }
            double flat_wave=0.;
            if(chart_lambda){
                auto& d=chart_planes[z];
                d.min_normal=std::min(d.min_normal,-inv[0][0]);
                for(int j=0;j<4;j++)d.all_constraint=std::max(d.all_constraint,std::abs(C[j]));
                for(int j=0;j<10;j++)d.metric_change=std::max(d.metric_change,std::abs(U[p][j]));
                for(int j=0;j<2;j++)d.mass_change=std::max(d.mass_change,std::abs(U[p][22+j]));
                for(int j=1;j<4;j++){
                    const double beta=inv[0][j]/inv[0][0];
                    const double gamma=inv[j][j]-inv[0][j]*beta;
                    d.speed[j-1]=std::max(d.speed[j-1],std::abs(beta)+o.alpha*std::sqrt(gamma));
                }
                const auto b=flat_hessian(w.data());
                flat_wave=inv[0][0]*b[0]+2*inv[0][3]*b[1]+inv[3][3]*b[2];
            }
            if(!feedback.empty())feedback[p]=C[0];
            if(!spatial_constraint.empty())spatial_constraint[p]={C[1],C[2],C[3]};
            for(int m=0;m<4;m++){
                Mat tmp{}, tmp2{};
                for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int k=0;k<4;k++){
                    tmp[a][b]+=inv[a][k]*D[k][b][m];
                    tmp2[a][b]+=inv[a][k]*lo[m][k][b];
                }
                for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int k=0;k<4;k++){
                    rr[m][a][b]+=tmp[a][k]*inv[k][b];
                    gg[m][a][b]+=tmp2[a][k]*inv[k][b];
                }
            }
            if(x*h<=1&&y*h<=1&&z*h<=1)for(double v:C)Cmax[z]=std::max(Cmax[z],std::abs(v));
            double nc=0;
            for(int a=0;a<4;a++)nc-=o.alpha*inv[0][a]*C[a];
            Mat prescribed_T{};
            if(prescribed)prescribed_T=prescribed_stress(s,stress_div[y*n+x],w.data(),F1[z].data(),F2[z].data(),eps);
            double wave[2]{};
            for(int j=0;j<2;j++){
                const double d=j?1.:-1.;
                wave[j]=eps*(s[0]*w[j].dd*(inv[0][0]+2*d*inv[0][3]+inv[3][3])
                     +2*w[j].d*(s[1]*(inv[0][1]+d*inv[1][3])+s[2]*(inv[0][2]+d*inv[2][3]))
                     +w[j].f*(s[3]*inv[1][1]+2*s[4]*inv[1][2]+s[5]*inv[2][2]));
                if(prescribed)continue;
                V[p][20+j]=o.pt[j]-1.+ko(U,X,20+j);
                double d0=eps*s[7]*avg[z][j];
                rhomin[z]=std::min(rhomin[z],o.rho[j]);
                for(int i=0;i<3;i++){
                    vel[p][2*i+j]=o.vel[j][i];
                    flux[p][2*i+j]=total[p][j]*o.vel[j][i]-(i==2?(j?-d0:d0):0.);
                }
            }
            for(int l=0;l<10;l++){
                const int m=first[l],n_=second[l];
                double q=0,stress=0,lin=0;
                for(int a=0;a<4;a++)for(int b=0;b<4;b++)
                    q+=rr[m][a][b]*D[a][b][n_]-gg[m][a][b]*lo[n_][a][b];
                if(prescribed)stress=prescribed_T[m][n_];
                else for(int j=0;j<2;j++)
                    stress+=o.rho[j]*(m?o.spatial[j][m-1]:o.pt[j])*(n_?o.spatial[j][n_-1]:o.pt[j]);
                for(int a=0;a<3;a++){
                    lin+=2*inv[0][a+1]*grad(U,X,10+l,a);
                    for(int b=a;b<3;b++)
                        lin+=(a==b?1.:2.)*inv[a+1][b+1]*(compatible&&a!=b?mixed4(U,X,l,a,b):second_d(U,X,l,a,b));
                }
                if((m==0||m==3)&&(n_==0||n_==3))
                    for(int j=0;j<2;j++)lin+=wave[j]*((m+n_==3&&!j)?-1.:1.);
                if(chart_lambda&&m==n_&&(m==0||m==3))lin+=(m?1.:-1.)*flat_wave;
                const double damping=-.5*(o.alpha*((m==0?C[n_]:0.)+(n_==0?C[m]:0.))+g[m][n_]*nc);
                V[p][l]=U[p][l+10]+ko(U,X,l);
                V[p][10+l]=(2*(q+damping_rate*damping-8*pi*stress)-lin)/inv[0][0]+ko(U,X,10+l);
            }
        }});
        std::ostringstream error;
        bool failed=false;
        for(int issue=1;issue<Geometry::issues;issue++){
            int nbad=0,zfirst=-1;
            for(int z=0;z<n;z++)if(bad[z][issue].count){
                if(zfirst<0)zfirst=z;
                nbad+=bad[z][issue].count;
            }
            if(zfirst<0)continue;
            if(!failed)error<<std::setprecision(17)<<"non-Lorentzian or invalid optical state"
                            <<" step="<<step<<" stage="<<stage<<" ts="<<t<<" h="<<h<<" n="<<n;
            failed=true;
            const auto& first_bad=bad[zfirst][issue];
            const int X[3]={first_bad.x,first_bad.y,zfirst};
            error<<" [count="<<nbad;
            describe_geometry(error,geom(U,X,W[zfirst].data(),avg[zfirst]),U,X,W[zfirst].data(),avg[zfirst]);
            error<<']';
        }
        if(failed)throw std::runtime_error(error.str());
        if(chart_lambda&&stage<=1){
            chart_stats={};
            for(const auto& d:chart_planes){
                chart_stats.min_normal=std::min(chart_stats.min_normal,d.min_normal);
                chart_stats.all_constraint=std::max(chart_stats.all_constraint,d.all_constraint);
                chart_stats.metric_change=std::max(chart_stats.metric_change,d.metric_change);
                chart_stats.mass_change=std::max(chart_stats.mass_change,d.mass_change);
                for(int j=0;j<3;j++)chart_stats.speed[j]=std::max(chart_stats.speed[j],d.speed[j]);
            }
        }
        bound=std::max(bound,*std::max_element(Cmax.begin(),Cmax.end()));
        density_min=std::min(density_min,*std::min_element(rhomin.begin(),rhomin.end()));
        const int center[3]={0,0,0};
        return geom(U,center,W[0].data(),avg[0]).alpha;
    }

    void density_stage(const std::vector<S>& U,std::vector<S>& next,
                       double tn,double ts,double te,double a,double b,double dt) {
        const int m=n-2;
        std::vector<Two> Bn(n),Bs(n),Be(n),Sface(n);
        for(int z=0;z<n;z++)for(int j=0;j<2;j++){
            Bn[z][j]=bg_shape(tn,z,j);Bs[z][j]=bg_shape(ts,z,j);Be[z][j]=bg_shape(te,z,j);
            const double w=(j?1.:-1.)*(z+.5)*h;
            const auto& F=background_integral();
            Sface[z][j]=(j?-1.:1.)*(a*F.integral(tn+w,te+w)+b*F.integral(ts+w,te+w))/h;
        }
        const double stage=b*dt/h;
        planes(n-1,[&](int z){for(int y=0;y<n-1;y++)for(int x=0;x<n-1;x++){
            const int X[3]={x,y,z},p=idx(x,y,z);
            constexpr int dirs[3]={0,1,2};
            for(int k:dirs)for(int j=0;j<2;j++){
                const int i=2*k+j;
                int q[3]={x,y,z};q[k]++;
                const int pn=idx(q[0],q[1],q[2]);
                const double speed=.5*(vel[p][i]+vel[pn][i]);
                const double donor=speed>=0? total[p][j]:total[pn][j];
                const double low=stage*speed*donor;
                const double f=stage*(-get_flux(X,-1,k,j)+7*flux[p][i]+7*get_flux(X,1,k,j)
                                      -get_flux(X,2,k,j))/12;
                const double bg=k==2?eps*seed[y*n+x][7]*Sface[z][j]:0.;
                high[p][i]=f;
                bgface[p][i]=low;
                anti[p][i]=f+bg-low;
            }
        }});
        // State on the actual step start and stage is never replaced by point sampling.
        struct Failure {
            int x=0,y=0,stream=-1,count=0;
            double margin=0.,out_speed=0.,start_mass=0.,stage_mass=0.,base=0.,flux=0.,low=0.;
        };
        std::vector<int> negative(m);
        std::vector<std::array<Failure,2>> invalid(m);
        std::vector<double> cfl_margin(m,1.);
        planes(m,[&](int z){for(int y=0;y<m;y++)for(int x=0;x<m;x++){
            const int X[3]={x,y,z},p=idx(x,y,z);
            const double q=eps*seed[y*n+x][7];
            for(int j=0;j<2;j++){
                double fl=0,fh=0,rem=0,outspeed=0;
                for(int k=0;k<3;k++){
                    fl+=face(bgface,X,k,j,false)-face(bgface,X,k,j,true);
                    fh+=face(high,X,k,j,false)-face(high,X,k,j,true);
                    rem+=std::max(0.,face(anti,X,k,j,false))+std::max(0.,-face(anti,X,k,j,true));
                    int pp[3]={x,y,z},mm[3]={x,y,z};++pp[k];--mm[k];
                    const double wc=vel[p][2*k+j];
                    const double wp=vel[idx(pp[0],pp[1],pp[2])][2*k+j];
                    double wm;
                    if(mm[k]<0){
                        mm[k]=1;
                        wm=-vel[idx(mm[0],mm[1],mm[2])][2*k+(k==2?(j^1):j)];
                    }else wm=vel[idx(mm[0],mm[1],mm[2])][2*k+j];
                    outspeed+=std::max(0.,.5*(wc+wp))+std::max(0.,-.5*(wc+wm));
                }
                const double safety=1.-dt*outspeed/h;
                cfl_margin[z]=std::min(cfl_margin[z],safety);
                const double base=a*(q*Bn[z][j]+state[p][22+j])+b*total[p][j];
                lo_mass[p][j]=base-fl;
                if(!(safety>0)||lo_mass[p][j]<0){
                    for(int k=0;k<2;k++){
                        if(k==0?safety>0:!(lo_mass[p][j]<0))continue;
                        auto& failure=invalid[z][k];
                        if(failure.count++==0){
                            failure={x,y,j,1,safety,outspeed,q*Bn[z][j]+state[p][22+j],total[p][j],base,fl,lo_mass[p][j]};
                        }
                    }
                }
                candidate[p][j]=q*Be[z][j]+(a*state[p][22+j]+b*U[p][22+j]-fh);
                if(candidate[p][j]<0)negative[z]=1;
                // Keep subnormal-scale mass, but do not apportion its budget
                // among outgoing anti-diffusive corrections in double precision.
                theta[p][j]=(rem>0?(lo_mass[p][j]<1e-290?0.:
                                   std::min(1.,(1.-1e-12)*lo_mass[p][j]/rem)):1.);
            }
        }});
        const double step_margin=*std::min_element(cfl_margin.begin(),cfl_margin.end());
        min_cfl_margin=std::min(min_cfl_margin,step_margin);
        if(std::any_of(invalid.begin(),invalid.end(),[](const auto& pair){return pair[0].count||pair[1].count;})){
            std::ostringstream msg;
            msg<<std::setprecision(17)<<"positivity baseline rejected"
               <<" stage="<<(b==1.?1:b==.25?2:b==2./3?3:0)<<" tn="<<tn<<" ts="<<ts<<" te="<<te
               <<" dt="<<dt<<" h="<<h<<" min_cfl_margin="<<step_margin;
            for(int k=0;k<2;k++){
                int count=0,plane=-1;
                for(int z=0;z<m;z++)if(invalid[z][k].count){
                    if(plane<0)plane=z;
                    count+=invalid[z][k].count;
                }
                msg<<' '<<(k==0?"outgoing_cfl":"low_order_mass")<<"_failures="<<count;
                if(plane<0)continue;
                const auto& f=invalid[plane][k];
                msg<<" [node="<<f.x<<','<<f.y<<','<<plane<<" stream="<<f.stream<<" cfl_margin="<<f.margin
                   <<" outgoing_speed="<<f.out_speed<<" step_start_mass="<<f.start_mass<<" stage_mass="<<f.stage_mass
                   <<" base_mass="<<f.base<<" outward_flux="<<f.flux<<" low_mass="<<f.low<<']';
            }
            throw std::runtime_error(msg.str());
        }
        const bool limit=*std::max_element(negative.begin(),negative.end())!=0;
        limited_stages+=limit;
        // Limit one shared oriented flux using the losing cell's budget.
        std::vector<double> balance(m);
        std::vector<int> bad(m);
        planes(m,[&](int z){for(int y=0;y<m;y++)for(int x=0;x<m;x++){
            const int X[3]={x,y,z},p=idx(x,y,z);
            const double q=eps*seed[y*n+x][7];
            for(int j=0;j<2;j++){
                double mass=candidate[p][j];
                long double inflow=0.,outflow=0.;
                for(int k=0;k<3;k++){
                    auto corrected=[&](bool left){
                        const double f=face(anti,X,k,j,left);
                        if(!limit)return f;
                        if((!left&&f>=0)||(left&&f<=0))return f*theta[p][j];
                        int nb[3]={x,y,z};nb[k]+=left?-1:1;int jj=j;
                        if(nb[k]<0){nb[k]=-nb[k];if(k==2)jj^=1;}
                        if(nb[k]>=m)return f;
                        return f*theta[idx(nb[0],nb[1],nb[2])][jj];
                    };
                    const long double right=corrected(false),left=corrected(true);
                    inflow+=std::max(0.L,-right)+std::max(0.L,left);
                    outflow+=std::max(0.L,right)+std::max(0.L,-left);
                }
                if(limit)mass=double((static_cast<long double>(lo_mass[p][j])-outflow)+inflow);
                if(mass<0||!std::isfinite(mass))bad[z]=1;
                next[p][22+j]=mass-q*Be[z][j];
                const double vol=(x?1.:.5)*(y?1.:.5)*(z?1.:.5);
                balance[z]+=vol*double(static_cast<long double>(mass)-lo_mass[p][j]+outflow-inflow);
            }
        }});
        if(*std::max_element(bad.begin(),bad.end()))throw std::runtime_error("negative mass after conservative flux update");
        double err=0.;for(double r:balance)err+=r;
        max_mass_defect=std::max(max_mass_defect,std::abs(err)*h*h*h);
    }

    void report_ricci(std::ostream& out,const Geometry& o,const Pulse* W,double gauss) const {
        const int X[3]={0,0,0};
        const auto& s=seed[0];
        auto hess=[&](int m,int n,int a,int b,bool grid_time=false){
            int c=comp[m][n];
            if(a>b)std::swap(a,b);
            double val;
            if(b==0)val=K[0][10+c]-(grid_time?0.:ko(state,X,10+c));
            else if(a==0)val=grid_time?grad(K,X,c,b-1):grad(state,X,10+c,b-1);
            else val=a==b?second_d(state,X,c,a-1,b-1):mixed4(state,X,c,a-1,b-1);
            if((m==0||m==3)&&(n==0||n==3))for(int j=0;j<2;j++){
                const double l[4]={1.,0.,0.,j?1.:-1.},p[4]={0.,s[1],s[2],0.};
                const double p2=(a>=1&&a<=2&&b>=1&&b<=2)?s[1+a+b]:0.;
                val+=eps*l[m]*l[n]*(s[0]*W[j].dd*l[a]*l[b]+W[j].d*(p[a]*l[b]+p[b]*l[a])+W[j].f*p2);
            }
            return val;
        };
        double L[4],u[4],q[4];
        for(int a=0;a<4;a++){
            u[a]=o.inv[a][a];q[a]=o.D[0][a][a];L[a]=o.D[a][0][a]-.5*q[a];
        }
        double c0jet=0.,c0grid=0.;
        for(int a=0;a<4;a++){
            const double j=hess(0,a,0,a)-.5*hess(a,a,0,0);
            const double g=hess(0,a,0,a,true)-.5*hess(a,a,0,0,true);
            c0jet+=u[a]*(j-u[a]*q[a]*L[a]);
            c0grid+=u[a]*(g-u[a]*(q[a]+ko(state,X,comp[a][a]))*L[a]);
        }
        const double weights[4]={-u[0],u[1],u[2],-u[3]},ct=feedback[0];
        double pj=weights[0]*c0jet+damping_rate*ct/o.alpha;
        double pg=weights[0]*c0grid+damping_rate*ct/o.alpha;
        for(int a=0;a<4;a++){
            const double connection=weights[a]*u[0]*L[a]*ct;
            pj-=connection;pg-=connection;
            if(a==0)continue;
            double j=-u[0]*u[a]*o.D[a][0][a]*q[a];
            for(int b=0;b<4;b++)j+=u[b]*(hess(a,b,a,b)-.5*hess(b,b,a,a));
            int Y[3]={0,0,0};Y[a-1]=1;
            const double c1=spatial_constraint[idx(Y[0],Y[1],Y[2])][a-1];Y[a-1]=2;
            const double c2=spatial_constraint[idx(Y[0],Y[1],Y[2])][a-1];
            pj+=weights[a]*j;pg+=weights[a]*(8*c1-c2)/(6*h); // reflection-odd gradient at the center
        }
        const double direct=axial_tidal(o.g[0][0],o.g[3][3],q[0],q[3],o.D[3][0][3],
                                      hess(0,3,0,3),hess(0,0,3,3),hess(3,3,0,0));
        out<<','<<direct<<','<<.5*pj<<','<<.5*pg<<','<<(direct-gauss-.5*pj);
    }

    void observe(std::ostream& out,double t,double tau,double C,double rhomin) const {
        const int X[3]={0,0,0};
        const Pulse W[2]={pulse(t),pulse(t)};
        const Two avg={bg_shape(t,0,0),bg_shape(t,0,1)};
        const auto o=geom(state,X,W,avg);
        if(!o.ok){
            std::ostringstream error;
            error<<std::setprecision(17)<<"invalid observer stage=0 ts="<<t<<" h="<<h<<" n="<<n;
            describe_geometry(error,o,state,X,W,avg);
            throw std::runtime_error(error.str());
        }
        double k[3],kt=0.,k2=0.,curv=0.,xy=0.,old_xy=0.;
        for(int i=0;i<3;i++){
            k[i]=(-o.D[0][i+1][i+1]+2*o.D[i+1][0][i+1])/(2*o.alpha*o.g[i+1][i+1]);
            kt+=k[i];k2+=k[i]*k[i];
        }
        for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
            const double bi=(j==2?eps*2*seed[0][3+i*2]*W[0].f:0.);
            const double curv_diag=-.5*(second_d(state,X,comp[i+1][i+1],j,j)+second_d(state,X,comp[j+1][j+1],i,i)+bi);
            const double area=o.g[i+1][i+1]*o.g[j+1][j+1];
            const double c=(mixed4(state,X,comp[i+1][j+1],i,j)+curv_diag)/area;
            curv+=2*c;
            if(i==0&&j==1){
                xy=c+k[0]*k[1];
                old_xy=(second_d(state,X,comp[1][2],0,1)+curv_diag)/area+k[0]*k[1];
            }
        }
        double T=0.,Tcorr=0.;
        for(int j=0;j<2;j++){
            const double e=o.pt[j]/o.alpha;
            const double ez=o.spatial[j][2]/std::sqrt(o.g[3][3]);
            T+=o.rho[j]*e*e;Tcorr+=o.rho[j]*(e*e-ez*ez);
        }
        out<<t<<','<<tau<<','<<-xy+8*pi*Tcorr<<','<<C<<','<<curv+kt*kt-k2-16*pi*T
           <<','<<rhomin<<','<<T<<','<<-old_xy+8*pi*Tcorr<<','<<limited_stages
           <<','<<min_cfl_margin<<','<<max_mass_defect;
        if(!feedback.empty()){
            constexpr int f00=comp[0][0],f0z=comp[0][3],fzz=comp[3][3];
            const double bg=eps*seed[0][0]*(W[0].dd+W[1].dd);
            const auto b=flat_hessian(W);
            const double direct=axial_tidal(o.g[0][0],o.g[3][3],o.D[0][0][0]+ko(state,X,f00),
                o.D[0][3][3]+ko(state,X,fzz),o.D[3][0][3],grad(K,X,f0z,2)+bg,
                second_d(state,X,f00,2,2)+bg-(chart_lambda?b[2]:0.),
                K[0][10+fzz]+ko(K,X,fzz)+bg+(chart_lambda?b[0]:0.));
            const double e=.5*(second_d(shadow,X,0,0,0)+second_d(shadow,X,0,1,1));
            double max_ct=0.;
            for(double ct:feedback)max_ct=std::max(max_ct,std::abs(ct));
            out<<','<<e<<','<<direct<<','<<max_ct;
            if(!spatial_constraint.empty())report_ricci(out,o,W,-xy+8*pi*Tcorr);
        }
        if(chart_lambda){
            const auto& d=chart_stats;
            out<<','<<d.min_normal<<','<<d.all_constraint<<','<<d.metric_change<<','<<d.mass_change;
            for(double speed:d.speed)out<<','<<speed;
        }
        out<<'\n';
    }
    void run(double duration,double cfl,std::ostream& out) {
        int steps=int(std::ceil(duration/(cfl*h)));
        double dt=duration/steps,tau=0,con=0,rmin=0;
        const bool audit=!feedback.empty();
        out<<"t,tau,Ezz,GHcore,Hamiltonian_center,min_density,center_energy,Ezz_mixed2,limited_stages,cfl_margin,mass_balance_defect";
        if(audit)out<<",Eshadow,E_direct,GH_Ct_full";
        if(!spatial_constraint.empty())out<<",E_jet,R_jet,R_grid,R_identity_error";
        if(chart_lambda)out<<",min_minus_gTT,GH_all,max_metric_change,max_mass_change,cx_max,cy_max,cz_max";
        out<<'\n'<<std::setprecision(16);
        for(int i=0;i<=steps;i++){
            const double t=start_time+i*dt;
            double c0=con,r0=rmin;
            const double lapse0=audit?rhs(state,K,t,c0,r0,(i==steps?0:1),i):0.;
            observe(out,t,tau,con,rmin);
            if(i==steps)break;
            con=c0;rmin=r0;
            double clock=0.;
            for(int stage=0;stage<3;stage++){
                constexpr double a[3]={0.,.75,1./3},b[3]={1.,.25,2./3};
                constexpr double src_t[3]={0.,1.,.5},dst_t[3]={1.,.5,1.},weights[3]={1./6,1./6,2./3};
                const auto& U=stage?A:state;
                const double ts=start_time+(i+src_t[stage])*dt,te=start_time+(i+dst_t[stage])*dt;
                clock+=weights[stage]*(audit&&stage==0?lapse0:rhs(U,K,ts,con,rmin,stage+1,i));
                planes(n,[&](int z){for(int p=z*n*n;p<(z+1)*n*n;p++){
                    for(int j=0;j<22;j++)acc[p][j]=a[stage]*state[p][j]+b[stage]*(U[p][j]+dt*K[p][j]);
                    acc[p][22]=acc[p][23]=0.;
                }});
                if(stress_div.empty())density_stage(U,acc,t,ts,te,a[stage],b[stage],dt);
                if(audit)advance_shadow(stage,a[stage],b[stage],dt);
                if(stage<2)A.swap(acc);else state.swap(acc);
            }
            tau+=dt*clock;
        }
    }
};

int main(int argc,char** argv){
    try{
        if(argc!=9&&argc!=11&&argc!=12&&argc!=14)throw std::runtime_error("arguments: seed n dx norm epsilon duration cfl output [fct|pm2 damping [audit|ricci-native|ricci-compatible|chart lambda start]]");
        const int n=std::stoi(argv[2]);
        if(n<6||n>100)throw std::runtime_error("grid n outside tested allocation bounds");
        const double h=std::stod(argv[3]),norm=std::stod(argv[4]),eps=std::stod(argv[5]),
                     duration=std::stod(argv[6]),cfl=std::stod(argv[7]);
        if(!(h>0&&norm>0&&eps>=0&&duration>0&&cfl>0&&cfl<=.34))
            throw std::runtime_error("invalid numerical parameters");
        Grid grid(n,h,norm,eps);
        if(argc>=11){
            const std::string mode=argv[9], rate=argv[10];
            if((mode!="pm2"&&mode!="fct")||(rate!="0"&&rate!="1"))
                throw std::runtime_error("diagnostic mode and damping must be fct|pm2 and 0|1");
            grid.damping_rate=rate=="1"?1.:0.;
            if(mode=="pm2")grid.stress_div.resize(n*n);
        }
        if(argc==12){
            const std::string audit=argv[11];
            if(audit!="audit"&&audit!="ricci-native"&&audit!="ricci-compatible")throw std::runtime_error("invalid audit flag");
            grid.enable_audit();
            if(audit!="audit")grid.spatial_constraint.resize(grid.state.size());
            grid.compatible=audit=="ricci-compatible";
        }
        if(argc==14){
            const double lambda=std::stod(argv[12]),start=std::stod(argv[13]);
            if(std::string(argv[11])!="chart"||!grid.stress_div.empty()||!(lambda>0&&lambda<=5&&start<=0&&std::isfinite(start)))
                throw std::runtime_error("chart needs fct, finite lambda in (0,5], finite incoming start<=0");
            grid.enable_chart(lambda,start);
        }
        std::ifstream file(argv[1],std::ios::binary);
        if(!file.read(reinterpret_cast<char*>(grid.seed.data()),grid.seed.size()*sizeof(Seed)))
            throw std::runtime_error("invalid seed");
        if(!grid.stress_div.empty()&&(!file.read(reinterpret_cast<char*>(grid.stress_div.data()),grid.stress_div.size()*sizeof(double))||
              !std::all_of(grid.stress_div.begin(),grid.stress_div.end(),[](double d){return std::isfinite(d);})))
            throw std::runtime_error("invalid prescribed stress seed");
        if(file.peek()!=EOF)throw std::runtime_error("invalid seed size");
        if(grid.chart_lambda&&!std::all_of(grid.seed.begin(),grid.seed.end(),[&](const Seed& s){
            return std::all_of(s.begin(),s.end(),[](double x){return std::isfinite(x);})&&grid.chart_lambda+eps*s[0]>=0.;
        }))throw std::runtime_error("chart lacks incoming time bound at a seed point");
        std::ofstream out(argv[8]);
        if(!out)throw std::runtime_error("cannot open output");
        grid.run(duration,cfl,out);
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
    return 0;
}
