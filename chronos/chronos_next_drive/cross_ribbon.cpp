// Vacuum gap only. The analytic incident metric is subtracted, not evolved as a solution.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using Ten=std::array<double,10>;
using State=std::array<double,20>;
using Mat=std::array<std::array<double,4>,4>;
using Jets=std::array<Mat,4>;
using Hess=std::array<Jets,4>;
constexpr int aidx[10]={0,0,0,0,1,1,1,2,2,3};
constexpr int bidx[10]={0,1,2,3,1,2,3,2,3,3};
constexpr int matidx[4][4]={{0,1,2,3},{1,4,5,6},{2,5,7,8},{3,6,8,9}};
constexpr int jetidx[4][4]={{4,4,5,6},{4,4,5,6},{5,5,7,8},{6,6,8,9}};

struct Geo { Mat g{},i{}; Jets d{},lo{}; double speed=0., c=0.; };
struct Check { double c=0., speed=0., tmargin=1e99, defect=0.; bool failed=false; };
struct Sample { Geo m; Hess h{}; Ten q{}; };

template<class F> void planes(int n,F launch) {
    const char* env=std::getenv("OMP_NUM_THREADS");
    int nt=std::min(n,std::clamp(env?std::atoi(env):8,1,16));
    std::vector<std::thread> work;
    for(int j=1;j<nt;j++)work.emplace_back([&,j]{for(int z=j;z<n;z+=nt)launch(z);});
    for(int z=0;z<n;z+=nt)launch(z);
    for(auto& th:work)th.join();
}

struct Grid {
    int n, mid, steps;
    double h,dt;
    bool single=false;
    std::array<int,3> stride;
    std::vector<Ten> source;
    std::vector<State> u,s,k,sum;
    Grid(int n_,int steps_,double h_):n(n_),mid(n_/2),steps(steps_),h(h_),dt(h/4),
        stride{1,n,n*n},source((4*steps+1)*n*n),u(n*n*n),s(u.size()),k(u.size()),sum(u.size()) {}

    int at(int x,int y,int z) const { return x+n*(y+n*z); }

    Ten packet(int tick,int x,int y,int z,int side) const {
        if(side&&single)return {};
        int q=tick+(side?1:-1)*16*(x-mid);
        if(q<=0||q>4*steps)return {};
        return source[q*n*n+z*n+(side?n-1-y:y)];
    }

    double d1(const std::vector<State>& v,int p,int j,int a) const {
        int m=stride[a];
        return (v[p-2*m][j]-8*v[p-m][j]+8*v[p+m][j]-v[p+2*m][j])/(12*h);
    }
    double d2(const std::vector<State>& v,int p,int j,int a,int b) const {
        int m=stride[a],l=stride[b];
        if(a==b)return (-v[p-2*m][j]+16*v[p-m][j]-30*v[p][j]+16*v[p+m][j]-v[p+2*m][j])/(12*h*h);
        return (v[p+m+l][j]-v[p-m+l][j]-v[p+m-l][j]+v[p-m-l][j])/(4*h*h);
    }

    // Construct g and its first derivatives, with or without the numerical interaction.
    bool geo(Geo& g,const std::vector<State>& v,int p,const Ten w[2],bool corrected=true) const {
        for(int l=0;l<10;l++){
            int a=aidx[l],b=bidx[l];
            g.g[a][b]=g.g[b][a]=(a==b?(a?1.:-1.):0.)+(corrected?v[p][l]:0.);
            g.d[0][a][b]=g.d[0][b][a]=corrected?v[p][l+10]:0.;
            for(int i=1;i<4;i++)g.d[i][a][b]=g.d[i][b][a]=corrected?d1(v,p,l,i-1):0.;
        }
        for(int j=0;j<2;j++){
            const double sgn=j?1.:-1.;
            const double null[2]={1.,sgn};
            const double der[4]={w[j][1],sgn*w[j][1],-sgn*w[j][2],w[j][3]};
            for(int a=0;a<2;a++)for(int b=0;b<2;b++){
                double f=null[a]*null[b];
                g.g[a][b]+=f*w[j][0];
                for(int i=0;i<4;i++)g.d[i][a][b]+=f*der[i];
            }
        }
        // Schur via SPD spatial block: require Lorentz signature AND a spacelike slice.
        const auto& B=g.g;
        if(!(B[1][1]>0.))return false;
        double a=std::sqrt(B[1][1]), b=B[2][1]/a, c=B[3][1]/a;
        double d2=B[2][2]-b*b;
        if(!(d2>0.))return false;
        double d=std::sqrt(d2), e=(B[3][2]-c*b)/d;
        double f2=B[3][3]-c*c-e*e;
        if(!(f2>0.))return false;
        double f=std::sqrt(f2), L[3][3]={{1/a,0.,0.},{-b/(a*d),1/d,0.},{(b*e-c*d)/(a*d*f),-e/(d*f),1/f}};
        Mat out{};
        for(int i=1;i<4;i++)for(int j=1;j<4;j++)for(int k=0;k<3;k++)out[i][j]+=L[k][i-1]*L[k][j-1];
        double beta[4]{}, schur=B[0][0];
        for(int i=1;i<4;i++){
            for(int j=1;j<4;j++)beta[i]+=out[i][j]*B[0][j];
            schur-=beta[i]*B[0][i];
        }
        if(!(schur< -1e-8)||!std::isfinite(schur))return false;
        out[0][0]=1/schur;
        for(int i=1;i<4;i++){
            g.speed=std::max(g.speed,std::abs(beta[i])+std::sqrt(-schur*out[i][i]));
            out[0][i]=out[i][0]=-beta[i]/schur;
            for(int j=1;j<4;j++)out[i][j]+=beta[i]*beta[j]/schur;
        }
        g.i=out;
        for(int m=0;m<4;m++){
            double gauge=0.;
            for(int i=0;i<4;i++)for(int j=0;j<4;j++){
                g.lo[m][i][j]=(g.d[i][m][j]+g.d[j][m][i]-g.d[m][i][j])*.5;
                gauge+=out[i][j]*g.lo[m][i][j];
            }
            g.c=std::max(g.c,std::abs(gauge));
        }
        return std::isfinite(g.speed)&&std::isfinite(g.c);
    }

    double background_dd(const Ten w[2],int l,int i,int j) const {
        if(aidx[l]>1||bidx[l]>1)return 0.;
        const auto k=jetidx[i][j];
        const int left=(i==1)+(j==1)+(aidx[l]!=bidx[l]);
        const int right=(i==2)+(j==2);
        return (left%2?-w[0][k]:w[0][k])+(right%2?-w[1][k]:w[1][k]);
    }

    double derivative_check() const {
        const int tick=2*steps,x=mid,y=mid+1,z=mid+int(std::round(.4/h));
        const auto read=[&](int off){
            Geo g;
            const Ten w[2]={packet(tick,x,y+off,z,0),packet(tick,x,y+off,z,1)};
            if(!geo(g,u,at(x,y+off,z),w,false))throw std::runtime_error("invalid derivative control metric");
            return g.d;
        };
        const auto L2=read(-2),L1=read(-1),R1=read(1),R2=read(2);
        const Ten w[2]={packet(tick,x,y,z,0),packet(tick,x,y,z,1)};
        double max_error=0.;
        for(int i:{0,1,3})for(int l:{0,1,4}){
            const int a=aidx[l],b=bidx[l];
            const double fd=(L2[i][a][b]-8*L1[i][a][b]+8*R1[i][a][b]-R2[i][a][b])/(12*h);
            max_error=std::max(max_error,std::abs(fd-background_dd(w,l,i,2)));
        }
        if(max_error>1e-7)throw std::runtime_error("incident mixed derivative/reflection mismatch");
        return max_error;
    }

    Check rhs(const std::vector<State>& v,int tick) {
        std::vector<Check> stats(n);
        planes(n-4,[&](int iz){
            int z=iz+2;
            auto& audit=stats[z];
            for(int y=2;y<n-2;y++)for(int x=2;x<n-2;x++){
                int p=at(x,y,z);
                const Ten w[2]={packet(tick,x,y,z,0),packet(tick,x,y,z,1)};
                Geo g;
                if(!geo(g,v,p,w)){audit.failed=true;continue;}
                audit.speed=std::max(audit.speed,g.speed);
                audit.tmargin=std::min(audit.tmargin,-g.i[0][0]);
                if(h*std::max({std::abs(x-mid),std::abs(y-mid),std::abs(z-mid)})<=.500001){
                    audit.c=std::max(audit.c,g.c);
                    for(int l=0;l<10;l++)audit.defect=std::max(audit.defect,std::abs(v[p][l]));
                }
                Jets rd{},rl{};
                // Wave-gauge quadratic terms as in the existing annular_gh kernel.
                for(int m=0;m<4;m++){
                    Mat td{},tl{};
                    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int j=0;j<4;j++){
                        td[a][b]+=g.i[a][j]*g.d[j][b][m];
                        tl[a][b]+=g.i[a][j]*g.lo[m][j][b];
                    }
                    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int j=0;j<4;j++){
                        rd[m][a][b]+=td[a][j]*g.i[j][b];
                        rl[m][a][b]+=tl[a][j]*g.i[j][b];
                    }
                }
                for(int l=0;l<10;l++){
                    int m=aidx[l],n_=bidx[l];
                    double q=0., rest=g.i[0][0]*background_dd(w,l,0,0);
                    for(int a=0;a<4;a++)for(int b=0;b<4;b++)
                        q+=rd[m][a][b]*g.d[a][b][n_]-rl[m][a][b]*g.lo[n_][a][b];
                    for(int a=1;a<4;a++){
                        rest+=2*g.i[0][a]*(d1(v,p,10+l,a-1)+background_dd(w,l,0,a));
                        for(int b=a;b<4;b++)
                            rest+=(a==b?1.:2.)*g.i[a][b]*(d2(v,p,l,a-1,b-1)+background_dd(w,l,a,b));
                    }
                    k[p][l]=v[p][10+l];
                    k[p][10+l]=(2*q-rest)/g.i[0][0];
                    audit.failed|=!std::isfinite(k[p][10+l]);
                }
            }
        });
        Check c;
        for(const auto& a:stats){
            c.speed=std::max(c.speed,a.speed);
            c.c=std::max(c.c,a.c);
            c.tmargin=std::min(c.tmargin,a.tmargin);
            c.defect=std::max(c.defect,a.defect);
            c.failed|=a.failed;
        }
        if(c.failed||c.speed>1.6)throw std::runtime_error("signature or sampled cone/CFL guard at tick "+std::to_string(tick));
        return c;
    }

    Sample sample(int tick,int z,bool correct) const {
        int p=at(mid,mid,z);
        Ten w[2]={packet(tick,mid,mid,z,0),packet(tick,mid,mid,z,1)};
        Sample r;
        if(!geo(r.m,u,p,w,correct))throw std::runtime_error("invalid diagnostic metric");
        for(int k=0;k<10;k++){
            int a=aidx[k],b=bidx[k];
            r.q[k]=correct?u[p][k]:0.;
            for(int i=0;i<4;i++)for(int j=i;j<4;j++){
                double q=background_dd(w,k,i,j);
                if(correct&&i>0)q+=d2(u,p,k,i-1,j-1);
                if(correct&&i==0&&j>0)q+=d1(u,p,k+10,j-1);
                r.h[i][j][a][b]=r.h[i][j][b][a]=r.h[j][i][a][b]=r.h[j][i][b][a]=q;
            }
        }
        return r;
    }

    void run(std::ostream& out,std::ostream& axis) {
        int zoff=int(std::round(.4/h));
        if(std::abs(zoff*h-.4)>1e-10)throw std::runtime_error("z=.4 must be a grid node");
        const double jet_check=derivative_check();
        std::vector<std::array<Sample,3>> history(steps+1);
        double cmax=0., speed=0., min_t=1e99, delta=0.;
        out<<std::setprecision(16);
        axis<<std::setprecision(16);
        axis<<"t,z,g00,g03,g33\n";
        for(int j=0;j<=steps;j++){
            history[j]={sample(4*j,mid,true),sample(4*j,mid+zoff,true),sample(4*j,mid+zoff,false)};
            for(int z=std::max(2,mid-int(std::floor(.800001/h)));z<=std::min(n-3,mid+int(std::floor(.800001/h)));z++){
                Geo g;
                const Ten w[2]={packet(4*j,mid,mid,z,0),packet(4*j,mid,mid,z,1)};
                if(!geo(g,u,at(mid,mid,z),w))throw std::runtime_error("invalid ray-plane metric");
                axis<<j*dt<<','<<(z-mid)*h<<','<<g.g[0][0]<<','<<g.g[0][3]<<','<<g.g[3][3]<<'\n';
            }
            if(j==steps)break;
            for(int a=0;a<4;a++){
                auto c=rhs(a?s:u,4*j+(a==0?0:(a==3?4:2)));
                cmax=std::max(cmax,c.c); speed=std::max(speed,c.speed);
                min_t=std::min(min_t,c.tmargin); delta=std::max(delta,c.defect);
                const double weight=a==0||a==3?1.:2.;
                const double factor=a==2?dt:dt/2;
                for(size_t p=0;p<u.size();p++)for(int l=0;l<20;l++){
                    if(!a)sum[p][l]=0.;
                    sum[p][l]+=weight*k[p][l];
                    if(a<3)s[p][l]=u[p][l]+factor*k[p][l];
                    else u[p][l]+=dt*sum[p][l]/6;
                }
            }
        }
        out<<"t,Riemann2_axis,RicciMax_axis,RicciMax_z04,RicciMax_z04_additive,C_axis,C_z04\n";
        for(int j=2;j<steps-1;j++){
            for(int r=0;r<2;r++)for(int l=0;l<10;l++){
                int a=aidx[l],b=bidx[l];
                double dd=(-history[j-2][r].q[l]+16*history[j-1][r].q[l]-30*history[j][r].q[l]
                            +16*history[j+1][r].q[l]-history[j+2][r].q[l])/(12*dt*dt);
                history[j][r].h[0][0][a][b]+=dd;
                if(a!=b)history[j][r].h[0][0][b][a]+=dd;
            }
            const auto a=curvature(history[j][0],true), b=curvature(history[j][1],false), c=curvature(history[j][2],false);
            out<<j*dt<<','<<a[0]<<','<<a[1]<<','<<b[1]<<','<<c[1]<<','<<history[j][0].m.c<<','<<history[j][1].m.c<<'\n';
        }
        std::cout<<std::setprecision(16)<<"OK radius="<<mid*h<<" dx="<<h<<" time="<<steps*dt
                 <<" Cgap="<<cmax<<" speed="<<speed<<" timelike="<<min_t<<" interaction="<<delta
                 <<" jetcheck="<<jet_check<<'\n';
    }

    // Direct all-lowered Riemann from metric derivatives, not a reduced-equation residual.
    static std::array<double,2> curvature(const Sample& s,bool invariant){
        Hess r{};
        double ricci=0.;
        const auto& h=s.h;
        const auto& g=s.m;
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){
            double p=(h[c][b][a][d]+h[d][a][b][c]-h[c][a][b][d]-h[d][b][a][c])*.5;
            for(int m=0;m<4;m++)for(int n=0;n<4;n++)
                p+=g.i[m][n]*(g.lo[m][a][d]*g.lo[n][b][c]-g.lo[m][a][c]*g.lo[n][b][d]);
            r[a][b][c][d]=p;
        }
        for(int b=0;b<4;b++)for(int d=0;d<4;d++){
            double q=0.;
            for(int a=0;a<4;a++)for(int c=0;c<4;c++)q+=g.i[a][c]*r[a][b][c][d];
            ricci=std::max(ricci,std::abs(q));
        }
        double k=0.;
        if(invariant)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){
            if(r[a][b][c][d]==0.)continue;
            for(int j=0;j<4;j++)for(int l=0;l<4;l++)for(int m=0;m<4;m++)for(int n=0;n<4;n++)
                k+=r[a][b][c][d]*g.i[a][j]*g.i[b][l]*g.i[c][m]*g.i[d][n]*r[j][l][m][n];
        }
        return {k,ricci};
    }
};

int main(int argc,char** argv) {
    try {
        if(argc!=7&&(argc!=8||std::string(argv[7])!="single"))
            throw std::runtime_error("args: seed n dx steps curvature_csv plane_csv [single]");
        const int n=std::stoi(argv[2]),steps=std::stoi(argv[4]);
        const double h=std::stod(argv[3]);
        if(n<17||n>71||!(n%2)||steps<8||steps>120||!std::isfinite(h)||h<=0.||std::abs(h*steps/4-1.)>1e-12)
            throw std::runtime_error("grid outside verified envelope");
        Grid grid(n,steps,h);
        grid.single=argc==8;
        std::ifstream file(argv[1],std::ios::binary);
        if(!file.read(reinterpret_cast<char*>(grid.source.data()),grid.source.size()*sizeof(Ten))||file.peek()!=EOF
           ||!std::all_of(grid.source.begin(),grid.source.end(),[](const Ten& j){return std::all_of(j.begin(),j.end(),[](double x){return std::isfinite(x);});}))
            throw std::runtime_error("invalid seed jets");
        std::ofstream out(argv[5]), axis(argv[6]);
        if(!out||!axis)throw std::runtime_error("invalid output destinations");
        grid.run(out,axis);
        if(!out||!axis)throw std::runtime_error("write error");
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';return 2;
    }
}
