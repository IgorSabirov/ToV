// Cabibbo-Marinari subgroup heatbath with four subgroup overrelaxation sweeps.
// Array layout matches vm-lab r135/lattice.py. Positive directions are t,x,y,z.
#include <array>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>
using C = std::complex<double>;
struct Mat { C u[3][3]; };
using Pair = std::array<C,2>;
struct RNG {
    uint64_t* s;
    static uint64_t rot(uint64_t x, int n) {return (x<<n)|(x>>(64-n));}
    double uniform() {
        uint64_t r=rot(s[1]*5,7)*9, t=s[1]<<17;
        s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rot(s[3],45);
        return (r>>11)*0x1p-53;
    }
};
template<bool adjA, bool adjB>
inline Mat mul(const Mat &a,const Mat &b) {
    Mat c;
    for(int i=0;i<3;i++) for(int j=0;j<3;j++) {
        C v=0.;
        for(int k=0;k<3;k++) v+=(adjA?std::conj(a.u[k][i]):a.u[i][k])*(adjB?std::conj(b.u[j][k]):b.u[k][j]);
        c.u[i][j]=v;
    }
    return c;
}
inline void left(Mat& u,int i,int j,const Pair& r) {
    for(int k=0;k<3;k++) {
        C a=u.u[i][k], b=u.u[j][k];
        u.u[i][k]=r[0]*a+r[1]*b;
        u.u[j][k]=-std::conj(r[1])*a+std::conj(r[0])*b;
    }
}
inline Pair compose(Pair x,Pair y) {
    return {x[0]*y[0]-x[1]*std::conj(y[1]),x[0]*y[1]+x[1]*std::conj(y[0])};
}
// With p(s) proportional to exp(k*s)*sqrt(1-s*s), the vector at fixed s is uniform on S2.
inline Pair heat(RNG &rng,double k) {
    double s,r;
    const double span=-std::expm1(-2*k);
    do {
        double u=rng.uniform();
        s=(k==0)?2*u-1:1+std::log1p(-u*span)/k;
        r=std::sqrt(std::max(0.,(1-s)*(1+s)));
    } while(rng.uniform()>=r);
    double a,b,h;
    do { a=2*rng.uniform()-1; b=2*rng.uniform()-1; h=a*a+b*b; } while(h>=1);
    double f=2*r*std::sqrt(1-h);
    return {C(s,r*(1-2*h)), C(f*a,f*b)};
}
struct Neighbors {
    std::vector<std::array<int,8>> ix;
    Neighbors(int nt,int ns):ix(nt*ns*ns*ns) {
        int dims[4]={nt,ns,ns,ns}, strides[4]={ns*ns*ns,ns*ns,ns,1};
        for(int x=0;x<(int)ix.size();x++) for(int mu=0;mu<4;mu++) {
            int d=dims[mu], s=strides[mu], i=(x/s)%d;
            ix[x][mu]=x+(i+1==d?1-d:1)*s;
            ix[x][mu+4]=x+(i==0?d-1:-1)*s;
        }
    }
};
inline Mat staple(const Mat *u,const Neighbors& n,int x,int m) {
    Mat v={};
    int xm=n.ix[x][m];
    for(int j=0;j<4;j++) if(j!=m) {
        int xj=n.ix[x][j], back=n.ix[x][j+4], xmb=n.ix[xm][j+4];
        Mat f=mul<false,true>(mul<false,true>(u[4*xm+j],u[4*xj+m]),u[4*x+j]);
        Mat b=mul<false,false>(mul<true,true>(u[4*xmb+j],u[4*back+m]),u[4*back+j]);
        for(int i=0;i<3;i++) for(int l=0;l<3;l++) v.u[i][l]+=f.u[i][l]+b.u[i][l];
    }
    return v;
}
inline void update(Mat& u,const Mat& v,double beta,RNG& rng,bool micro) {
    Mat k=mul<false,false>(u,v);
    for(auto ij: {std::array<int,2>{0,1},{0,2},{1,2}}) {
        int i=ij[0], j=ij[1];
        C a=k.u[i][i]+std::conj(k.u[j][j]), b=k.u[i][j]-std::conj(k.u[j][i]);
        double norm=std::sqrt(std::norm(a)+std::norm(b));
        Pair inv=norm>0 ? Pair{std::conj(a)/norm,-b/norm}:Pair{1.,0.};
        Pair rotation=micro ? compose(inv,inv) : compose(heat(rng,beta*norm/3.),inv);
        left(u,i,j,rotation);
        left(k,i,j,rotation);
    }
}
extern "C" void advance(Mat *u,int nt,int ns,double beta,uint64_t* state,int cycles,int mode) {
    Neighbors n(nt,ns); RNG rng{state};
    for(int c=0;c<cycles;c++) {
        int passes=mode==0?5:1;
        for(int p=0;p<passes;p++) for(int mu=0;mu<4;mu++) for(int x=0;x<(int)n.ix.size();x++)
            update(u[x*4+mu],staple(u,n,x,mu),beta,rng,mode==2||p>0);
    }
}
extern "C" void inspect_staple(const Mat *u,int nt,int ns,int x,int mu,Mat *out) {
    Neighbors n(nt,ns); *out=staple(u,n,x,mu);
}
extern "C" void heat_samples(uint64_t* state,double k,int count,Pair* out) {
    RNG rng{state}; for(int i=0;i<count;i++) out[i]=heat(rng,k);
}
