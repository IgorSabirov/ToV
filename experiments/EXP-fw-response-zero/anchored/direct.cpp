// Paired Euler paths with the archived interpolation and left-endpoint action.
#include <algorithm>
#include <cmath>
#include <random>

struct Stencil { int i; double w[4]; };
static Stencil stencil(const double *axis, int n, double q) {
    int i = int(std::lower_bound(axis, axis+n, q)-axis)-1;
    i = std::clamp(i, 1, n-3);
    double t = std::clamp((q-axis[i])/(axis[i+1]-axis[i]), 0., 1.);
    double t2=t*t, t3=t*t2;
    return {i-1,{-.5*t+t2-.5*t3,1.-2.5*t2+1.5*t3,
                 .5*t+2.*t2-1.5*t3,-.5*t2+.5*t3}};
}

static double lookup(const double *f, int nh, const Stencil &x, const Stencil &h, int k) {
    double sum=0.;
    for (int i=0;i<4;i++) {
        const double *row=f+3*((x.i+i)*nh+h.i)+k;
        double z=0.;
        for(int j=0;j<4;j++) z+=h.w[j]*row[3*j];
        sum+=x.w[i]*z;
    }
    return sum;
}
static double reflect(double x, double low, double high) {
    if (x>high) return 2*high-x;
    if (x<low) return 2*low-x;
    return x;
}
extern "C" void paths(const double *qgrid, int nq, const double *hgrid, int nh,
                      const double *fields, double initial_q, const double *initial_h,
                      int starts, int reps, unsigned seed, double *contrast) {
    constexpr double kt=8.617333262e-5*300., mob=2./535., u=.01;
    const double sigma=std::sqrt(2*kt*mob);
    std::mt19937_64 engine(seed);
    std::normal_distribution<double> normal;
    for(int i=0;i<starts;i++) {
        double total=0.;
        for(int rep=0;rep<reps;rep++) {
            double q[2]={initial_q,initial_q}, h[2]={initial_h[i],initial_h[i]}, a[2]={};
            for(int step=0;step<250;step++) {
                double nx=sigma*normal(engine), ny=sigma*normal(engine);
                for(int arm=0;arm<2;arm++) {
                    auto sy=stencil(hgrid,nh,h[arm]);
                    auto sx=stencil(qgrid,nq,q[arm]);
                    double residual=lookup(fields,nh,sx,sy,2);
                    auto shifted=stencil(qgrid,nq,q[arm]-(arm==0?u:-u)*.874*residual);
                    double fp=lookup(fields,nh,shifted,sy,0)-.2*q[arm];
                    double fh=lookup(fields,nh,shifted,sy,1)-.2*h[arm];
                    double qn=reflect(q[arm]+mob*fp+nx,-1.6,1.6);
                    double hn=reflect(h[arm]+mob*fh+ny,-.6,.75);
                    a[arm]+=(fp*(qn-q[arm])+fh*(hn-h[arm]))/kt;
                    q[arm]=qn; h[arm]=hn;
                }
            }
            total+=(a[0]-a[1])/(2*u);
        }
        contrast[i]=total/reps;
    }
}
