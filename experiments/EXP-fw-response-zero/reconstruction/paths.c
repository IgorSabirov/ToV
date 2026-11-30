#include <math.h>
#include <stddef.h>

/* Four table columns are the two baseline forces and two residual forces. */
void path_means(const double *grid, const double *xs, int nx, const double *us,
                int nu, const double *noise, const double *start_h, int paths,
                double *out) {
    const int steps = 250, nh = 136;
    const double kt = 8.617333262e-5 * 300., sig = sqrt(4.*kt/535.);
    for (int b = 0; b < nx; ++b) {
        for (int m = 0; m < nu; ++m) {
            double sum = 0.;
            for (int r = 0; r < paths; ++r) {
                double x = xs[b], h = start_h[r], action = 0.;
                for (int k = 0; k < steps; ++k) {
                    const double gx = fmin(320.,fmax(0.,(x+1.6)*100.));
                    const double gh = fmin(135.,fmax(0.,(h+0.6)*100.));
                    const int i = gx >= 320. ? 319 : (int)gx;
                    const int j = gh >= 135. ? 134 : (int)gh;
                    const double s=gx-i, t=gh-j;
                    const double *cell=grid+4*(i*nh+j);
                    double f[4];
                    for (int c=0;c<4;++c) {
                        const double *v=cell+c;
                        f[c]=(1.-s)*((1.-t)*v[0]+t*v[4])
                              + s*((1.-t)*v[4*nh]+t*v[4*nh+4]);
                    }
                    const double fp=f[0]+us[m]*f[2], fh=f[1]+us[m]*f[3];
                    const double *eps=noise+2*(r*steps+k);
                    double xp=x+2.*fp/535.+sig*eps[0];
                    double hp=h+2.*fh/535.+sig*eps[1];
                    if (xp>1.6) xp=3.2-xp;
                    if (xp< -1.6) xp=-3.2-xp;
                    if (hp>0.75) hp=1.5-hp;
                    if (hp< -0.6) hp=-1.2-hp;
                    action+=(fp*(xp-x)+fh*(hp-h))/kt;
                    x=xp; h=hp;
                }
                sum+=action;
            }
            out[b*nu+m]=sum/paths;
        }
    }
}
