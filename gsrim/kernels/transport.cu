// Independent research BCA transport. Amorphous, static planar layers.
// Scattering: universal ZBL table in reduced (eps, rho) with local Lagrange interpolation,
// or full quadrature. Outputs never imply SRIM equivalence.
struct Particle { double x,y,z,ux,uy,uz,e; int s,primary; };

__device__ double uniform(unsigned long long &state) {
    state ^= state >> 12; state ^= state << 25; state ^= state >> 27;
    return fmin(0.9999999999999999,((state*2685821657736338717ULL >> 11)+0.5)*1.1102230246251565e-16);
}
__device__ unsigned long long init_seed(unsigned long long x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return (x^(x>>31)) | 1ULL;
}
// Positive loss increments with prescribed first two moments. Gamma sampling
// (Marsaglia and Tsang) also handles thin steps where sigma exceeds the mean.
__device__ double gamma_loss(double mean,double scale,unsigned long long& state) {
    if(mean<=0. || scale<=0.) return mean;
    double shape=mean/scale;
    double d=(shape<1. ? shape+1. : shape)-1./3.;
    double c=1./sqrt(9.*d);
    while(true) {
        double radius=sqrt(-2.*log(uniform(state)));
        double x=radius*cos(6.283185307179586*uniform(state));
        double t=1.+c*x;
        if(t<=0.)continue;
        double v=t*t*t, u=uniform(state);
        if(u<1.-.0331*x*x*x*x || log(u)<.5*x*x+d*(1.-v+log(v))) {
            double y=scale*d*v;
            return shape<1. ? y*exp(log(uniform(state))/shape) : y;
        }
    }
}
__device__ double sample_electronic(double mean,double variance,double energy,double mass,
                                    unsigned long long& state) {
    // For a compound Poisson sum of free-electron transfers <= Tmax,
    // variance / mean <= Tmax. This bound is not a low-speed shell model.
    if(energy/mass<1000. || mean<=0. || mean>.5*energy || variance<=0.)return mean;
    double mc2=mass*931494102.42, ratio=510998.95/mc2, t=energy/mc2;
    double tmax=2.*510998.95*t*(2.+t)/(1.+2.*(1.+t)*ratio+ratio*ratio);
    return gamma_loss(mean,fmin(variance/mean,tmax),state);
}
__device__ void angular_diffusion(Particle& p,double mean_square,unsigned long long& state) {
    if(mean_square<=0.)return;
    // Each transverse component has variance <phi^2>/2.
    double theta=sqrt(-mean_square*log(uniform(state)));
    double az=6.283185307179586*uniform(state);
    double ex,ey,ez;
    if(fabs(p.uz)<.9) {double norm=hypot(p.ux,p.uy);ex=-p.uy/norm;ey=p.ux/norm;ez=0.;}
    else {double norm=hypot(p.uy,p.uz);ex=0.;ey=-p.uz/norm;ez=p.uy/norm;}
    double fx=p.uy*ez-p.uz*ey,fy=p.uz*ex-p.ux*ez,fz=p.ux*ey-p.uy*ex;
    double a=cos(theta), b=sin(theta)*cos(az), c=sin(theta)*sin(az);
    p.ux=a*p.ux+b*ex+c*fx;
    p.uy=a*p.uy+b*ey+c*fy;
    p.uz=a*p.uz+b*ez+c*fz;
}
__device__ double phi_zbl(double x) {
    return .1818*exp(-3.2*x)+.5099*exp(-.9423*x)+.2802*exp(-.4029*x)+.02817*exp(-.2016*x);
}
// Se is log-log linear on each host table segment. Use its power-law path
// integral and inverse inside the segment as well as at the tabulated nodes.
// Normalizing by the node increment avoids an overflow-prone E0/Se0 factor.
__device__ double power_path_fraction(double x,double delta) {
    if(x<=0.)return 0.;if(x>=1.)return 1.;
    if(delta==0.)return x;
    if(delta>50.)return exp(delta*(x-1.))*(-expm1(-delta*x))/(-expm1(-delta));
    return expm1(delta*x)/expm1(delta);
}
__device__ double power_energy_fraction(double f,double delta) {
    if(f<=0.)return 0.;if(f>=1.)return 1.;
    if(delta==0.)return f;
    if(delta>50.)return 1.+log(f+(1.-f)*exp(-delta))/delta;
    return log1p(f*expm1(delta))/delta;
}
__device__ double segment_tau(double e,double e0,double e1,double s0,double s1,double t0,double t1) {
    if(!(e0>0.&&e1>e0&&s0>0.&&s1>0.&&t1>t0)
       ||!isfinite(s0)||!isfinite(s1))return nan("");
    if(e<=e0)return t0;if(e>=e1)return t1;
    double h=log1p((e1-e0)/e0),delta=h-(log(s1)-log(s0));
    double x=log1p((e-e0)/e0)/h;
    return t0+(t1-t0)*power_path_fraction(x,delta);
}
__device__ double segment_energy(double t,double e0,double e1,double s0,double s1,double t0,double t1) {
    if(!(e0>0.&&e1>e0&&s0>0.&&s1>0.&&t1>t0)
       ||!isfinite(s0)||!isfinite(s1))return nan("");
    if(t<=t0)return e0;if(t>=t1)return e1;
    double h=log1p((e1-e0)/e0),delta=h-(log(s1)-log(s0));
    double f=(t-t0)/(t1-t0);
    return exp(log(e0)+h*power_energy_fraction(f,delta));
}
// Each primitive starts at zero at the transport cutoff.
__device__ int interval_at(const double *x,int n,double v) {
    int a=0,b=n-1;
    while(b-a>1) {int j=(a+b)/2; if(x[j]<v)a=j;else b=j;}
    return a;
}
__device__ double primitive_at(const double *e,const double *s,int n,int j,double v) {
    return segment_tau(v,e[j],e[j+1],s[j],s[j+1],s[n+j],s[n+j+1]);
}
__device__ double energy_at(const double *e,const double *s,int n,int j,double t) {
    double y=segment_energy(t,e[j],e[j+1],s[j],s[j+1],s[n+j],s[n+j+1]);
    return isfinite(y) ? fmax(e[j],fmin(y,e[j+1])) : nan("");
}
__device__ double weak_integral(const double *e,const double *v,int i,int j,
                                    double start,double end) {
    // Integrate locally. Subtraction of two large cumulative variances can
    // otherwise erase the entire angular variance on a fast, short step.
    // Primary energies decrease, so a knot can only be crossed once.
    double result=0.;
    for(int k=j;k<=i;++k) {
        double left=fmax(end,e[k]),right=fmin(start,e[k+1]);
        if(right>left) {
            double f=.5*((left-e[k])+(right-e[k]))/(e[k+1]-e[k]);
            result+=(right-left)*((1.-f)*v[k]+f*v[k+1]);
        }
    }
    return result;
}
struct FlightStep {
    double e, distance, area, soft, angular, left;
    int event; // 0 stop, 1 hard encounter, 2 interface
};
__device__ bool optical_flight(const double *e,const double *m,int n,double e0,
                               double h,double edge,FlightStep& step) {
    if(!(e0>=e[0] && e0<=e[n-1] && h>=0. && edge>=0.))return false;
    if(edge==0. && e0>e[0]) {
        step.e=e0;step.event=2;step.left=h;
        step.distance=step.soft=step.angular=step.area=0.;
        return true;
    }
    int i=interval_at(e,n,e0);
    const double *q=m+2*n;
    double range=primitive_at(e,m,n,i,e0);
    double depth=primitive_at(e,q,n,i,e0);
    if(!isfinite(range)||!isfinite(depth)||range<0.||depth<0.)return false;
    int j=0;
    step.left=0.;step.event=0;step.distance=range;step.e=e[0];step.area=0.;
    if(h<depth) {
        double rem=depth-h;
        j=interval_at(q+n,n,rem);
        double endpoint=h==0. ? e0 : energy_at(e,q,n,j,rem);
        if(!isfinite(endpoint))return false;
        step.e=fmin(e0,endpoint);
        double final_range=primitive_at(e,m,n,j,step.e);
        if(!isfinite(final_range))return false;
        step.distance=h==0. ? 0. : fmax(0.,range-final_range);
        step.event=1;
    }
    if(edge<step.distance || (step.event==1 && edge==step.distance)) {
        double rem=fmax(0.,range-edge);
        j=interval_at(m+n,n,rem);
        double endpoint=energy_at(e,m,n,j,rem);
        if(!isfinite(endpoint))return false;
        step.e=fmin(e0,endpoint);
        double crossed=depth-primitive_at(e,q,n,j,step.e);
        if(!isfinite(crossed))return false;
        step.left=fmax(0.,h-fmax(0.,crossed));
        step.distance=edge;
        step.event=2;
    } else if(step.event==1) {
        // The log-linear ratio S_total / (S_total / rate) is the
        // collision rate at the actual encounter energy, in 1/A.
        double f=log1p((step.e-e[j])/e[j])/log1p((e[j+1]-e[j])/e[j]);
        double r0=m[j]/q[j],r1=m[j+1]/q[j+1];
        step.area=r0*exp(f*log(r1/r0));
    }
    double loss=weak_integral(e,m+4*n,i,j,e0,step.e);
    double theta2=weak_integral(e,m+5*n,i,j,e0,step.e);
    step.soft=fmin(e0-step.e,fmax(0.,loss));
    step.angular=fmax(0.,theta2);
    return isfinite(step.e)&&step.e>=e[0]&&step.e<=e0&&isfinite(step.distance)
        &&isfinite(step.left)&&isfinite(loss)&&isfinite(theta2)
        &&(step.event!=1||(step.area>0.&&isfinite(step.area)));
}

__device__ double theta_quadrature(double ec,double b,double a,double k,const double* nodes,const double* weights) {
    if(!isfinite(ec)||!isfinite(b)||!isfinite(a)||!isfinite(k)||ec<=0.||b<0.||a<=0.||k<=0.) return nan("");
    if(b==0.)return 3.141592653589793;
    double c=k/ec*phi_zbl(0.),lo=0.,hi=.5*(c+sqrt(c*c+4*b*b));
    for(int q=0;q<64;q++) {
        double r=.5*(lo+hi);
        if(1.-b*b/(r*r)-k*phi_zbl(r/a)/(r*ec)>0.) hi=r; else lo=r;
    }
    double r0=.5*(lo+hi),integral=0.;
    if(!isfinite(r0)||r0<=0.)return nan("");
    for(int q=0;q<64;q++) {
        double t=nodes[q],u=1.-t*t;
        double f=1.-b*b*u*u/(r0*r0)-k*u*phi_zbl(r0/(u*a))/(r0*ec);
        if(!isfinite(f)||f < -1e-12) return nan("");
        integral+=weights[q]*2*t/sqrt(fmax(f,1e-28));
    }
    double angle=3.141592653589793-2*b/r0*integral;
    // Tolerate roundoff near zero, but do not turn a failed solve into
    // apparently physical zero/pi scattering through fmin/fmax's NaN rules.
    if(!isfinite(angle)||angle < -1e-7||angle > 3.141592653589793+1e-7) return nan("");
    return fmin(3.141592653589793,fmax(0.,angle));
}
// c[0:6] are the March 2025 NLH three-exponential parameters in Å.
// c[12] stores the short-range fit boundary, either 10 or 30 eV.
#define PAIR_SIZE 13
// The host verifies continuity of force and the monotone Hermite bound.
__device__ double pair_v(double r,double a,double k,const double* c) {
    if(r>=c[7]) return k*phi_zbl(r/a)/r;
    if(r<=c[6]) return k*(c[0]*exp(-c[3]*r)+c[1]*exp(-c[4]*r)+c[2]*exp(-c[5]*r))/r;
    double x=log(r/c[6])*c[8];
    return c[12]*exp(x*(c[9]+x*(c[10]+x*c[11])));
}
__device__ double theta_pair(double ec,double b,double a,double k,const double* c,
                             const double* nodes,const double* weights) {
    if(!isfinite(ec)||!isfinite(b)||ec<=0.||b<0.)return nan("");
    if(b==0.)return 3.141592653589793;
    if(c[6]==0.)return theta_quadrature(ec,b,a,k,nodes,weights);
    double lo=b,hi=fmax(1.,2.*b);
    for(int i=0;1.-(b/hi)*(b/hi)<=pair_v(hi,a,k,c)/ec;i++){
        if(i>=24) return nan("");
        hi*=2.;
    }
    for(int i=0;i<56;i++){
        double r=.5*(lo+hi);
        if(1.-(b/r)*(b/r)>pair_v(r,a,k,c)/ec)hi=r;else lo=r;
    }
    double r0=.5*(lo+hi),v0=pair_v(r0,a,k,c),d=b/r0;
    double left=0.,integral=0.;
    // Split at the interpolation knots. Use the turning point identity
    // to avoid subtracting the full potential and centrifugal term from 1.
    for(int part=0;part<3;part++){
        double right=part==2 ? 1. : sqrt(fmax(0.,1.-r0/c[6+part]));
        double width=right-left;
        if(width<=0.)continue;
        for(int i=0;i<64;i++){
            double x=left+width*nodes[i],u=1.-x*x;
            double f=d*d*x*x*(2.-x*x)+(v0-pair_v(r0/u,a,k,c))/ec;
            if(!isfinite(f)||f < -1.e-12)return nan("");
            integral+=width*weights[i]*2.*x/sqrt(fmax(1.e-30,f));
        }
        left=right;
    }
    double angle=3.141592653589793-2.*d*integral;
    if(!isfinite(angle)||angle < -1.e-7||angle>3.141592653589793+1.e-7)return nan("");
    return fmin(3.141592653589793,fmax(0.,angle));
}
__device__ __forceinline__ void lagrange_weights(double t,double* w) {
    // Nodes -3..4. Left/right products avoid divisions at exact grid nodes.
    const double norm[8]={-1./5040.,1./720.,-1./240.,1./144.,
                          -1./144.,1./240.,-1./720.,1./5040.};
    double p=1.;
    #pragma unroll
    for(int i=0;i<8;i++){w[i]=p*norm[i];p*=t-(i-3);}
    p=1.;
    #pragma unroll
    for(int i=7;i>=0;i--){w[i]*=p;p*=t-(i-3);}
}
__device__ __forceinline__ bool interior_zbl(const double* le,const double* lr,
                                             int ne,int nr,double e,double r) {
    // Never repeat edge samples to fabricate derivatives. Keep a margin
    // for roundoff in the log -> grid coordinate transform.
    // The slow, distant tail varies rapidly in log impact parameter.
    if(e<1.e-4 && r>32.)return false;
    return ne>=8 && nr>=8 && e>exp(le[3])*(1.+1e-10) && e<exp(le[ne-4])*(1.-1e-10)
        && r>exp(lr[3])*(1.+1e-10) && r<exp(lr[nr-4])*(1.-1e-10);
}
__device__ int clampi(int v,int lo,int hi){return v<lo?lo:(v>hi?hi:v);}
__device__ double theta_table(const double* table,const double* log_eps,const double* log_rho,
                              int ne,int nr,double eps,double rho) {
    if(!isfinite(eps)||!isfinite(rho)||eps<=0.||rho<0.||ne<2||nr<2) return nan("");
    if(rho==0.0) return 3.141592653589793;
    eps=eps<1e-300?1e-300:eps;
    double le=log(eps), lr=log(rho);
    double dle=log_eps[1]-log_eps[0], dlr=log_rho[1]-log_rho[0];
    double fi=(le-log_eps[0])/dle, fj=(lr-log_rho[0])/dlr;
    if(!(fi>=3. && fi<ne-4 && fj>=3. && fj<nr-4))return nan("");
    int i=(int)floor(fi), j=(int)floor(fj);
    double ti=fi-i, tj=fj-j;
    double wi[8],wj[8];
    lagrange_weights(ti,wi); lagrange_weights(tj,wj);
    double acc=0.0;
    #pragma unroll
    for(int di=0;di<8;di++) {
        const double* row=table+(size_t)(i+di-3)*nr+(j-3);
        double a=0.;
        #pragma unroll
        for(int dj=0;dj<8;dj++) a+=wj[dj]*row[dj];
        acc+=wi[di]*a;
    }
    if(!isfinite(acc))return nan("");
    return fmin(3.141592653589793,fmax(0.0,acc));
}
// Optional primary ion cache in physical E_cm (eV) and impact parameter (Å).
// No interpolation of the potential itself. Recoils use direct quadrature.
extern "C" __global__ void build_pair_grid(const double* le,const double* lb,int ne,int nr,
    const double* c,double a,double k,const double* nodes,const double* weights,double* out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<ne*nr)out[i]=theta_pair(exp(le[i/nr]),exp(lb[i%nr]),a,k,c,nodes,weights);
}
__device__ double cached_pair(const double* tab,const double* le,const double* lb,int ne,int nr,
    double ec,double b,double a,double k,const double* c,const double* nodes,const double* weights) {
    bool inside=ec>exp(le[3]) && ec<exp(le[ne-4]) && b>exp(lb[3]) && b<exp(lb[nr-4]);
    if(inside && c[6]>0.){
        // At R, b²/R² + V(R)/E = 1 puts the turning point at a join.
        // The deflection curve is less smooth here even at high energy.
        // Reject stencils near either knot for the entire energy domain.
        double q1=b*b/(c[6]*c[6])+c[12]/ec, q2=b*b/(c[7]*c[7])+1./ec;
        if(fabs(1.-q1)<.14 || fabs(1.-q2)<.14)inside=false;
    }
    if(inside)return theta_table(tab,le,lb,ne,nr,ec,b);
    return theta_pair(ec,b,a,k,c,nodes,weights);
}
__device__ int sample_target(const double* fractions,int ns,double u) {
    double total=0.,cum=0.;int last=-1;
    for(int s=1;s<ns;s++) {
        double f=fractions[s];
        if(!isfinite(f)||f<0.)return -1;
        if(f>0.){total+=f;last=s;}
    }
    if(!isfinite(total)||total<=0.||!isfinite(u)||u<0.||u>=1.)return -1;
    double choose=u*total;
    for(int s=1;s<ns;s++) {
        if(fractions[s]<=0.)continue;
        cum+=fractions[s];if(choose<cum)return s;
    }
    return last;  // Only an actually present species may absorb rounding residue.
}
__device__ double elastic_collision(Particle& p,double m1,double m2,double theta,double az,
                                     double& rx,double& ry,double& rz,double& rnorm) {
    double ex,ey,ez;
    if(fabs(p.uz)<.9) {double norm=sqrt(p.ux*p.ux+p.uy*p.uy);ex=-p.uy/norm;ey=p.ux/norm;ez=0.;}
    else {double norm=sqrt(p.uy*p.uy+p.uz*p.uz);ex=0.;ey=-p.uz/norm;ez=p.uy/norm;}
    double fx=p.uy*ez-p.uz*ey,fy=p.uz*ex-p.ux*ez,fz=p.ux*ey-p.uy*ex;
    double vx=cos(theta)*p.ux+sin(theta)*(cos(az)*ex+sin(az)*fx);
    double vy=cos(theta)*p.uy+sin(theta)*(cos(az)*ey+sin(az)*fy);
    double vz=cos(theta)*p.uz+sin(theta)*(cos(az)*ez+sin(az)*fz);
    double transfer=p.e*4.*m1*m2/((m1+m2)*(m1+m2))*pow(sin(theta/2),2);
    transfer=fmin(transfer,p.e);
    rx=p.ux-vx;ry=p.uy-vy;rz=p.uz-vz;rnorm=sqrt(rx*rx+ry*ry+rz*rz);
    double nx=m1*p.ux+m2*vx,ny=m1*p.uy+m2*vy,nz=m1*p.uz+m2*vz,nn=sqrt(nx*nx+ny*ny+nz*nz);
    p.e=fmax(0.,p.e-transfer);
    if(nn>1e-20) {p.ux=nx/nn;p.uy=ny/nn;p.uz=nz/nn;}
    return transfer;
}
__device__ int layer_at(double z,const double* bounds,int nl) {
    if(z<0.) return -1;
    for(int l=0;l<nl;l++) if(z<bounds[l+1]) return l;
    return nl;
}
__device__ void tally(double* hist,int channel,double z,double value,double total,int bins) {
    int b=(int)(z/total*bins); b=max(0,min(bins-1,b));
    atomicAdd(hist+channel*bins+b,value);
}
__device__ void tally_energy(double* spectra,int band,int ebound,double e,double emax) {
    if(e<=0.0 || emax<=0.0) return;
    int ei=(int)(e/emax*ebound);
    ei=clampi(ei,0,ebound-1);
    atomicAdd(spectra+(size_t)band*ebound+ei,1.0);
}

// records layout (24):
// 0 status, 1-3 stop xyz, 4 Se_ion, 5 Sp_ion, 6 Se_recoil, 7 Sp_recoil,
// 8 escape, 9 unresolved, 10 transport steps, 11 displacements,
// 12 cumulative displacing transfer (not damage energy),
// 13 sputtered, 14 transmitted recoils, 15 recoil_stops, 16 failed, 17 energy_err, 18 id,
// 19 path_length, 20 soft transfer eV, 21 condensed steps, 22 peak stack,
// 23 stack overflow count
#define NREC 24
#define NTRACE 48
#define TPTS 384

extern "C" __global__ void transport(
    int count,int offset,unsigned long long seed,int ns,int nl,int bins,int maxevents,
    double energy,double angle,double cutoff,double impactscale,int cascade,int use_table,
    double lat_max,int use_se_table,
    const double* species,const double* bounds,const double* fractions,const double* densities,
    const double* ls,const double* nodes,const double* weights,
    const double* stab,const double* slog_eps,const double* slog_rho,int ne,int nr,
    const double* se_E,const double* se_G,const double* tau_G,int nse,
    double* records,double* hist,double* tracks,int* trackcounts,
    double* lateral,double* spectra,int latbins,int ebound,double* sputter_elements,double* detail,
    int transport_flags,const double* moments
#ifdef GSRIM_DIAGNOSTICS
    ,double* primary_log
#endif
    ) {
#ifdef GSRIM_ELEMENT_SWEEP
    // Independent homogeneous projects along grid.y. Shared constants
    // (nodes, nse, fractions, bounds and flags) are checked by the host.
    size_t row=blockIdx.y;
    species+=row*ns*5; densities+=row*nl; ls+=row*ns*nl;
    if(use_table==2)stab+=row*PAIR_SIZE*ns*ns;
    se_G+=row*ns*nl*nse; tau_G+=row*ns*nl*nse;
    records+=row*count*NREC; hist+=row*6*bins;
    tracks+=row*NTRACE*TPTS*3; trackcounts+=row*NTRACE;
    lateral+=row*latbins; spectra+=row*3*ebound;
    sputter_elements+=row*ns; detail+=row*(7+2*(ns-1))*bins;
    if(transport_flags & 3) moments+=row*((transport_flags & 8)?6:4)*nse*nl;
#endif
    int id=blockIdx.x*blockDim.x+threadIdx.x; if(id>=count) return;
    unsigned long long base_seed=seed^((unsigned long long)(id+offset)*0xd2b74407b1ce6e93ULL);
    unsigned long long primary_rng=init_seed(base_seed);
    unsigned long long recoil_rng=init_seed(base_seed^0x902ae21bc13ce7a9ULL);
    unsigned long long loss_rng=init_seed(base_seed^0x6a09e667f3bcc909ULL);
    unsigned long long soft_rng=init_seed(base_seed^0xbb67ae8584caa73bULL);
    int peak_stack=0, overflows=0, condensed_steps=0;
    double soft_total=0.;
    bool entering=true;
    double pending=-1.;
    bool previous_dense=false;
    Particle stack[128]; int top=0,events=0,failed=0;
    Particle p={0.,0.,0.,sin(angle),0.,cos(angle),energy,0,1};
    double se_ion=0.,sp_ion=0.,se_rec=0.,sp_rec=0.,escape=0.,unresolved=0.;
    double damage_e=0., path=0.;
    double primary_x=0.,primary_y=0.,primary_z=0.;
    int status=3,displacements=0,sputtered=0,recoil_back=0,recoil_stops=0;
    int traceid=id+offset, nt=0;
#ifdef GSRIM_DIAGNOSTICS
    // One zero-initialized row per history. Observers never advance an RNG or
    // modify Particle. Keep the 24-column transport ABI for uninstrumented runs.
    double* obs=primary_log+id*GSRIM_DIAGNOSTICS;
    obs[0]=traceid;
    double primary_path=0., peak=0., hard_total=0., du=0., du_s=0.;
    int hard_count=0;
#endif
    const double PI=3.141592653589793;
    if(ns<2||ns>16||nl<1||nl>8||bins<1||maxevents<1
       ||(use_se_table && (se_E==0||nse<2))) {
        double* r=records+id*NREC;for(int j=0;j<NREC;j++)r[j]=0.;
        r[0]=3.;r[9]=energy;r[16]=1.;r[18]=traceid;return;
    }
    // Precompute tau at cutoff per species-layer if table mode
    double tau_cutoff_static[16*8];
    int nsl=ns*nl;
    if(use_se_table && se_E!=0 && nsl<=128) {
        for(int i=0;i<nsl;i++) {
            const double* EG=tau_G+(size_t)i*nse;
            // binary search cutoff in se_E
            int lo=0,hi=nse-1;
            while(lo<hi){int mid=(lo+hi)/2; if(se_E[mid]<cutoff) lo=mid+1; else hi=mid;}
            double t0=EG[lo];
            if(lo>0 && se_E[lo]>cutoff) {
                t0=segment_tau(cutoff,se_E[lo-1],se_E[lo],
                               se_G[(size_t)i*nse+lo-1],se_G[(size_t)i*nse+lo],EG[lo-1],EG[lo]);
            }
            tau_cutoff_static[i]=t0;
        }
    }
    while(true) {
        int l=layer_at(p.z,bounds,nl);
        if(!isfinite(p.e)||p.e<0.||!isfinite(p.x)||!isfinite(p.y)||!isfinite(p.z)||p.z<0.||p.z>bounds[nl]
           ||!isfinite(p.ux)||!isfinite(p.uy)||!isfinite(p.uz)) {
            unresolved+=p.e; for(int j=0;j<top;j++) unresolved+=stack[j].e;
            failed=1; break;
        }
        if(p.e<=cutoff) {
            if(p.primary) {
                if(traceid<NTRACE && nt<TPTS) {
                    int t=(traceid*TPTS+nt)*3;tracks[t]=p.x;tracks[t+1]=p.y;tracks[t+2]=p.z;nt++;
                }
                sp_ion+=p.e; status=0; primary_x=p.x;primary_y=p.y;primary_z=p.z;
                tally(hist,0,p.z,1.,bounds[nl],bins);
            } else {
                sp_rec+=p.e; recoil_stops++; tally(hist,4,p.z,1.,bounds[nl],bins);
            }
            tally(hist,2,p.z,p.e,bounds[nl],bins);
            tally(detail,p.primary?2:3,p.z,p.e,bounds[nl],bins);
            if(!p.primary) tally(detail,7+p.s-1,p.z,1.,bounds[nl],bins);
            if(top==0) break; p=stack[--top]; continue;
        }
        if(l<0 || l>=nl) {
            failed=1;unresolved+=p.e;
            for(int j=0;j<top;j++)unresolved+=stack[j].e;
            break;
        }
        // A particle that stopped on the last permitted step is already done.
        // Apply the budget only when another transport step is required.
        if(events>=maxevents) {
            unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
            failed=1;break;
        }
        events++;
        if(p.primary && traceid<NTRACE && nt<TPTS) {
            int t=(traceid*TPTS+nt)*3; tracks[t]=p.x;tracks[t+1]=p.y;tracks[t+2]=p.z;nt++;
        }
        double coeff=ls[p.s*nl+l];
        if(!isfinite(densities[l])||densities[l]<=0.||!isfinite(coeff)||coeff<0.) {
            unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
            failed=1;break;
        }
        unsigned long long& rng=p.primary ? primary_rng : recoil_rng;
        double radius=cbrt(3./(4.*PI*densities[l]))*impactscale;
        double soft_loss=0.,soft_angle=0.,bohr=0.,limit=1e100;
        bool stratified=(transport_flags & (256<<l))!=0;
        bool optical=(transport_flags & 8) && p.primary;
        double soft_integrated=0.,angle_integrated=0.;
        if((transport_flags & 3) && p.primary && !optical) {
            int lo=0, hi=nse-1;
            while(hi-lo>1){int mid=(lo+hi)/2;if(se_E[mid]<p.e)lo=mid;else hi=mid;}
            double f=(p.e-se_E[lo])/(se_E[hi]-se_E[lo]);
            const double* m=moments+4*(l*nse+lo);
            double share=m[0]+f*(m[4]-m[0]);
            bohr=m[3]+f*(m[7]-m[3]);
            if(transport_flags & 4) {
                // Keep the dense-target spacing and explicit large collisions.
                // The weak annulus starts OUTSIDE the expanded hard disk.
                radius*=sqrt(fmax(share,1.));
                soft_loss=m[1]+f*(m[5]-m[1]);
                soft_angle=m[2]+f*(m[6]-m[2]);
                condensed_steps++;
            } else if(share<1.) {
                stratified=false;
                radius*=sqrt(share);
                soft_loss=m[1]+f*(m[5]-m[1]);
                soft_angle=m[2]+f*(m[6]-m[2]);
                // Bound changes in stopping and hard cross section per step.
                const double* sg=se_G+l*nse;
                limit=.005*p.e/(fmax(sg[lo],sg[hi])+soft_loss);
                condensed_steps++;
            }
        }
        // Optional dense amorphous target: one atom per collision cylinder
        // of volume 1/n. Randomise the phase at entry. Hard encounters in
        // condensed steps and non-solids remain a Poisson process.
        double uflight=optical ? 1. : uniform(rng);
        double flight=(stratified ? (entering ? uflight : 1.) : -log(uflight))
                      /(PI*radius*radius*densities[l]);
        entering=false;
        int wall=p.uz>0. ? l+1 : l;
        // A numerical subdivision of an identical medium consumes no
        // free-flight phase and must not draw extra diffusion kicks.
        while(wall>0 && wall<nl && p.uz!=0. && (transport_flags & (65536<<(wall-1)))) {
            wall+=p.uz>0. ? 1 : -1;
        }
        double edge=p.uz!=0. ? (bounds[wall]-p.z)/p.uz : 1e100;
        double olde=p.e, ds=0., stop_path=1e100;
        if(optical) {
            // A material boundary consumes only part of the sampled optical
            // distance. Changing the spacing law starts a new renewal process.
            if(previous_dense!=stratified)pending=-1.;
            previous_dense=stratified;
            double h=pending>=0. ? pending : (stratified ? uniform(rng) : -log(uniform(rng)));
            FlightStep trial;
            if(!optical_flight(se_E,moments+6*l*nse,nse,olde,h,edge,trial)) {
                unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
                failed=1;break;
            }
            ds=trial.distance;p.e=trial.e;
            soft_integrated=trial.soft;angle_integrated=trial.angular;
            stop_path=trial.event==0 ? ds : 1.e100;
            flight=trial.event==1 ? ds : 1.e100;
            if(trial.event==1)radius=sqrt(trial.area/(PI*densities[l]));
            pending=trial.event==2 ? trial.left : (stratified ? 1. : -1.);
            condensed_steps++;
        } else if(use_se_table && se_E!=0) {
            // Optical-depth path integral on Se(E) table for this species-layer
            int base=(p.s*nl+l)*nse;
            const double* EG=se_E;
            double ee=p.e;
            if(!isfinite(EG[0])||!isfinite(EG[nse-1])||ee<EG[0]||ee>EG[nse-1]
               ||cutoff<EG[0]||cutoff>EG[nse-1]) {
                unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
                failed=1;break;
            }
            int lo=0,hi=nse-1;
            while(lo<hi){int mid=(lo+hi)/2; if(EG[mid]<ee) lo=mid+1; else hi=mid;}
            int i1=lo; if(i1<1)i1=1; if(i1>nse-1)i1=nse-1; int i0=i1-1;
            double tau=segment_tau(ee,EG[i0],EG[i1],se_G[base+i0],se_G[base+i1],
                                   tau_G[base+i0],tau_G[base+i1]);
            double tau_c=tau_cutoff_static[p.s*nl+l];
            if(!isfinite(tau)||!isfinite(tau_c)||tau<tau_c
               ||!(tau_G[base+i1]>tau_G[base+i0])) {
                unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
                failed=1;break;
            }
            stop_path=fmax(0.,tau-tau_c);
            ds=fmax(0.,fmin(limit,fmin(flight,fmin(edge,stop_path))));
            // Invert tau: tau_after = tau - ds
            double ta=fmax(tau_c,tau-ds);
            int lo2=0,hi2=nse-1;
            while(lo2<hi2){int mid=(lo2+hi2)/2; if(tau_G[base+mid]<ta) lo2=mid+1; else hi2=mid;}
            int k1=lo2; if(k1<1)k1=1; if(k1>nse-1)k1=nse-1; int k0=k1-1;
            if(!isfinite(tau_G[base+k0])||!isfinite(tau_G[base+k1])
               ||!(tau_G[base+k1]>tau_G[base+k0])) {
                unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
                failed=1;break;
            }
            double next_e=segment_energy(ta,EG[k0],EG[k1],se_G[base+k0],se_G[base+k1],
                                         tau_G[base+k0],tau_G[base+k1]);
            if(!isfinite(next_e)||next_e<0.) {
                unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
                failed=1;break;
            }
            p.e=fmin(olde,next_e);
        } else {
            stop_path=coeff>0. ? 2.*(sqrt(p.e)-sqrt(cutoff))/coeff : 1e100;
            ds=fmax(0.,fmin(limit,fmin(flight,fmin(edge,stop_path))));
            double root=fmax(0.,sqrt(p.e)-.5*coeff*ds);
            p.e=root*root;
        }
        bool stopped_first=stop_path<=flight && stop_path<=edge && stop_path<=limit;
        if(stopped_first)p.e=fmin(p.e,cutoff);
        double midz=p.z+.5*ds*p.uz;
        double dEe=olde-p.e-soft_integrated;
        if(bohr>0. && !stopped_first) {
            double sample=sample_electronic(dEe,bohr*ds,olde,species[1],loss_rng);
            p.e=fmax(0.,olde-sample);
            dEe=olde-p.e;
        }
        if(soft_loss>0. || soft_integrated>0.) {
            double deposited=optical ? soft_integrated : fmin(p.e,soft_loss*ds);
            if(!optical)p.e-=deposited;
            sp_ion+=deposited;soft_total+=deposited;
            tally(hist,2,midz,deposited,bounds[nl],bins);
            tally(hist,5,midz,deposited,bounds[nl],bins);
            tally(detail,2,midz,deposited,bounds[nl],bins);
            tally(detail,4,midz,deposited,bounds[nl],bins);
        }
        if(p.primary) se_ion+=dEe; else se_rec+=dEe;
        path+=ds;
#ifdef GSRIM_DIAGNOSTICS
        if(p.primary)primary_path+=ds;
#endif
        tally(hist,1,midz,dEe,bounds[nl],bins);
        tally(detail,p.primary?0:1,midz,dEe,bounds[nl],bins);
        p.x+=ds*p.ux;p.y+=ds*p.uy;p.z+=ds*p.uz;
        // Resolve a stop exactly on a surface before checking spatial validity.
        bool new_interface=(transport_flags & (8|16))!=0;
        if(new_interface && ds==edge && p.uz!=0.)p.z=bounds[wall];
        if(stopped_first || p.e<=cutoff)continue;
        if(edge<=flight && edge<=limit) {
            double boundary=bounds[wall];
            p.z=boundary;
            double variance=angle_integrated+soft_angle*ds;
            if(new_interface && variance>0.) {
                bool outward=p.uz>0.;
                angular_diffusion(p,variance,soft_rng);
                if((p.uz>0.)!=outward || p.uz==0.) {
                    // The final kick points back into the incident material.
                    // Do not resample the remaining optical path across a fake recrossing.
                    p.z=nextafter(boundary,outward ? -1.7976931348623157e308 : 1.7976931348623157e308);
                    continue;
                }
            }
            bool outer=wall==0 || wall==nl;
            if(outer) {
                double binding=p.primary ? 0. : species[p.s*5+4];
                double normal=p.e*p.uz*p.uz;
                if(normal<=binding) {
                    p.uz=-p.uz;
                    p.z=nextafter(boundary,p.uz>0. ? 1.7976931348623157e308 : -1.7976931348623157e308);
                    continue;
                }
                if(p.primary) sp_ion+=binding; else sp_rec+=binding;
                tally(hist,2,p.z,binding,bounds[nl],bins);
                tally(detail,p.primary?2:3,p.z,binding,bounds[nl],bins);
                p.e-=binding;escape+=p.e;
                if(p.primary) {
                    if(traceid<NTRACE && nt<TPTS) {
                        int t=(traceid*TPTS+nt)*3;tracks[t]=p.x;tracks[t+1]=p.y;tracks[t+2]=p.z;nt++;
                    }
                    status=p.uz<0. ? 1:2;
#ifdef GSRIM_DIAGNOSTICS
                    obs[1]=p.e;obs[2]=p.ux;obs[3]=p.uy;obs[4]=p.uz;
#endif
                    primary_x=p.x;primary_y=p.y;primary_z=p.z;
                    tally_energy(spectra,p.uz<0.?0:1,ebound,p.e,energy);
                } else if(p.uz<0.) {
                    sputtered++;
                    atomicAdd(sputter_elements+p.s,1.0);
                    tally_energy(spectra,2,ebound,p.e,1000.0);
                } else recoil_back++;
                if(top==0) break;p=stack[--top];continue;
            }
            p.z=nextafter(boundary,p.uz>0. ? 1.7976931348623157e308 : -1.7976931348623157e308);
            if(!new_interface)angular_diffusion(p,soft_angle*ds,soft_rng);
            entering=true;
            continue;
        }
        angular_diffusion(p,soft_angle*ds+angle_integrated,soft_rng);
        if(limit<flight)continue;
        int target=sample_target(fractions+l*ns,ns,uniform(rng));
        if(target<1) {
            unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
            failed=1;break;
        }
        double z1=species[p.s*5],z2=species[target*5],m1=species[p.s*5+1],m2=species[target*5+1];
        double a=.88534*.529177210903/(pow(z1,.23)+pow(z2,.23));
        double k=14.3996454784255*z1*z2;
        double ecm=p.e*m2/(m1+m2);
        double b=radius*sqrt(uniform(rng));
        double theta;
        double reduced_energy=ecm*a/k,reduced_impact=b/a;
        if(use_table==3 && p.s==0) {
            const double* tab=stab+PAIR_SIZE*ns*ns+(size_t)(target-1)*ne*nr;
            theta=cached_pair(tab,slog_eps,slog_rho,ne,nr,ecm,b,a,k,stab+PAIR_SIZE*target,nodes,weights);
        } else if(use_table>=2) {
            theta=theta_pair(ecm,b,a,k,stab+PAIR_SIZE*(p.s*ns+target),nodes,weights);
        } else if(use_table==1 && stab!=0 && interior_zbl(slog_eps,slog_rho,ne,nr,reduced_energy,reduced_impact)) {
            theta=theta_table(stab,slog_eps,slog_rho,ne,nr,reduced_energy,reduced_impact);
        } else {
            theta=theta_quadrature(ecm,b,a,k,nodes,weights);
        }
        if(!isfinite(theta)) {
            unresolved+=p.e;for(int j=0;j<top;j++)unresolved+=stack[j].e;
            failed=1;break;
        }
        double az=2.*PI*uniform(rng);
        double rx,ry,rz,rnorm;
#ifdef GSRIM_DIAGNOSTICS
        double incident_e=p.e, incident_uz=p.uz;
#endif
        double transfer=elastic_collision(p,m1,m2,theta,az,rx,ry,rz,rnorm);
#ifdef GSRIM_DIAGNOSTICS
        if(p.primary) {
            hard_count++;
            hard_total+=transfer;
            // A change u_before - u_after contributes (L-s) * change to the
            // axial path deficit. Accumulate the two terms until L is known.
            double change=incident_uz-p.uz;
            du+=change;
            du_s+=primary_path*change;
            if(transfer>peak) {
                peak=transfer;
                obs[8]=peak;obs[9]=p.z;obs[10]=primary_path;
                obs[11]=incident_e;obs[12]=b;obs[13]=z2;obs[14]=theta;
                obs[15]=incident_uz;obs[16]=p.uz;
            }
        }
#endif
        tally(hist,5,p.z,transfer,bounds[nl],bins);
        tally(detail,p.primary?4:5,p.z,transfer,bounds[nl],bins);
        if(transfer>=species[target*5+2]) {
            displacements++;
            damage_e+=transfer;
            tally(hist,3,p.z,1.,bounds[nl],bins);
            if(p.primary) tally(detail,6,p.z,1.,bounds[nl],bins);
            tally(detail,7+(ns-1)+target-1,p.z,1.,bounds[nl],bins);
            double binding=species[target*5+3],re=transfer-binding;
            if(cascade && re>cutoff && rnorm>1e-20) {
                if(p.primary) sp_ion+=binding; else sp_rec+=binding;
                tally(hist,2,p.z,binding,bounds[nl],bins);
                tally(detail,p.primary?2:3,p.z,binding,bounds[nl],bins);
                if(top<128) {
                    Particle recoil={p.x,p.y,p.z,rx/rnorm,ry/rnorm,rz/rnorm,re,target,0};
                    // Defer the more energetic branch. Every additional nested
                    // split now at least halves the active kinetic energy.
                    if(re>p.e)stack[top++]=recoil;
                    else {stack[top++]=p;p=recoil;}
                    peak_stack=max(peak_stack,top);
                } else {unresolved+=re;failed=1;overflows++;}
            } else {
                if(p.primary) sp_ion+=transfer; else sp_rec+=transfer;
                tally(hist,2,p.z,transfer,bounds[nl],bins);
                tally(detail,p.primary?2:3,p.z,transfer,bounds[nl],bins);
            }
        } else {
            if(p.primary) sp_ion+=transfer; else sp_rec+=transfer;
            tally(hist,2,p.z,transfer,bounds[nl],bins);
            tally(detail,p.primary?2:3,p.z,transfer,bounds[nl],bins);
        }
    }
    if(traceid<NTRACE) trackcounts[traceid]=nt;
    if(status==0 && latbins>0 && lat_max>0.) {
        double rad=sqrt(primary_x*primary_x+primary_y*primary_y);
        int rb=clampi((int)(rad/lat_max*latbins),0,latbins-1);
        atomicAdd(lateral+rb,1.0);
    }
    double* r=records+id*NREC;
    r[0]=status;r[1]=primary_x;r[2]=primary_y;r[3]=primary_z;
    r[4]=se_ion;r[5]=sp_ion;r[6]=se_rec;r[7]=sp_rec;
    r[8]=escape;r[9]=unresolved;r[10]=events;r[11]=displacements;r[12]=damage_e;
    r[13]=sputtered;r[14]=recoil_back;r[15]=recoil_stops;r[16]=failed;
    r[17]=fabs(energy-se_ion-sp_ion-se_rec-sp_rec-escape-unresolved);
    r[18]=id+offset;r[19]=path;
    r[20]=soft_total;r[21]=condensed_steps;r[22]=peak_stack;r[23]=overflows;
#ifdef GSRIM_DIAGNOSTICS
    obs[5]=primary_path;obs[6]=hard_count;obs[7]=hard_total;
    obs[17]=primary_path*du-du_s;
#endif
}
