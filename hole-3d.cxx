#include <cmath>
#include <sstream>
#include <fstream>
#include <iostream>

#include <vector>
#include <Eigen/Sparse>

using SparseMatrixType = Eigen::SparseMatrix<double>;
using VectorType = Eigen::VectorXd;
using TripletType = Eigen::Triplet<double>;

using namespace std;
#define DHI 20  // initial payout depth, m
#define DSI 40  // initial hole depth, m
#define DSH 10  // height of the depth slice, m
#define DSN 280 // number of Depth Slices
#define IRN 200 // Number of Radii in Ice

#define HSL DSH // length of surface hose segment
#define HSN DSN // number of surface hose segments

const double hour=3600;
const double L=DSH*0;  // extension of nozzle beyond tabulated depth
const bool only=false; // drill-only, no bulk ice, no hose simulation
const bool dfrm=true;  // calculate deformations
const bool strh=true; // update coordinates after stretch
const double deo=0.05; // m, compression buffer
double dex=0; // max deo needed

struct segment{
  double hose_T;
  double hflo_H; // heat flow through hose (into the water)
  double hole_T;
  double hole_P, hole_R, hole_dR;
  double ice_y[IRN]; // Temperature for thermal calculation (C)
  double ice_t[IRN], ice_u[IRN+1], ice_v[IRN]; // temperature (C), strain: u_{radial,vertical}
  double ice_r[IRN], ice_h[IRN], ice_z[IRN], ice_b[IRN]; // stress (radial, hoop, z, shear rz, Pa)
  double ice_d[IRN]; // deviatory stress, Pa
  int ice_jr; // current hole wall slice
  bool start; // has not been opened yet
};

ostream& operator<<(ostream& out, const segment& a){
  double T0=a.ice_y[0];
  int j0=a.ice_jr;
  out<<a.hose_T<<" "<<(T0<0?T0:a.hole_T)<<" "<<a.hole_R<<" "<<a.ice_u[j0]<<" "<<a.ice_v[j0]<<" "<<a.hole_P<<" "<<a.ice_r[j0];
  return out;
}

class hole{
public:
  const double pi=3.141592654;
  const double xx=1.e-5;

  const double rho_i=917;  // kg/m^3 density of ice
  const double rho_w=982;  // kg/m^3 density of water at 60 C
  const double delta=rho_i/rho_w; // specific volume water over ice
  const double c_i=1950;   // J/(kg C) specific heat of ice
  const double c_w=4170;   // J/(kg C) specific heat of water
  const double c_f=335000; // J/kg heat of fusion of ice

  const double k_i=2.2;    // W/(m C) thermal conductivity of ice
  const double k_w=0.655;  // W/(m C) thermal conductivity of water at 60C (average in 0...100C)
  const double alf=k_i/(rho_i*c_i); // m^2/s alfa in the thermal flow equation
  const double h_w=50;     // W/(m^2 C) convective heat transfer coefficient for still water

  const double L_hose=2900; // total hose length, m
  const double L_surf=200;  // length of open-air hose, m
  double dT_surf=20;   // templerature difference of the outer-inner hose on the surface
  double dT_spool=10;  // templerature difference of the outer-inner hose on the spool

  const double k_hose=only?0:0.26; // W/(m C) thermal conductivity of hose wall
  const double r_inner=0.03175; // m, inner radius of the hose (2.5 in)
  const double r_core=0.047625; // m, outer radius of the hose and drill (3.75 in)
  const double r_step=0.001;    // r step for drill head calculation
  const double Rz=1.e-5; // smallest hole radius
  const double Ry=10.; // radius of the simulated ice around frozen hole
  const double dx=1./(IRN-1);
  const double dr=Ry/(IRN-1);

  double Tinf=-50;    // far-field temperature of ice (-50C)
  double v=2.25/60;   // m/s drill advance speed
  double Vr=1.262e-2; // m^3/s (200 gal/min) water flow rate
  double Ur=Vr;  // average water flow rate
  double dd=DHI; // depth of drill head
  double tt=0;   // time since start

  const double dtt=hour/20; // time-delta (s) between printouts
  const int tti=150;   // depth slice for bulk ice printout
  double ttl=0;  // time of the last printout

  double A;  // m^2 cross-sectional area of the flow region between the hose and hole wall
  double Rh, Dh; // m hydraulic radius and diameter (4A/p)
  double mu; // kg/(m s) dynamic viscosity of water
  double h;  // W/(m^2 C) convective heat transfer coefficient
  double Tw; // C bulk water temperature in the hole
  double Re; // Reynolds number
  double Pr; // Prandtl number

  const double g=9.8; // gravitational constant, m/s^2
  const double Yo=9.25e9; // Young's modulus, Pa
  const double si=0.33;   // Poisson ratio
  const double al=5.5e-6; // Linear expansion coefficient, K^-1
  const double Yt=Yo*al/(1-2*si);
  const double be=al*(1+si)/(1-si);
  const double ga=(1-2*si)/(2*(1-si));
  const double Yp=Yo/(1+si), Ym=Yo/(1-si);
  const double Yb=Yp/(1-2*si);
  const double Ys=Yb*si;
  const double Yq=Yb*(1-si);
  const double dl=si/(1-si);

  double Ttip=80;  // C temperature of water exiting the drill tip
  double Tini=88;  // C temperature of water entering the hose
  int drill=-1; // m depth slice of drill
  int dhole=-1; // m depth slice of hole

  double Ri=0;  // m radius of the hole
  double Ka=0, Ya=0, Ra=r_core+r_step;
  double dD=0, Rs=0, Ks=0;

  double RL;

  segment s[DSN];
  double surf_T[HSN];

  double sq(double x){ // square
    return x*x;
  }

  double ca(double x){ // circle area
    return pi*sq(x);
  }

  double neu(){
    return sq(r_inner)/(2*alf);
  }

  double depth(int i){ // depth of depth slice mid-slice
    return DSI+(i+0.5)*DSH;
  }

  double depth_bottom(int i){ // depth of depth slice bottom
    return DSI+(i+1)*DSH;
  }

  double temp(double x){
    if(only) return Tinf;
    const double data[2][6]={
      // fit to https://icecube.wisc.edu/data-releases/2020/05/south-pole-ice-temperature/
      {0.11022E-05, 0.19325E-02, -0.20837E-01, 0.35285, 2201.3, -63.830},
      // fit to table 3 of doi:10.3189/2014AoG68A033
      {-0.17758E-04, 0.13180E-01, -0.29533E-01, 1.1386, 1361.7, -50.754}
    };
    const double * par = data[0];
    double dx=x-par[4];
    double a=par[1]*par[3];
    double b=(par[1]*par[2]+par[0]*par[3])*dx;
    double c=par[0]*par[2]*dx*dx-1;
    double D=sqrt(fabs(b*b-4*a*c));
    double fit=(-b+D)/(2*a)+par[5];
    if(fit>0) fit=0;
    return fit;
  }

  void chtc(double U, double Tb = 0){ // convective heat transfer coefficient
    mu=1/(27*Tw+500); Dh=2*Rh;
    Pr=1/(0.00493*Tw+0.055);
    Re=fabs(U/A)*rho_w*Dh/mu;

    double nu;
    double mub=1/(27*Tb+500);
    double Ta=(Tw+Tb)/2;
    double mua=1/(27*Ta+500);
    double Pra=1/(0.00493*Ta+0.055);
    double Rea=fabs(U/A)*rho_w*Dh/mua;
    double f8=(1/sq(1.82*log10(Rea)-1.64))/8;
    double DL=Dh/(Dh+RL);

    switch(1){
      // fully developed turbulent flow
    case 1: // Dittus and Boelter
      nu=0.023*pow(Re, 0.8)*pow(Pr, Tw>Tb?0.3:0.4);
      break;
    case 2: // Gnielinski (Pr: 0.5 ... 500; Re: 1.e4 ... 5.e6 and 3000 ... 1.e6)
      nu=(Pr<1.5 ? 0.0214*(pow(Re, 0.8)-100) : 0.012*(pow(Re, 0.87)-280))*pow(Pr, 0.4);
      break;
      // property variations across flow cross-section
    case 3: // Sieder and Tate
      nu=0.027*pow(Re, 0.8)*pow(Pr, 1./3)*pow(mu/mub, 0.14);
      break;
      // near entrance region, flow is not yet developed
    case 4: // Nusselt L/d: 10 ... 400
      nu=0.036*pow(Re, 0.8)*pow(Pr, 1./3)*pow(DL, 0.055);
      break;
    case 5: // Petukhnov (Pr: 0.5 ... 2000; Re: 1.e4 ... 5.e6; mub/mu: 0.8 ... 40)
      nu=f8*Rea*Pra/(1.07+12.7*sqrt(f8)*(pow(Pra, 2./3)-1))*pow(mub/mu, Tw>Tb?0.11:0.25);
      break;
    case 6: // (roughness: 1.e-6 ... 1.e-3; Re: 5000 ...1.e8)
      f8=(1.325/sq(log(1.e-3/3.7)+5.74/pow(Re, 0.9)))/8;
      nu=Re*pow(Pr, 1./3)*f8;
      break;
      // fully developed laminar flow
    case 7: // Hausen
      nu=Re*Pr*DL;
      nu=3.66+0.0668*nu/(1+0.04*pow(nu, 2./3));
      break;
    case 8: // Sieder and Tate (Re*Pr*DL>10)
      nu=1.86*pow(Re*Pr*DL, 1./3)*pow(mub/mu, 0.14);
      break;
    }
    nu*=5.0; // value of 5.0 was fitted to Upgrade strings (or case 6 with 0.1 roughness)
    h=max(h_w, nu*k_w/Dh);
  }

  double glen(double T){ // Glen's Law
    double BT=2.4e-24; // Pa^-3 s^-1, near 0 C
    { // my fit to temperature dependence
      const double bk=8.617333262e-5, Tz=273.15;
      double kt=1/(bk*(Tz+T));
      BT=exp(T>-10?-56.152+0.46397/pow(kt-41.907, 2.4276):-20.5468-0.805838*kt);
    }
    // BT=0; //TODO
    return BT;
  }

  hole(){
    cerr<<"Neumann stability criterion: dt<"<<neu()<<endl;

    for(int i=0; i<DSN; i++){
      s[i].start=true;
      s[i].hose_T=0;
      s[i].hole_T=0;
      s[i].hole_P=0;
      s[i].hole_R=Rz;
      s[i].hole_dR=0;

      Tinf=temp(depth(i));
      for(int j=0; j<IRN; j++){
	s[i].ice_y[j]=Tinf;
	s[i].ice_t[j]=Tinf; s[i].ice_u[j]=0, s[i].ice_v[j]=0;
	s[i].ice_r[j]=0, s[i].ice_h[j]=0, s[i].ice_z[j]=0, s[i].ice_b[j]=0;
	s[i].ice_d[j]=0;
      }

      s[i].ice_u[IRN]=0;
      s[i].ice_jr=JR(0, s[i].ice_u);
    }

    for(int i=0; i<HSN; i++){
      surf_T[i]=Tini;
    }

    {
      char * tmp = getenv("surf");
      if(tmp!=NULL) dT_surf=atof(tmp);

      tmp = getenv("spool");
      if(tmp!=NULL) dT_spool=atof(tmp);

      cerr<<"Surface losses: "<<dT_surf<<" "<<dT_spool<<endl;
    }
  }

  void dri(double dd){
    double c=c_f-c_i*temp(dd);
    for(double dr=r_step, R=r_core+dr, Y=0; Y<dd; R+=dr){
      Tw=(Ttip*Vr-ca(R)*v*delta*c/c_w)/(Vr+delta*ca(R)*v);
      Rh=R-r_core, A=ca(R)-ca(r_core);
      Ur=Vr-v*(ca(R)*(1-delta)-ca(r_core));
      RL=Y;
      chtc(Ur);

      cout<<R<<" "<<Y<<" "<<Tw<<endl;
      double dY=v*rho_i*c/(Tw*h)*dr;
      Y+=dY;
    }
  }

  double rJ(int j, double u[], int k){
    return Ry*sq(j/(double) IRN)-deo+u[max(j, k)];
  }

  int JR(double r, double u[], int k = 0){
    int j=min(IRN-1, (int) floor(sqrt(max(0., r+deo)/Ry)*(IRN)));
    if(strh){
      double uj=u[max(j, k)];
      if(uj<0){
	for(; j<IRN;) if(rJ(++j, u, k)>r) break;
	j--;
      }
      else if(uj>0){
	for(; j>0; j--) if(rJ(j, u, k)<=r) break;
      }
    }
    return j;
  }

  double RJ(int j, double R, double u[], int k){
    return max(R, Ry*sq(j/(double) IRN)-deo+(strh?u[max(j, k)]:0));
  }

  double fRJ(double r[], int k, double R, double R0, double u[]){
    if(k>=IRN) return r[IRN];
    double rl=RJ(k, R0, u, k);
    double rh=RJ(k+1, R0, u, k);
    return rh>rl?(r[k]*(rh-R)+r[k+1]*(R-rl))/(rh-rl):r[k];
  }

  double Rk(int i, int j) { // Radial coordinate of vertex (i, j)
    if(i==0) return RJ(j, s[i].hole_R, s[i].ice_u, s[i].ice_jr);
    else if(0<i && i<DSN){
      int i_up = i - 1;
      int i_dn = i;
      double r_up = RJ(j, s[i_up].hole_R, s[i_up].ice_u, s[i_up].ice_jr);
      double r_dn = RJ(j, s[i_dn].hole_R, s[i_dn].ice_u, s[i_dn].ice_jr);
      return 0.5 * (r_up + r_dn);
    }
    else return max(Rz, Ry*sq(j/(double) IRN)-deo); // no slip at the bottom
  }

  double Zk(int i, int j) { // Vertical depth of vertex (i, j)
    double vz = 0.0;
    if (strh && i < DSN) {
      int j1 = s[i].ice_jr;
      int j_L = max(j1, min(IRN - 1, j - 1));
      int j_R = max(j1, min(IRN - 1, j));
      vz = 0.5 * (s[i].ice_v[j_L] + s[i].ice_v[j_R]);
    }
    return DSI + i * DSH + vz;
  }

  void postFreeze(int i){
    double & R = s[i].hole_R;
    double * y = s[i].ice_y;
    double T[IRN], To=0, ro=0;

    for(int i=0, j=0; i<IRN; i++){
      double ri=i*dr;
      for(; j<IRN; j++){
	double rj=j<IRN-1?R*pow(Ry/R, j*dx):Ry;
	double Tj=j<IRN-1?y[j]:Tinf;

	if(rj>ri || j==IRN-1){
	  T[i]=(To*(rj-ri)+Tj*(ri-ro))/(rj-ro);
	  break;
	}
	else To=Tj, ro=rj;
      }
    }

    for(int i=0; i<IRN; i++) y[i]=T[i];
  }

  struct DualCell {
    double r_c, z_c, area, vol;
    // Edge vectors (dz, -dr) for the 4 faces: 0=Left(U_ij), 1=Right(U_ij+1), 2=Top(V_ij), 3=Bottom(V_i+1j)
    double nz[4], nr[4], r_f[4];
  };

  // Compute exact geometric metrics for quad cell C(i, j) from its 4 corner vertices
  DualCell compute_cell_geom(int i, int j, double (&rk)[DSN+1][IRN+1], double (&zk)[DSN+1][IRN+1]) {
    DualCell c;
    // Vertices: TL=(i,j), TR=(i,j+1), BR=(i+1,j+1), BL=(i+1,j)
    double rTL = rk[i][j],   zTL = zk[i][j];
    double rTR = rk[i][j+1], zTR = zk[i][j+1];
    double rBR = rk[i+1][j+1], zBR = zk[i+1][j+1];
    double rBL = rk[i+1][j], zBL = zk[i+1][j];

    /* // approximation (for no deformations)
    c.r_c =0.25*(rTL+rTR+rBR+rBL);
    c.z_c =0.25*(zTL+zTR+zBR+zBL);
    c.area = 0.5*fabs((rBR-rTL)*(zBL-zTR)-(zBR-zTL)*(rBL-rTR));
    c.vol  = 2.0*M_PI*c.r_c*c.area;
    */

    // Signed area (CCW in r-z plane: BL -> BR -> TR -> TL)
    double cross0 = rBL*zBR - rBR*zBL;
    double cross1 = rBR*zTR - rTR*zBR;
    double cross2 = rTR*zTL - rTL*zTR;
    double cross3 = rTL*zBL - rBL*zTL;
    double signed_A = 0.5 * (cross0 + cross1 + cross2 + cross3);

    c.area = fabs(signed_A);
    if (c.area <= 0.0) {
      cerr << "Zero-area cell at i=" << i << " j=" << j << endl;
      exit(1);
    }
    c.r_c = fabs(((rBL + rBR)*cross0 + (rBR + rTR)*cross1 + (rTR + rTL)*cross2 + (rTL + rBL)*cross3) / (6.0 * signed_A));
    c.vol = 2.0 * M_PI * c.r_c * c.area;

    // Outward normal length vectors (dz, -dr) around perimeter (CCW in r-z plane)
    // Face 0: Left (BL -> TL)
    c.nz[0] = zTL-zBL; c.nr[0] = -(rTL-rBL); c.r_f[0] = 0.5*(rTL+rBL);
    // Face 1: Right (TR -> BR)
    c.nz[1] = zBR-zTR; c.nr[1] = -(rBR-rTR); c.r_f[1] = 0.5*(rTR+rBR);
    // Face 2: Top (TL -> TR)
    c.nz[2] = zTR-zTL; c.nr[2] = -(rTR-rTL); c.r_f[2] = 0.5*(rTL+rTR);
    // Face 3: Bottom (BR -> BL)
    c.nz[3] = zBL-zBR; c.nr[3] = -(rBL-rBR); c.r_f[3] = 0.5*(rBR+rBL);
    return c;
  }

  template <double (segment::*field)[IRN]> inline double avg(int i, int j) const {
    return 0.25 * ((s[i-1].*field)[j-1] + (s[i-1].*field)[j] + (s[i].*field)[j-1]   + (s[i].*field)[j]);
  }

  double avg(double (&x)[DSN+1][IRN+1], int i, int j){
    return 0.25*(x[i-1][j-1]+x[i-1][j]+x[i][j]+x[i][j-1]);
  }

  void run(double dt, double vv, double fl, double rt){
    v=vv;
    Vr=fl*6.30902e-5;
    Tini=rt;
    int n=1;
    while(dt*v>DSH*n) n*=2;
    if(n>1){
      cerr<<"Drill moved "<<(v*dt)<<" m per time step, which is more than simulated depth slice height of "<<DSH<<endl;
      cerr<<"splitting the time step "<<n<<"-fold"<<endl;
    }
    for(int i=0; i<n; i++) run(dt/n);
  }

  void run(double dt){ // run simulation for time duration dt
    if(DSH<v*dt){
      cerr<<"Drill moved "<<(v*dt)<<" m per time step, which is more than simulated depth slice height of "<<DSH<<endl;
      cerr<<"this is currently not supported"<<endl;
      exit(1);
    }
    Ttip=Tini;
    drill=-1;
    for(int i=0; i<HSN; ++i*HSL<L_hose-dd){
      double hflo=2*pi*k_hose*(i*HSL<L_surf?dT_surf:dT_spool)*HSL/(log(r_core/r_inner)*rho_w*c_w);
      double V=ca(r_inner)*HSL;
      Ttip-=(dt*hflo+(Ttip-surf_T[i])*V)/(dt*Vr+V);
      surf_T[i]=Ttip;
    }

    for(int i=0; i<DSN; i++){
      double & hflo = s[i].hflo_H;
      if(depth_bottom(i)<dd){
	hflo=2*pi*k_hose*(s[i].hose_T-s[i].hole_T)*DSH/(log(r_core/r_inner)*rho_w*c_w);
	if(s[i].hose_T==0) s[i].hose_T=Ttip;
	double V=ca(r_inner)*DSH;
	Ttip-=(dt*hflo+(Ttip-s[i].hose_T)*V)/(dt*Vr+V);
	s[i].hose_T=Ttip;
	drill=i;
      }
      else{
	hflo=0;
	s[i].hose_T=0;
      }
    }

    if(drill>dhole){
      dhole=drill;
      Ya=0, Ra=r_core+r_step; dD=0, Rs=0, Ks=0;
      double T0=0;
      int i=dhole;
      if(s[i].start){
	s[i].ice_y[0]=T0;
	s[i].hole_R=Ri; s[i].hole_dR=Ri-Rz; s[i].start=false;
	s[i].hole_T=Ka; if(Ka<=0) cerr<<"Ka="<<Ka<<" Ri="<<Ri<<" tt="<<tt<<" dd="<<dd<<endl;
      }
    }

    tt+=dt; dd+=v*dt; Ur=Vr;
    double ttt=floor(tt/dtt)*dtt;

    bool af=false;
    if(ttt>ttl){
      ttl=ttt;
      af=true;
    }

    if(dhole==drill){ // simulation above the drill head until the next depth bin
      double d=dd-depth_bottom(drill)+L, c=c_f-c_i*temp(dd);

      if(v>0 && d>Ya){
	Ri=0; Ka=0; Tw=Ttip;
	double & R = Ra, & Y = Ya;
	for(double dr=r_step; Y<d; R+=dr){
	  Tw=(Ttip*Vr-ca(R)*v*delta*c/c_w)/(Vr+delta*ca(R)*v);
	  Rh=R-r_core, A=ca(R)-ca(r_core);
	  Ur=Vr-v*(ca(R)*(1-delta)-ca(r_core));
	  RL=Y;
	  chtc(Ur);

	  double dY, Yf;
	  if(Tw>0){
	    const double rate=v*rho_i*c/(Tw*h);
	    dY=rate*dr, Yf=Y+dY;
	    if(Yf>d){
	      Yf=d, dY=d-Y;
	      dr=dY/rate;
	    }
	  }
	  else{
	    Yf=d, dY=d-Y;
	    dr=0;
	  }
	  if(Yf>d-DSH){
	    double dYb=Yf-max(d-DSH, Y); // min(dY, d-Y)
	    Ks+=A*dYb*Tw;
	    Rs+=A*dYb;
	    dD+=dYb;
	  }
	  Y=Yf;
	}
	if(dD>0){
	  Ka=Ks/Rs;
	  Ri=sqrt(Rs/(pi*dD)+sq(r_core));
	  Ttip=Ka;
	}
	if(Ka<0) cerr<<"Ka="<<Ka<<" v="<<v<<" tt="<<tt<<" dd="<<dd<<endl;
      }
    }

    double U=0; // water flow rate between cells: up(positive) or down(negative)
    for(int i=dhole; i>=0; i--){
      double & R = s[i].hole_R, dR=0; // s[i].hole_dR=0;
      Rh=R, A=ca(R); if(i<=drill) Rh-=r_core, A-=ca(r_core);

      double Ua=U*s[U>0?i+1:i].hole_T;
      if(i==drill) U+=Ur, Ua+=Ur*Ttip;

      double Vol=A*DSH+U*dt;
      if(Vol<0) cerr<<"Vol="<<Vol<<" is negative tt="<<tt<<" dd="<<dd<<endl;
      Tw=(s[i].hole_T*A*DSH+Ua*dt)/Vol;
      RL=(dhole+0.5-i)*DSH;
      chtc(U);

      double Qice=h*Tw, Rt=0;
      Tinf=temp(depth(i));

      if(only){
	Rt=Qice/(rho_i*(c_f+(Qice>0?-c_i*Tinf:c_w*Tw)));
	R+=dR=Rt*dt;
	s[i].hole_dR+=dR;
	if(R<Rz) R=Rz;
      }
      else{
	double * y = s[i].ice_y;
	double R0=R, dt1=0, dt2=dt;

	if(R>Rz){
	  dt1=dt, dt2=0;

	  double dydx=(4*y[1]-3*y[0]-y[2])/(2*dx);
	  double dTdr=dydx/(R*log(Ry/R));
	  double Qnet=Qice+k_i*dTdr;

	  if(Qnet>0){
	    double a=(rho_i*c_i/2)*dTdr, b=rho_i*c_f, c=Qnet*dt;
	    double D=b*b-4*a*c;
	    double dr=D<0?c/b:(b-sqrt(D))/(2*a);
	    Rt=dr/dt;
	  }
	  else{
	    Rt=Qnet/(rho_i*(c_f+c_w*Tw));
	    double dtx=(sq(Rz)-sq(R))/(2*R*Rt);
	    double aux=Rt*dt/R;
	    if(dt<dtx){
	      if(fabs(aux)>xx) Rt=R*(sqrt(1+2*aux)-1)/dt;
	    }
	    else{
	      Rt=(Rz-R)/dtx;
	      dt1=dtx, dt2=dt-dtx;
	    }
	  }

	  if(dt1>0){
	    // substitution [R ... inf] --> [0, 1], trade dT/dx for y term): x=1-R/r; y=T/sqrt(r)
	    // Crank-Nicolson method (average of both time end points), solution by Thomas algorithm

	    double RR=R+Rt*dt1/2;
	    double A[IRN-1], B[IRN-1];
	    A[0]=0; B[0]=y[0];

	    { // x=log(r/R)/log(Ry/R); y=T
	      double LL=log(Ry/RR);
	      double q=alf*dt1/sq(LL*dx), p=dt1*Rt/(4*RR*LL*dx);
	      for(int j=1; j<IRN-1; j++){
		double xi=j*dx, ri=RR*exp(LL*xi);
		double a=q/(2*sq(ri))-p*(1-xi); // -A[j]
		double b=1+q/sq(ri); // B[j]
		double c=q/(2*sq(ri))+p*(1-xi); // -C[j]
		double d=b-a*A[j-1];
		A[j]=c/d;
		B[j]=(a*y[j-1]+(2-b)*y[j]+c*y[j+1]+a*B[j-1])/d;
	      }
	    }

	    for(int j=IRN-2; j>0; j--) y[j]=B[j]+A[j]*y[j+1];

	    R+=dR=Rt*dt1;
	    s[i].hole_dR+=dR;
	  }
	  if(R<Rz || dt2>0) R=Rz;

	  if(R==Rz){
	    bool verbose=false;

	    if(verbose){
	      cerr<<"A "<<R<<endl;
	      for(int i=0; i<IRN-1; i++){
		double ri=R*pow(Ry/R, i*dx), Ti=y[i];
		cerr<<ri<<" "<<Ti<<endl;
	      }
	    }

	    postFreeze(i);

	    if(verbose){
	      cerr<<"B "<<R<<endl;
	      for(int i=0; i<IRN; i++){
		double ri=i*dr, Ti=y[i];
		cerr<<ri<<" "<<Ti<<endl;
	      }
	    }
	  }
	}

	if(R==Rz){
	  // y=T
	  double A[IRN-1], B[IRN-1];
	  double q=alf*dt2/sq(dr);
	  // y[IRN-1]=Tinf;

	  {
	    double b=1+2*q;
	    A[0]=2*q/b;
	    B[0]=((1-2*q)*y[0]+2*q*y[1])/b;
	  }

	  for(int j=1; j<IRN-1; j++){
	    double a=q*(1-1./(2*j))/2;
	    double b=1+q;
	    double c=q*(1+1./(2*j))/2;
	    double d=b-a*A[j-1];
	    A[j]=c/d;
	    B[j]=(a*y[j-1]+(2-b)*y[j]+c*y[j+1]+a*B[j-1])/d;
	  }

	  for(int j=IRN-2; j>=0; j--) y[j]=B[j]+A[j]*y[j+1];
	}
      }

      if(R>Rz){
	double WA=2*pi*R*DSH;
	U-=(1-delta)*WA*Rt;
	double dU=U<0&&i>0?-U*dt:0;
	Tw=Tw*Vol+dt*(s[i].hflo_H-WA*Qice/(rho_w*c_w))-(U<0&&i>0?U*s[i-1].hole_T*dt:0);
	Tw/=Vol+dt*WA*Rt*delta-(U<0&&i>0?U*dt:0);
	if(Tw<0) cerr<<"Tw="<<Tw<<" U="<<U<<" tt="<<tt<<" dd="<<dd<<endl;
	if(Tw<xx) Tw=0;
      }
      else Tw=0, U=0;
      s[i].hole_T=Tw;
    }

    if(dfrm){
      double dT[DSN][IRN]={0}, cr[DSN][IRN]={0}, ch[DSN][IRN]={0}, cz[DSN][IRN]={0}, cb[DSN+1][IRN+1]={0};
      double du[DSN][IRN+1]={0}, dv[DSN][IRN]={0};

      for(int i=0; i<DSN; i++){
	double & R = s[i].hole_R, dR=s[i].hole_dR;
	double * y = s[i].ice_y;
	double R0=R-dR, T0=0;

	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * b = s[i].ice_b;
	double * d = s[i].ice_d;

	double * u = s[i].ice_u;
	double * v = s[i].ice_v;
	double * t = s[i].ice_t;
	double T[IRN];

	int j0=s[i].ice_jr, j1=JR(R, u, j0); s[i].ice_jr=j1;

	double Tn=0, rn=0, To=T0, ro=R>Rz?R:0;
	if(i<=dhole){
	  for(int k=j1, j=1; k<IRN; k++){
	    double rk=RJ(k+1, R, u, j0);
	    for(; j<IRN; j++){
	      double rj, Tj;
	      if(j<IRN-1){
		rj=R>Rz?R*pow(Ry/R, j*dx):j*dx*Ry;
		Tj=y[j];
	      }
	      else rj=Ry, Tj=Tinf;

	      if(rj>rk || j==IRN-1){
		double Tk=rj>ro?(To*(rj-rk)+Tj*(rk-ro))/(rj-ro):Tj;
		Tn+=(To*(ro+2*rk)+Tk*(2*ro+rk))*(rk-ro)/6;
		rn+=(rk+ro)*(rk-ro)/2;
		T[k]=rn>0?Tn/rn:Tk; To=Tk, ro=rk;
		Tn=(To*(ro+2*rj)+Tj*(2*ro+rj))*(rj-ro)/6;
		rn=(rj+ro)*(rj-ro)/2;
		break;
	      }
	      else{
		Tn+=(To*(ro+2*rj)+Tj*(2*ro+rj))*(rj-ro)/6;
		rn+=(rj+ro)*(rj-ro)/2;
		To=Tj, ro=rj;
	      }
	    }
	  }

	  {
	    if(R>R0){
	      u[j1]=fRJ(u, j1, R, R0, u);
	      if(j1>j0){
		for(int j=j0; j<j1; j++){
		  u[j]=0, v[j]=0, r[j]=0, h[j]=0, z[j]=0, d[j]=0, t[j]=T0;
		}
		// zero newly exposed shear vertices (j0 < j <= j1) on top & bottom of layer i
		for(int j=j0+1; j<=j1; j++){
		  b[j]=0;
		  if(i<DSN-1) s[i+1].ice_b[j]=0;
		}
	      }
	    }
	    else if(R<R0){
	      double P0=-s[i].hole_P;

	      double Rn=RJ(j0, R, u, j0);
	      double R1=RJ(j0+1, R0, u, j0);
	      double den=sq(R1)-sq(Rn); if(den<=0) cerr<<"Big issue"<<endl;
	      double f1=(sq(R0)-sq(Rn))/den, f2=(sq(R1)-sq(R0))/den;

	      double u0=u[j0], v0=v[j0];
	      for(int j=j1; j<j0; j++){
		u[j]=u0, v[j]=v0, r[j]=P0, h[j]=P0, z[j]=P0, b[j]=0, d[j]=0, t[j]=T0;
		if(i<DSN-1) s[i+1].ice_b[j]=0;
	      }

	      r[j0]=f1*P0+f2*r[j0];
	      h[j0]=f1*P0+f2*h[j0];
	      z[j0]=f1*P0+f2*z[j0];
	      b[j0]=0; if(i<DSN-1) s[i+1].ice_b[j0]=0;
	      d[j0]=0;
	      t[j0]=f1*T0+f2*t[j0];
	    }
	  }

	  for(int j=j1; j<IRN; j++) dT[i][j]=T[j]-t[j], t[j]=T[j];
	}
      }

      for(int i=0; i<DSN; i++){
	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * d = s[i].ice_d;
	double * t = s[i].ice_t;

	for(int j=s[i].ice_jr; j<IRN; j++){
	  double p=(r[j]+z[j]+h[j])/3;
	  double sr=r[j]-p, sh=h[j]-p, sz=z[j]-p, sb=s[i].ice_b[j];
	  if(i+1<DSN){ sb+=s[i+1].ice_b[j]; if(j+1<IRN) sb+=s[i+1].ice_b[j+1]; }
	  if(j+1<IRN) sb+=s[i].ice_b[j+1]; sb/=4;

	  double se=1.5*(sq(sr)+sq(sh)+sq(sz))+3*sq(sb);
	  d[j]=sqrt(se); // True von Mises effective stress

	  double gl=1.5*glen(t[j])*se*dt;
	  gl/=(1+Yp*gl); // dt-relaxation

	  cr[i][j]=gl*sr;
	  ch[i][j]=gl*sh;
	  cz[i][j]=gl*sz;
	}
      }

      for(int i=1; i<DSN; i++){
	for(int j=max(s[i-1].ice_jr, s[i].ice_jr)+1; j<IRN; j++){
	  // At active interior vertex (i, j):
	  double rv=avg<&segment::ice_r>(i, j);
	  double hv=avg<&segment::ice_h>(i, j);
	  double zv=avg<&segment::ice_z>(i, j);
	  double tv=avg<&segment::ice_t>(i, j);

	  double p=(rv+hv+zv)/3;
	  double sr=rv-p, sh=hv-p, sz=zv-p, sb=s[i].ice_b[j];

	  // Von Mises effective stress squared (sigma_e^2) at vertex (i, j)
	  double se=1.5*(sq(sr)+sq(sh)+sq(sz))+3*sq(sb);

	  double gl=1.5*glen(tv)*se*dt;
	  gl/=(1+Yp*gl); // dt-relaxation

	  cb[i][j]=gl*sb;
	}
      }

      double rk[DSN+1][IRN+1], zk[DSN+1][IRN+1];
      for(int i=0; i<=DSN; i++) for(int j=0; j<=IRN; j++) rk[i][j]=Rk(i, j), zk[i][j]=Zk(i, j);

      // normal stresses r, h, z and creep strains cr, ch, cz sit at cell centers (i+0.5, j+0.5)
      //  radial  displacement u: on  vertical  cell faces (i+0.5, j)
      // vertical displacement v: on horizontal cell faces (i, j+0.5)
      //  sheer stress b and creep cb: on cell corners (i, j)
      // bottom is fixed, so assume: v[DSN]=0 (not stored anywhere)

      // Global DOF indexing:
      // U(i, j) on vertical faces:   0 <= i < DSN,   0 <= j <= IRN  -> index = i*(IRN+1) + j
      // V(i, j) on horizontal faces: 0 <= i <= DSN,  0 <= j < IRN   -> index = offset_V + i*IRN + j

      // 1. Identify connected trapped water pockets (i = 0 is open to surface, so top pocket is never trapped)
      int cells[DSN], num_P=0; fill_n(cells, DSN, -1);
      for(int i=1; i<=dhole; i++){
	if(s[i].hole_R>Rz){
	  if(s[i-1].hole_R<=Rz) num_P++; // Starts a new isolated pocket below an ice plug
	  cells[i]=num_P-1;
	}
      }

      const int num_U=DSN*(IRN+1), num_V=(DSN+1)*IRN, N_DOF=num_U+num_V+num_P;
      auto idxU = [&](int i, int j) { return i*(IRN+1)+j; };
      auto idxV = [&](int i, int j) { return num_U+i*IRN+j; };
      auto idxP = [&](int i) { if(cells[i]<0){ cerr<<"no good: "<<i<<endl; exit(1); } return num_U+num_V+cells[i]; };

      bool fixt=false; // fixed v at top layer (true) or fixed r=-P_top (false)
      bool fixb=true;  // fixed u at last layer (no slip): bottom (true) or mid-layer (false) 

      // Persistent solver & geometry cache across time steps
      static Eigen::SimplicialLDLT<SparseMatrixType> solver;
      static double rk_cached[DSN][IRN];
      static int jr_cached[DSN];
      static int cells_cached[DSN];
      static uint steps_since_build = -1U;

      bool reba = (steps_since_build >= 100);
      if (!reba) {
	for (int i = 0; i < DSN; i++) {
	  int j1 = s[i].ice_jr;
	  if (j1 != jr_cached[i] || cells[i] != cells_cached[i]) {
	    reba = true;
	    break;
	  }
	  double dr_local = rk[i][j1 + 1] - rk[i][j1];
	  if (std::abs(rk[i][j1] - rk_cached[i][j1]) > 0.05 * dr_local) {
	    reba = true;
	    break;
	  }
	}
      }
      // reba=true;

      vector<TripletType> triplets;
      if (reba) triplets.reserve(N_DOF * 12);
      VectorType b = VectorType::Zero(N_DOF);

      // Inside your cell and vertex loops, wrap ONLY triplets.push_back(...) in if (reba) { ... }
      // Always populate b[...] on every step!

      static DualCell dualcs[DSN][IRN];

      for(int i=0; i<DSN; i++){
	for(int j=s[i].ice_jr; j<IRN; j++){
	  if(reba) dualcs[i][j] = compute_cell_geom(i, j, rk, zk);
	  DualCell & c = dualcs[i][j];
	  double invA = 1.0/c.area;

	  // 8 local DOFs for cell (i,j):
	  // 0: U(i,j), 1: U(i,j+1), 2: V(i,j), 3: V(i+1,j)  [primary normal faces]
	  // 4: U(i-1,j), 5: U(i+1,j), 6: V(i,j-1), 7: V(i,j+1) [neighbor faces for tilted shear]
	  int dof[4] = { idxU(i, j), idxU(i, j+1), idxV(i, j), idxV(i+1, j) };

	  // Normal strain-displacement row vectors B_r, B_h, B_z (4 primary DOFs)
	  // eps_rr = du_r/dr, eps_hh = u_r / r_c, eps_zz = du_z/dz
	  double Br[4] = { // approximation, using only U(i,) on horizontal boundaries
	    (c.nz[0] + 0.5*(c.nz[2] + c.nz[3])) * invA, // acts on U(i, j)
	    (c.nz[1] + 0.5*(c.nz[2] + c.nz[3])) * invA, // acts on U(i, j+1)
	    0.0,                                        // V(i, j) does not enter eps_rr
	    0.0                                         // V(i+1, j) does not enter eps_rr
	  };
	  double Bh[4] = { 0.5/c.r_c, 0.5/c.r_c, 0.0, 0.0 };
	  double Bz[4] = { // approximation, using only V(,j) on vertical boundaries
	    0.0,                                        // U(i, j) does not enter eps_zz
	    0.0,                                        // U(i, j+1) does not enter eps_zz
	    (c.nr[2] + 0.5*(c.nr[0] + c.nr[1])) * invA, // acts on V(i, j)
	    (c.nr[3] + 0.5*(c.nr[0] + c.nr[1])) * invA  // acts on V(i+1, j)
	  };

	  // Constitutive matrix D for normal components (r, h, z):  D_ii = Yq, D_ij = Ys
	  double D[3][3] = { { Yq, Ys, Ys }, { Ys, Yq, Ys }, { Ys, Ys, Yq } };

	  // Stiffness K_loc = B^T * D * B * vol  (automatically symmetric!)
	  for (int a = 0; a < 4; ++a) {
	    double Ba[3] = { Br[a], Bh[a], Bz[a] };
	    if (reba) for (int b_idx = 0; b_idx < 4; ++b_idx) {
	      double Bb[3] = { Br[b_idx], Bh[b_idx], Bz[b_idx] };
	      double val = 0.0;
	      for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) val += Ba[p]*D[p][q]*Bb[q];
	      if (val != 0.0) triplets.push_back(TripletType(dof[a], dof[b_idx], val*c.vol));
	    }

	    // 1. Existing internal stress residual: -B^T * sigma^n * vol
	    double f_exist = Ba[0]*s[i].ice_r[j] + Ba[1]*s[i].ice_h[j] + Ba[2]*s[i].ice_z[j];

	    // Thermal + Creep RHS force: B^T * sigma_inelastic * vol
	    // Note: sigma_inelastic = Yt * dT + Yp * creep
	    double f_inel = (Ba[0]+Ba[1]+Ba[2])*(Yt*dT[i][j])+Yp*(Ba[0]*cr[i][j]+Ba[1]*ch[i][j]+Ba[2]*cz[i][j]);
	    b[dof[a]] += (f_inel-f_exist)*c.vol;
	  }

	  // Apply borehole/top water pressure -P directly on exposed faces of this cell!
	  // Left face U(i,j) exposed to water hole:
	  if (j == s[i].ice_jr && s[i].hole_R > Rz) {
	    double P_wall = s[i].hole_P; // Total water pressure
	    double area_face = 2.0*M_PI*c.r_f[0]*fabs(c.nz[0]);
	    // Outward normal of ice points left (-r), so pressure pushes right (+r): +P_wall * area
	    b[idxU(i, j)] += P_wall*area_face;
	    if (reba) if(cells[i]>=0){
	      int p_dof=idxP(i);
	      triplets.push_back(TripletType(idxU(i, j), p_dof, -area_face));
	      triplets.push_back(TripletType(p_dof, idxU(i, j), -area_face));
	    }
	  }
	  // Top face V(i,j) exposed to surface or stepped water shelf:
	  if ((i==0 && !fixt) || (i>0 && j<s[i-1].ice_jr)) {
	    double P_top = i>0?s[i-1].hole_P:0.0;
	    double area_face = 2.0*M_PI*c.r_f[2]*fabs(c.nr[2]);
	    // If cell (i-1, j) just melted on this step, unload_z[i-1][j] releases its old vertical stress
	    // Outward normal of ice points up (-z), so pressure pushes down (+z): +P_top * area
	    b[idxV(i, j)] += P_top*area_face;
	    if (reba) if(i>0 && cells[i-1]>=0){
	      int p_dof=idxP(i-1);
	      triplets.push_back(TripletType(idxV(i, j), p_dof, -area_face));
	      triplets.push_back(TripletType(p_dof, idxV(i, j), -area_face));
	    }
	  }
	  // Bottom overhang face V(i+1,j) exposed to water below:
	  if (i+1 < DSN && j < s[i+1].ice_jr) {
	    double P_bot = s[i+1].hole_P;
	    double area_face = 2.0*M_PI*c.r_f[3]*fabs(c.nr[3]);
	    b[idxV(i+1, j)] -= P_bot*area_face;
	    if (reba) if(cells[i+1]>=0){
	      int p_dof=idxP(i+1);
	      triplets.push_back(TripletType(idxV(i+1, j), p_dof, area_face));
	      triplets.push_back(TripletType(p_dof, idxV(i+1, j), area_face));
	    }
	  }
	}

	if (cells[i] >= 0) {
	  int p_dof = idxP(i);
	  double R = s[i].hole_R;
	  double dR = s[i].hole_dR;
	  double R0 = R - dR;

	  double delta=916.7/999.84; // at 0 C
	  double eta=1/delta-1; // Volumetric expansion factor of freezing water (~9%)
	  if (reba) {
	    double Kw=1.96e9-7.15*min(0., s[i].hole_P); // Bulk modulus of liquid water, Pa (Tait's Equation)

	    double A_water = ca(R) - (i <= drill ? ca(r_core) : 0.0); // ideally drill is withdrawn before any freezing
	    double V_water = max(A_water * DSH, 1e-12);

	    // Negative diagonal (-V_water / Kw) preserves exact saddle-point symmetry
	    triplets.push_back(TripletType(p_dof, p_dof, -V_water / Kw));
	  }

	  // Freezing volume expansion source (dR < 0 during freezing -> positive overpressure dP > 0)
	  // Multiplied by -1 to match the -V_water/Kw sign convention:
	  double dV_freeze = -eta * 2.0 * M_PI * (R0 + 0.5 * dR) * dR * DSH;
	  b[p_dof] -= dV_freeze;
	}

	{
	  int dof_out = idxU(i, IRN);
	  double r_face = 0.5*(rk[i][IRN]+rk[i+1][IRN]);
	  double dz_face = fabs(zk[i+1][IRN]-zk[i][IRN]);
	  double area_face = 2.0*M_PI*r_face*dz_face;

	  // Outward normal is +r, so sigma_rr = -Yp * u_r / r adds positive diagonal stiffness
	  if (reba) triplets.push_back(TripletType(dof_out, dof_out, (Yp/r_face)*area_face));
	  // Balance existing radial stress and existing radial displacement at the outer wall
	  b[dof_out] -= Yp * (s[i].ice_u[IRN] / r_face) * area_face;
	}
      }

      if (reba) if(fixb){
	// Bottom bed radial no-slip traction at i = DSN (u_r = 0 at z_bed)
	// Applies to interior vertical faces j1 < j < IRN (or j1 <= j <= IRN if hole is open at bed)
	int j_start = (s[DSN-1].hole_R > Rz) ? s[DSN-1].ice_jr : s[DSN-1].ice_jr + 1;
	for (int j = j_start; j <= IRN; ++j) {
	  int dof_u = idxU(DSN - 1, j);
    
	  // Radial span of U(DSN-1, j)'s dual control volume (from cell center j-1 to cell center j)
	  double r_left  = (j > s[DSN-1].ice_jr) ? 0.5 * (rk[DSN-1][j-1] + rk[DSN-1][j]) : rk[DSN-1][j];
	  double r_right = (j < IRN)             ? 0.5 * (rk[DSN-1][j] + rk[DSN-1][j+1]) : rk[DSN-1][j];
	  double area_bed = M_PI * (sq(r_right) - sq(r_left));

	  double dz_bot = fabs(zk[DSN][j] - zk[DSN-1][j]);
    
	  // Adds positive symmetric stiffness (Yp / dz_bot) * area_bed to diagonal
	  triplets.push_back(TripletType(dof_u, dof_u, (Yp / dz_bot) * area_bed));
	}
      }

      // Unified Vertex Shear Assembly: handles 1, 2, 3, and 4 active quadrants at every vertex (i, j)
      double G = 0.5 * Yp;

      for (int i = 0; i <= DSN; ++i) {
	// Skip top/bottom outer faces if fixed (or keep i=0 when !fixt)
	if (i == 0 && fixt) continue;
	if (i == DSN) continue; // bottom bed handled by fixb / V(DSN,j)=0

	for (int j = 1; j < IRN; ++j) {
	  // Check which of the 4 quadrants around vertex (i, j) are active solid ice:
	  bool act[4] = {
	    (i > 0   && j - 1 >= s[i-1].ice_jr), // 0: Top-Left     cell (i-1, j-1)
	    (i > 0   && j     >= s[i-1].ice_jr), // 1: Top-Right    cell (i-1, j)
	    (i < DSN && j - 1 >= s[i].ice_jr),   // 2: Bottom-Left  cell (i,   j-1)
	    (i < DSN && j     >= s[i].ice_jr)    // 3: Bottom-Right cell (i,   j)
	  };

	  int n_act = act[0] + act[1] + act[2] + act[3];
	  if (n_act == 0) continue; // Pure water vertex

	  // Build dual control volume polygon around vertex (i, j) using cell centers where active,
	  // and face/vertex midpoints where a quadrant is water:
	  // Corner points of the dual control volume around (i, j):
	  double r_tl = act[0] ? avg(rk, i, j)   : 0.5 * (rk[i][j] + (i > 0 ? rk[i-1][j] : rk[i][j]));
	  double z_tl = act[0] ? avg(zk, i, j)   : 0.5 * (zk[i][j] + (i > 0 ? zk[i-1][j] : zk[i][j]));

	  double r_tr = act[1] ? avg(rk, i, j+1) : 0.5 * (rk[i][j] + (i > 0 ? rk[i-1][j] : rk[i][j]));
	  double z_tr = act[1] ? avg(zk, i, j+1) : 0.5 * (zk[i][j] + (i > 0 ? zk[i-1][j] : zk[i][j]));

	  double r_br = act[3] ? avg(rk, i+1, j+1) : 0.5 * (rk[i][j] + (i < DSN ? rk[i+1][j] : rk[i][j]));
	  double z_br = act[3] ? avg(zk, i+1, j+1) : 0.5 * (zk[i][j] + (i < DSN ? zk[i+1][j] : zk[i][j]));

	  double r_bl = act[2] ? avg(rk, i+1, j) : 0.5 * (rk[i][j] + (i < DSN ? rk[i+1][j] : rk[i][j]));
	  double z_bl = act[2] ? avg(zk, i+1, j) : 0.5 * (zk[i][j] + (i < DSN ? zk[i+1][j] : zk[i][j]));

	  // Sum exact area and volume over the active quadrants only
	  double area_act = 0.0;
	  double rV = rk[i][j], zV = zk[i][j];
	  if (act[0]) area_act += 0.5 * fabs((r_tl - rV)*(0.5*(zV+zk[i][j-1]) - 0.5*(zV+zk[i-1][j]))
					     - (z_tl - zV)*(0.5*(rV+rk[i][j-1]) - 0.5*(rV+rk[i-1][j])));
	  if (act[1]) area_act += 0.5 * fabs((r_tr - rV)*(0.5*(zV+zk[i-1][j]) - 0.5*(zV+zk[i][j+1]))
					     - (z_tr - zV)*(0.5*(rV+rk[i-1][j]) - 0.5*(rV+rk[i][j+1])));
	  if (act[3]) area_act += 0.5 * fabs((r_br - rV)*(0.5*(zV+zk[i][j+1]) - 0.5*(zV+zk[i+1][j]))
					     - (z_br - zV)*(0.5*(rV+rk[i][j+1]) - 0.5*(rV+rk[i+1][j])));
	  if (act[2]) area_act += 0.5 * fabs((r_bl - rV)*(0.5*(zV+zk[i+1][j]) - 0.5*(zV+zk[i][j-1]))
					     - (z_bl - zV)*(0.5*(rV+rk[i+1][j]) - 0.5*(rV+rk[i][j-1])));

	  if (area_act <= 0.0) continue;
	  double vol_dual = 2.0 * M_PI * rV * area_act;

	  // Compute du_r/dz from active U faces (U(i-1,j) above, U(i,j) below)
	  // and du_z/dr from active V faces (V(i,j-1) left, V(i,j) right)
	  bool has_U_top = (act[0] || act[1]);
	  bool has_U_bot = (act[2] || act[3]);
	  bool has_V_L   = (act[0] || act[2]);
	  bool has_V_R   = (act[1] || act[3]);

	  // Only include derivative terms where both sides of that derivative exist in active ice!
	  // (If only one side exists, e.g., a horizontal shelf where U_top is missing, du_r/dz = 0
	  // because sigma_rz = 0 on the free horizontal surface, while du_z/dr still couples V_L and V_R!)
	  double B_rz[4] = { 0.0, 0.0, 0.0, 0.0 };
	  int sdof[4] = {
	    has_U_top ? idxU(i-1, j) : 0,
	    has_U_bot ? idxU(i,   j) : 0,
	    has_V_L   ? idxV(i, j-1) : 0,
	    has_V_R   ? idxV(i,   j) : 0
	  };

	  if (has_U_top && has_U_bot) {
	    double dz_u = 0.5 * fabs(zk[i+1][j] - zk[i-1][j]);
	    if (dz_u > 0.0) { B_rz[0] = -1.0 / dz_u; B_rz[1] = 1.0 / dz_u; }
	  }
	  if (has_V_L && has_V_R) {
	    double r_left  = 0.5 * (rk[i][j-1] + rk[i][j]);
	    double r_right = 0.5 * (rk[i][j]   + rk[i][j+1]);
	    double dr_v = r_right - r_left;
	    if (dr_v > 0.0) { B_rz[2] = -1.0 / dr_v; B_rz[3] = 1.0 / dr_v; }
	  }

	  // Assemble symmetric stiffness + creep/stress residual
	  for (int a = 0; a < 4; ++a) {
	    if (B_rz[a] == 0.0) continue;
	    if (reba) for (int b_idx = 0; b_idx < 4; ++b_idx) {
	      if (B_rz[b_idx] == 0.0) continue;
	      triplets.push_back(TripletType(sdof[a], sdof[b_idx], G * B_rz[a] * B_rz[b_idx] * vol_dual));
	    }
	    // Only apply stored vertex shear stress/creep on fully internal vertices (n_act == 4),
	    // since boundary vertices have zero shear traction (b = 0, cb = 0)
	    if (n_act == 4) {
	      b[sdof[a]] += B_rz[a] * (Yp * cb[i][j] - s[i].ice_b[j]) * vol_dual;
	    }
	  }
	}
      }

      static vector<bool> fixed;
      if (reba) {
	// Filter fixed DOFs symmetrically, setFromTriplets, makeCompressed, and solver.compute(A)
      fixed.assign(N_DOF, false);

      // 1. Mark all inactive DOFs inside the open water hole (j < s[i].ice_jr) as fixed = 0
      for (int i = 0; i < DSN; ++i) {
	int j1 = s[i].ice_jr;
	for (int j = 0; j < j1; ++j) {
	  fixed[idxU(i, j)] = true;
	  fixed[idxV(i, j)] = true;
	}
	// If hole is closed at layer i, pin centerline radial displacement U(i, j1) = 0
	if (s[i].hole_R <= Rz) {
	  fixed[idxU(i, j1)] = true;
	}
      }

      // 2t. Top of ice (i = 0): no vertical penetration V(0, j) = 0
      if(fixt) for (int j = 0; j < IRN; ++j) fixed[idxV(0, j)] = true;

      // 2b. Bottom bed (i = DSN): no vertical penetration V(DSN, j) = 0
      for (int j = 0; j < IRN; ++j) fixed[idxV(DSN, j)] = true;

      // Optional radial no-slip on bottom cell layer: fixed[idxU(DSN-1, j)] = true;
      if(!fixb) for (int j = 0; j <= IRN; ++j) fixed[idxU(DSN-1, j)] = true; // bottom bed

      // 3. Filter triplets symmetrically BEFORE calling A.setFromTriplets()
      vector<TripletType> sym_triplets;
      sym_triplets.reserve(triplets.size()+N_DOF);

      for (const auto& t : triplets) {
	if (!fixed[t.row()] && !fixed[t.col()]) {
	  sym_triplets.push_back(t);
	}
      }
      for (int d = 0; d < N_DOF; ++d) {
	if (fixed[d]) {
	  sym_triplets.push_back(TripletType(d, d, 1.0));
	  b[d] = 0.0;
	}
      }

      SparseMatrixType A(N_DOF, N_DOF);
      A.setFromTriplets(sym_triplets.begin(), sym_triplets.end());
      A.makeCompressed();

      solver.compute(A);
      if(solver.info() != Eigen::Success){
	cerr << "Decomposition failed!" << endl;
	exit(1);
      }

      for (int i = 0; i < DSN; i++) {
	jr_cached[i] = s[i].ice_jr;
	cells_cached[i] = cells[i];
	rk_cached[i][s[i].ice_jr] = rk[i][s[i].ice_jr];
      }
      steps_since_build = 0;
      } else {
	// Zero out pinned DOFs in b directly when reusing A
	for (int d = 0; d < N_DOF; ++d) {
	  if (fixed[d]) b[d] = 0.0;
	}
	steps_since_build++;
      }

      VectorType disp = solver.solve(b);
      if(solver.info() != Eigen::Success){
	cerr << "sad news: solving failed" << endl;
	exit(1);
      }

      for(int i=0; i<DSN; i++){
	for(int j=s[i].ice_jr; j<IRN; j++) {
	  du[i][j]=disp[idxU(i, j)], dv[i][j]=disp[idxV(i, j)];

	  DualCell & c = dualcs[i][j];
	  double invA = 1.0/c.area;

	  // 8 local DOFs for cell (i,j):
	  // 0: U(i,j), 1: U(i,j+1), 2: V(i,j), 3: V(i+1,j)  [primary normal faces]
	  // 4: U(i-1,j), 5: U(i+1,j), 6: V(i,j-1), 7: V(i,j+1) [neighbor faces for tilted shear]
	  int dof[4] = { idxU(i, j), idxU(i, j+1), idxV(i, j), idxV(i+1, j) };

	  // Normal strain-displacement row vectors B_r, B_h, B_z (4 primary DOFs)
	  // eps_rr = du_r/dr, eps_hh = u_r / r_c, eps_zz = du_z/dz
	  double Br[4] = { // approximation, using only U(i,) on horizontal boundaries
	    (c.nz[0] + 0.5*(c.nz[2] + c.nz[3])) * invA, // acts on U(i, j)
	    (c.nz[1] + 0.5*(c.nz[2] + c.nz[3])) * invA, // acts on U(i, j+1)
	    0.0,                                        // V(i, j) does not enter eps_rr
	    0.0                                         // V(i+1, j) does not enter eps_rr
	  };
	  double Bh[4] = { 0.5/c.r_c, 0.5/c.r_c, 0.0, 0.0 };
	  double Bz[4] = { // approximation, using only V(,j) on vertical boundaries
	    0.0,                                        // U(i, j) does not enter eps_zz
	    0.0,                                        // U(i, j+1) does not enter eps_zz
	    (c.nr[2] + 0.5*(c.nr[0] + c.nr[1])) * invA, // acts on V(i, j)
	    (c.nr[3] + 0.5*(c.nr[0] + c.nr[1])) * invA  // acts on V(i+1, j)
	  };

	  // Cell-center normal stress update (0 <= i < DSN, s[i].ice_jr <= j < IRN)
	  double eps_rr = Br[0]*disp[dof[0]]+Br[1]*disp[dof[1]];
	  double eps_hh = Bh[0]*disp[dof[0]]+Bh[1]*disp[dof[1]];
	  double eps_zz = Bz[2]*disp[dof[2]]+Bz[3]*disp[dof[3]];

	  s[i].ice_r[j] += Yq*eps_rr+Ys*(eps_hh+eps_zz)-Yt*dT[i][j]-Yp*cr[i][j];
	  s[i].ice_h[j] += Yq*eps_hh+Ys*(eps_rr+eps_zz)-Yt*dT[i][j]-Yp*ch[i][j];
	  s[i].ice_z[j] += Yq*eps_zz+Ys*(eps_rr+eps_hh)-Yt*dT[i][j]-Yp*cz[i][j];
	}
	du[i][IRN]=disp[idxU(i, IRN)];
	if(cells[i]>=0) s[i].hole_P+=disp[idxP(i)]; else s[i].hole_P=0;
      }

      for (int i = 1; i < DSN; ++i) {
	int j_min = max(s[i-1].ice_jr, s[i].ice_jr)+1;
	for (int j = j_min; j < IRN; ++j) {
	  double B_rz[4];

	  // Dual control volume geometry connecting the 4 adjacent cell centers:
	  // Top-Left C(i-1, j-1), Top-Right C(i-1, j), Bottom-Right C(i, j), Bottom-Left C(i, j-1)
	  double r_tl = avg(rk, i, j),   z_tl = avg(zk, i, j);
	  double r_tr = avg(rk, i, j+1), z_tr = avg(zk, i, j+1);
	  double r_br = avg(rk, i+1, j+1), z_br = avg(zk, i+1, j+1);
	  double r_bl = avg(rk, i+1, j), z_bl = avg(zk, i+1, j);

	  double area_dual = 0.5 * fabs((r_br - r_tl)*(z_bl - z_tr) - (z_br - z_tl)*(r_bl - r_tr));
	  if (area_dual <= 0.0) continue;
	  // double vol_dual = 2.0 * M_PI * rk[i][j] * area_dual;
	  double invA = 1.0 / area_dual;

	  // Outward normal length vectors (dz, -dr) of the dual quad:
	  // 0: Left (V_i,j-1), 1: Right (V_i,j), 2: Top (U_i-1,j), 3: Bottom (U_i,j)
	  double nz_L = z_tl - z_bl, nr_L = -(r_tl - r_bl);
	  double nz_R = z_br - z_tr, nr_R = -(r_br - r_tr);
	  double nz_T = z_tr - z_tl, nr_T = -(r_tr - r_tl);
	  double nz_B = z_bl - z_br, nr_B = -(r_bl - r_br);

	  // Engineering shear strain gamma_rz = du_r/dz + du_z/dr
	  // DOFs: 0=U(i-1,j), 1=U(i,j), 2=V(i,j-1), 3=V(i,j)
	  B_rz[0] = nr_T * invA; // du_r/dz from top vertical face U(i-1,j)
	  B_rz[1] = nr_B * invA; // du_r/dz from bottom vertical face U(i,j)
	  B_rz[2] = nz_L * invA; // du_z/dr from left horizontal face V(i,j-1)
	  B_rz[3] = nz_R * invA; // du_z/dr from right horizontal face V(i,j)

	  int sdof[4] = { idxU(i-1, j), idxU(i, j), idxV(i, j-1), idxV(i, j) };

	  // Vertex shear stress update (1 <= i < DSN, j_min <= j < IRN)
	  double gamma_rz = B_rz[0]*disp[sdof[0]]+B_rz[1]*disp[sdof[1]]+B_rz[2]*disp[sdof[2]]+B_rz[3]*disp[sdof[3]];
	  s[i].ice_b[j] += 0.5*Yp*gamma_rz-Yp*cb[i][j];
	}
      }

      double dP=0, dR=0;
      for(int i=DSN-1, k=i; i>=0; i--){
	double & R = s[i].hole_R;
	double * y = s[i].ice_y;

	double * u = s[i].ice_u;
	double * v = s[i].ice_v;
	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * b = s[i].ice_b;
	double * d = s[i].ice_d;

	int j1=s[i].ice_jr;

	{
	  double vr[IRN];
	  for(int j=j1; j<IRN; j++){
	    vr[j]=RJ(j, 0, u, j1);
	    if(!isfinite(u[j])){
	      cerr<<"Bad error: "<<i<<" "<<k<<" "<<j<<" "<<j1<<" "<<R<<" "<<vr[j]<<" "<<u[j]<<" "<<r[j]<<endl;
	      exit(1);
	    }
	  }
	  for(int j=j1; j<IRN-1; j++)
	    if(vr[j]>=vr[j+1]) cerr<<"Bin order error: "<<i<<" "<<k<<" "<<j<<" "<<j1<<" "<<R<<" "<<vr[j]<<" "<<vr[j+1]<<endl;

	  { // check bin boundaries
	    for(int j=j1; j<IRN; j++){
	      const double q=0.1;
	      double vj=dv[i][j], uj=du[i][j], w;
	      int err=0;
	      if(uj<0){
		w=j>j1?vr[j-1]-vr[j]:vr[j]-vr[j+1];
		if(uj<q*w) err=1;
	      }
	      else{
		w=j<IRN-1?vr[j+1]-vr[j]:vr[j]-vr[j-1];
		if(uj>q*w) err=2;
	      }
	      if(err>0){
		cerr<<"Bin boundary error: "<<i<<" "<<j<<" "<<j1<<" "<<err<<" "<<uj<<" "<<w<<endl;
		if(strh) vj*=q*w/uj, uj=q*w; // comment out here to use du[i][j] directly
	      }
	      u[j]+=uj;
	      v[j]+=vj;
	    } // TODO: move this to before stresses are incremented (to scale them as needed as well)
	    u[IRN] += du[i][IRN];

	    if(u[j1]>dex){
	      dex=u[j1];
	      if(dex>deo) cerr<<"Max grid compression buffer exceeded: "<<dex<<" "<<deo<<endl;
	    }
	  }
	}

	if(R>Rz){
	  if(strh) R+=du[i][j1];
	  if(R<Rz){
	    R=Rz;
	    postFreeze(i);
	  }

	  s[i].hole_dR=0; // TODO
	}

	Tinf=temp(depth(i));

	if(af && i==tti){
	//if(i==tti && ttt>ttl){
	//ttl=ttt;
	  for(int j=0; j<IRN; j++){
	    double rj, Tj;
	    if(j<IRN-1){
	      rj=R>Rz?R*pow(Ry/R, j*dx):j*dx*Ry;
	      Tj=y[j];
	    }
	    else rj=Ry, Tj=Tinf;
	    double rr=RJ(j, R, u, s[i].ice_jr);
	    cout<<"S "<<(ttt/hour)<<" "<<rj<<" "<<Tj<<" "<<rr<<" "<<u[j]<<" "<<v[j]<<" "<<r[j]<<" "<<h[j]<<" "<<z[j]<<" "<<b[j]<<" "<<d[j]<<endl;
	  }
	}
      }

      if(dhole>=0){
	static int count=0;
	if(count<0){
      	for(int i=0; i<DSN; i++){
	  double * u = s[i].ice_u;
	  double * v = s[i].ice_v;
	  double * r = s[i].ice_r;
	  double * h = s[i].ice_h;
	  double * z = s[i].ice_z;
	  double * b = s[i].ice_b;
	  double * d = s[i].ice_d;

	  cout<<"AA "<<count<<" "<<i<<" "<<s[i].ice_jr<<endl;
	  for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	    cout<<"OO "<<count<<" "<<i<<" "<<j<<" "<<du[i][j]<<" "<<dv[i][j]<<" "<<u[j]<<" "<<v[j]<<" "<<r[j]<<" "<<h[j]<<" "<<z[j]<<" "<<b[j]<<endl;
	  }
	}
	count++;
	}
	//else exit(0);
      }
    }
    else{
      //for(int i=dhole; i>=0; i--){
      for(int i=DSN-1; i>=0; i--){
	double & R = s[i].hole_R;
	double * y = s[i].ice_y;
	Tinf=temp(depth(i));

	if(af && i==tti){
	//if(i==tti && ttt>ttl){
	//ttl=ttt;
	  for(int j=0; j<IRN; j++){
	    double rj, Tj;
	    if(j<IRN-1){
	      rj=R>Rz?R*pow(Ry/R, j*dx):j*dx*Ry;
	      Tj=y[j];
	    }
	    else rj=Ry, Tj=Tinf;
	    cout<<"S "<<(ttt/hour)<<" "<<rj<<" "<<Tj<<endl;
	  }
	}
      }
    }
  }

  bool take(int i){
    return !s[i].start || i>0 && !s[i-1].start || i<DSN-1 && !s[i+1].start;
  }

  double PP(int w, int i, double rr){ // rr = reporting radius
    segment& a = s[i];
    double R=a.hole_R;
    int j0=a.ice_jr;
    if(rr<R) return a.ice_r[j0];
    else{
      double * r = w==1 ? a.ice_r : a.ice_z;
      double * u = a.ice_u;
      int j=JR(rr, u, j0);
      return fRJ(r, j, rr, R, u);
    }
  }

  void output(double tl, int i){
    cout<<(tl/hour)<<" "<<depth(i)<<" "<<s[i];
    for(int k=1; k<=10; k++) cout<<" "<<PP(1, i, 0.01*k);
    cout<<endl;
  }
} a;

int main(int arg_c, char *arg_a[]){
  if(arg_c>1){
    cerr<<"Simultating drill: "<<arg_a[0]<<" [dd] [drill speed] [flow rate] [temperature]"<<endl;
    if(arg_c>2) a.v=atof(arg_a[2])/60;
    if(arg_c>3) a.Vr=atof(arg_a[3])*6.30902e-5;
    if(arg_c>4) a.Ttip=atof(arg_a[4]);
    a.dri(atof(arg_a[1]));
    exit(0);
  }

  string in;
  double t=0, tl=0, del=hour/2;
  double dt=1, v=2.25/60, fl=200, rt=88;
  while(getline(cin, in)){
    if(sscanf(in.c_str(), "%lf %lf %lf %lf", &dt, &v, &fl, &rt)==4){
      a.run(dt, v, fl, rt);
      if(t>tl){
	for(int i=0; i<DSN; i++) if(a.take(i)) a.output(tl, i);
	tl+=del;
      }
      t+=dt; // if(t>100000) exit(0);
    }
  }

  if(false){
    del=hour/2; dt=1, v=-2.25/60;
    for(; t<10*24*hour; t+=dt){
      if(a.dd<0) v=0, fl=0, rt=0;
      a.run(dt, v, fl, rt); // retrieve the drill
      if(t>tl){
	for(int i=0; i<DSN; i++) if(a.take(i)) a.output(tl, i);
	tl+=del;
      }
    }
  }

  {
    del=6*hour; dt=10, v=-2.25/60;
    for(; t<100*24*hour; t+=dt){
      if(a.dd<0) v=0, fl=0, rt=0;
      a.run(dt, v, fl, rt); // retrieve the drill
      if(t>tl){
	for(int i=0; i<DSN; i++) if(a.take(i)) a.output(tl, i);
	tl+=del;
      }
    }
  }
}
