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
#define DSN 20 // number of Depth Slices
#define IRN 200 // Number of Radii in Ice

#define HSL DSH // length of surface hose segment
#define HSN DSN // number of surface hose segments

const double hour=3600;
const double L=DSH*0;  // extension of nozzle beyond tabulated depth
const bool only=false; // drill-only, no bulk ice, no hose simulation
const bool dfrm=true;  // calculate deformations
const bool strh=false; // update coordinates after stretch
const double deo=0.05; // m, compression buffer
double dex=0; // max deo needed

struct segment{
  double hose_T;
  double hflo_H; // heat flow through hose (into the water)
  double hole_T;
  double hole_R, hole_dR;
  double ice_y[IRN]; // Temperature for thermal calculation (C)
  double ice_t[IRN], ice_du[IRN], ice_dv[IRN], ice_u[IRN], ice_v[IRN]; // temperature (C), strain: u_{radial,vertical}
  double ice_r[IRN], ice_h[IRN], ice_z[IRN], ice_b[IRN], ice_d[IRN]; // stress (radial, hoop, z, shear rz, deviatoric, Pa)
  int ice_jr; // current hole wall slice
  bool start; // has not been opened yet
};

ostream& operator<<(ostream& out, const segment& a){
  double T0=a.ice_y[0];
  int j0=a.ice_jr;
  out<<a.hose_T<<" "<<(T0<0?T0:a.hole_T)<<" "<<a.hole_R<<" "<<a.ice_u[j0]<<" "<<a.ice_v[j0]<<" "<<a.ice_r[j0];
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
  const int tti=1;   // depth slice for bulk ice printout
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

  hole(){
    cerr<<"Neumann stability criterion: dt<"<<neu()<<endl;

    for(int i=0; i<DSN; i++){
      s[i].start=true;
      s[i].hose_T=0;
      s[i].hole_T=0;
      s[i].hole_R=Rz;
      s[i].hole_dR=0;

      Tinf=temp(depth(i));
      for(int j=0; j<IRN; j++){
	s[i].ice_y[j]=Tinf;
	s[i].ice_du[j]=0, s[i].ice_dv[j]=0, s[i].ice_u[j]=0, s[i].ice_v[j]=0;
	s[i].ice_r[j]=0, s[i].ice_h[j]=0, s[i].ice_z[j]=0, s[i].ice_b[j]=0, s[i].ice_d[j]=0;
	s[i].ice_t[j]=Tinf;
      }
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
    return Ry*sq(j/(double) (IRN-1))-deo+u[max(j, k)];
  }

  int JR(double r, double u[], int k = 0){
    int j=min(IRN-1, (int) floor(sqrt(max(0., r+deo)/Ry)*(IRN-1)));
    if(strh){
      double uj=u[max(j, k)];
      if(uj<0){
	for(; j<IRN-1;) if(rJ(++j, u, k)>r) break;
	j--;
      }
      else if(uj>0){
	for(; j>0; j--) if(rJ(j, u, k)<=r) break;
      }
    }
    return j;
  }

  double RJ(int j, double R, double u[], int k){
    return max(R, Ry*sq(j/(double) (IRN-1))-deo+(strh?u[max(j, k)]:0));
  }

  double fRJ(double r[], int k, double R, double R0, double u[]){
    if(k>=IRN-1) return r[IRN-1];
    double rl=RJ(k, R0, u, k);
    double rh=RJ(k+1, R0, u, k);
    return rh>rl?(r[k]*(rh-R)+r[k+1]*(R-rl))/(rh-rl):r[k];
  }

  double Rk(int i, int j){
    return RJ(j, s[i].hole_R, s[i].ice_u, s[i].ice_jr);
  }

  double Zk(int i, int j){
    return DSI+(i+0.5)*DSH+(strh?s[i].ice_v[j]:0);
  }

  double df(double (&f)[DSN][IRN], int i, int j, int j1, double x, double y){
    double dfr=0;

    if(x!=0){
      double dfx;
      if(i==0 || j<s[i-1].ice_jr){
	if(i+1<DSN && j>=s[i+1].ice_jr){
	  if(i+2<DSN && j>=s[i+2].ice_jr)
	    dfx=-3*f[i][j]+4*f[i+1][j]-f[i+2][j];
	  else dfx=2*(f[i+1][j]-f[i][j]);
	}
	else dfx=0;
      }
      else if(i==DSN-1 || j<s[i+1].ice_jr){
	if(i-1>=0 && j>=s[i-1].ice_jr){
	  if(i-2>=0 && j>=s[i-2].ice_jr)
	    dfx= 3*f[i][j]-4*f[i-1][j]+f[i-2][j];
	  else dfx=2*(f[i][j]-f[i-1][j]);
	}
	else dfx=0;
      }
      else
	dfx=f[i+1][j]-f[i-1][j];
      dfr+=x*dfx;
    }

    if(y!=0){
      double dfy;
      if(j==j1)
	dfy=-3*f[i][j]+4*f[i][j+1]-f[i][j+2];
      else if(j==IRN-1)
	dfy= 3*f[i][j]-4*f[i][j-1]+f[i][j-2];
      else
	dfy=f[i][j+1]-f[i][j-1];
      dfr+=y*dfy;
    }

    return dfr/2;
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
	s[i].hole_R=Ri; s[i].hole_dR=Ri-Rz; s[i].start=false;
	s[i].hole_T=Ka; if(Ka<=0) cerr<<"Ka="<<Ka<<" Ri="<<Ri<<" tt="<<tt<<" dd="<<dd<<endl;

	s[i].ice_y[0]=T0;
	//int j1=JR(Ri, s[i].ice_u);
	//s[i].ice_jr=j1;
	//for(int j=0; j<=j1; j++) s[i].ice_t[j]=0;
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

    double res[DSN] = {0};
    double tos[DSN] = {0};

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
      double dT[DSN][IRN]={0}, cr[DSN][IRN]={0}, ch[DSN][IRN]={0}, cz[DSN][IRN]={0}, cb[DSN][IRN]={0};

      for(int i=0; i<DSN; i++){
	double & R = s[i].hole_R, dR=s[i].hole_dR;
	double * y = s[i].ice_y;
	double R0=R-dR, T0=0;

	double * du = s[i].ice_du;
	double * dv = s[i].ice_dv;
	double * u = s[i].ice_u;
	double * v = s[i].ice_v;
	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * b = s[i].ice_b;
	double * d = s[i].ice_d;

	double T[IRN], To=T0, ro=0;
	double * t = s[i].ice_t;

	int j0=s[i].ice_jr, j1=JR(R, u, j0); s[i].ice_jr=j1;
	for(int j=j1; j<IRN; j++) du[j]=0, dv[j]=0;

	if(i<=dhole){
	  for(int i=j1, j=0; i<IRN; i++){
	    double ri=RJ(i, R, u, j0);
	    for(; j<IRN; j++){
	      double rj, Tj;
	      if(j<IRN-1){
		rj=R>Rz?R*pow(Ry/R, j*dx):j*dx*Ry;
		Tj=y[j];
	      }
	      else rj=Ry, Tj=Tinf;

	      if(rj>ri || j==IRN-1){
		T[i]=(To*(rj-ri)+Tj*(ri-ro))/(rj-ro);
		break;
	      }
	      else To=Tj, ro=rj;
	    }
	  }

	  // u,r,z,h are given at exactly j except boundary bin,
	  // where the values at Rj<R are given at R

	  {
	    if(R>R0){
	      v[j1]=fRJ(v, j1, R, R0, u);
	      r[j1]=fRJ(r, j1, R, R0, u);
	      h[j1]=fRJ(h, j1, R, R0, u);
	      z[j1]=fRJ(z, j1, R, R0, u);
	      b[j1]=fRJ(b, j1, R, R0, u);
	      t[j1]=fRJ(t, j1, R, R0, u);

	      u[j1]=fRJ(u, j1, R, R0, u);
	      for(int j=j0; j<j1; j++) u[j]=0, v[j]=0, r[j]=0, h[j]=0, z[j]=0, b[j]=0, d[j]=0, t[j]=T0;
	    }
	    else if(R<R0){
	      double P0=r[j0];

	      double Rn=RJ(j0, R, u, j0);
	      double R1=RJ(j0+1, R0, u, j0);
	      double sum=be*(t[j0+1]-T0)*(R0+Rn+R1)*(R0-Rn)/6;

	      double u0=u[j0], v0=v[j0];
	      for(int j=j0; j>=j1; j--){
		double Rj=RJ(j, R, u, j1);
		double dw=sum/Rj;
		double er=Yp*dw/Rj;
		u[j]=u0, v[j]=v0, r[j]=P0+er, h[j]=P0-er, z[j]=P0, b[j]=0, d[j]=0, t[j]=T0;
		du[j]-=dw;
	      }
	    }
	  }
	}

	for(int j=j1; j<IRN; j++){
	  if(i<=dhole) dT[i][j]=T[j]-t[j], t[j]=T[j];

	  double p=(r[j]+z[j]+h[j])/3;
	  double sr=r[j]-p, sh=h[j]-p, sz=z[j]-p, sb=b[j];
	  double se=1.5*(sq(sr)+sq(sh)+sq(sz))+3*sq(sb);
	  d[j]=sqrt(se); // True von Mises effective stress

	  double BT=2.4e-24; // Pa^-3 s^-1, near 0 C
	  { // my fit to temperature dependence
	    const double bk=8.617333262e-5, Tz=273.15;
	    double kt=1/(bk*(Tz+T[j]));
	    BT=exp(T[j]>-10?-56.152+0.46397/pow(kt-41.907, 2.4276):-20.5468-0.805838*kt);
	  }

	  double gl=BT*1.5*se*dt; // Glen Law
	  gl/=(1+Yp*gl); // dt-relaxation
	  gl=0; //TODO

	  cr[i][j]=gl*sr;
	  ch[i][j]=gl*sh;
	  cz[i][j]=gl*sz;
	  cb[i][j]=gl*sb;
	}
      }

      double rk[DSN][IRN], zk[DSN][IRN], iz[DSN][IRN], ir[DSN][IRN], jz[DSN][IRN], jr[DSN][IRN];
      for(int i=0; i<DSN; i++) for(int j=0; j<IRN; j++) rk[i][j]=Rk(i, j), zk[i][j]=Zk(i, j);

      for(int i=0; i<DSN; i++){
	for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	  double zi=df(zk, i, j, j1, 1, 0);
	  double zj=df(zk, i, j, j1, 0, 1);
	  double ri=df(rk, i, j, j1, 1, 0);
	  double rj=df(rk, i, j, j1, 0, 1);
	  double JJ=zi*rj-zj*ri;
	  if(JJ==0){
	    iz[i][j]=1/DSH, ir[i][j]=0, jz[i][j]=0, jr[i][j]=1/rj;
	    cerr<<"oh no! "<<zi<<" "<<rj<<" "<<zj<<" "<<ri<<" "<<i<<" "<<j<<endl;
	  }
	  else iz[i][j]=rj/JJ, ir[i][j]=-zj/JJ, jz[i][j]=-ri/JJ, jr[i][j]=zi/JJ;
	}
      }

      for(int i=0; i<DSN; i++){
	for(int j1=s[i].ice_jr, j=j1-1; j>=0; j--){
	  //ir[i][j]=ir[i][j1], iz[i][j]=iz[i][j1], jr[i][j]=jr[i][j1], jz[i][j]=jz[i][j1];
	  ir[i][j]=NAN, iz[i][j]=NAN, jr[i][j]=NAN, jz[i][j]=NAN;
	}
      }

      bool iter=false;  // iterative solver
      bool reba=true; // rebuild matrix A

      if(iter) reba=true;
      else{
      	static double rkc[DSN][IRN] = {0};
	static double zkc[DSN][IRN] = {0};
	static int jrc[DSN] = {-1};
	static uint steps_since_build = -1;

	// reba = (steps_since_build >= 15);

	if(!reba){
	  for (int i = 0; i < DSN; i++){
	    int j1 = s[i].ice_jr;
	    if(j1 != jrc[i]){
	      reba = true;
	      break;
	    }

	    double dr_local = rk[i][j1 + 1] - rk[i][j1];
	    if(fabs(rk[i][j1] - rkc[i][j1]) > 0.05 * dr_local){
	      reba = true;
	      break;
	    }

	    double dz_local = DSH;
	    if(fabs(zk[i][j1] - zkc[i][j1]) > 0.05 * dz_local){
	      reba = true;
	      break;
	    }
	  }
	}

	if(reba){
	  for (int i = 0; i < DSN; i++){
	    jrc[i] = s[i].ice_jr;
	    for (int j = s[i].ice_jr; j < IRN; j++){
	      rkc[i][j] = rk[i][j];
	      zkc[i][j] = zk[i][j];
	    }
	  }
	  cerr<<"Rebuiling deformations matrix after "<<(int)steps_since_build<<" steps ... ";
	  steps_since_build = 0;
	}
	else{
	  steps_since_build++;
	  // Only update rhs[0..1][i][j] with current dT and creep strains (cr, ch, cz, cb)
	  // and populate VectorType b
	}
      }

      const int n=2;
      double ddr[DSN][IRN][5][5]={0};
      double ddz[DSN][IRN][5][5]={0};

      if(reba)
      for(int i=0; i<DSN; i++){
	for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	  double wir=ir[i][j]/2, wiz=iz[i][j]/2;
	  double wjr=jr[i][j]/2, wjz=jz[i][j]/2;
	  if(i==0 || j<s[i-1].ice_jr){
	    if(i+1<DSN && j>=s[i+1].ice_jr){
	      if(i+2<DSN && j>=s[i+2].ice_jr){
		ddz[i][j][n+0][n]-=3*wiz;
		ddz[i][j][n+1][n]+=4*wiz;
		ddz[i][j][n+2][n]-=1*wiz;

		ddr[i][j][n+0][n]-=3*wir;
		ddr[i][j][n+1][n]+=4*wir;
		ddr[i][j][n+2][n]-=1*wir;
	      }
	      else{
		ddz[i][j][n+0][n]-=2*wiz;
		ddz[i][j][n+1][n]+=2*wiz;

		ddr[i][j][n+0][n]-=2*wir;
		ddr[i][j][n+1][n]+=2*wir;
	      }
	    }
	  }
	  else if(i==DSN-1 || j<s[i+1].ice_jr){
	    if(i-1>=0 && j>=s[i-1].ice_jr){
	      if(i-2>=0 && j>=s[i-2].ice_jr){
		ddz[i][j][n-0][n]+=3*wiz;
		ddz[i][j][n-1][n]-=4*wiz;
		ddz[i][j][n-2][n]+=1*wiz;

		ddr[i][j][n-0][n]+=3*wir;
		ddr[i][j][n-1][n]-=4*wir;
		ddr[i][j][n-2][n]+=1*wir;
	      }
	      else{
		ddz[i][j][n-1][n]-=2*wiz;
		ddz[i][j][n-0][n]+=2*wiz;

		ddr[i][j][n-1][n]-=2*wir;
		ddr[i][j][n-0][n]+=2*wir;
	      }
	    }
	  }
	  else{
	    ddz[i][j][n-1][n]-=wiz;
	    ddz[i][j][n+1][n]+=wiz;

	    ddr[i][j][n-1][n]-=wir;
	    ddr[i][j][n+1][n]+=wir;
	  }
	  if(j==j1){
	    ddz[i][j][n][n+0]-=3*wjz;
	    ddz[i][j][n][n+1]+=4*wjz;
	    ddz[i][j][n][n+2]-=1*wjz;

	    ddr[i][j][n][n+0]-=3*wjr;
	    ddr[i][j][n][n+1]+=4*wjr;
	    ddr[i][j][n][n+2]-=1*wjr;
	  }
	  else if(j==IRN-1){
	    ddz[i][j][n][n-0]+=3*wjz;
	    ddz[i][j][n][n-1]-=4*wjz;
	    ddz[i][j][n][n-2]+=1*wjz;

	    ddr[i][j][n][n-0]+=3*wjr;
	    ddr[i][j][n][n-1]-=4*wjr;
	    ddr[i][j][n][n-2]+=1*wjr;
	  }
	  else{
	    ddz[i][j][n][n-1]-=wjz;
	    ddz[i][j][n][n+1]+=wjz;

	    ddr[i][j][n][n-1]-=wjr;
	    ddr[i][j][n][n+1]+=wjr;
	  }
	}
      }

      double d2dr2[DSN][IRN][5][5]={0};
      double d2drz[DSN][IRN][5][5]={0};
      double d2dz2[DSN][IRN][5][5]={0};

      if(reba)
      for(int i=1; i<DSN-1; i++){
	for(int j1=s[i].ice_jr, j=j1+1; j<IRN-1; j++){
	  double w;
	  if(0<i && i<DSN-1){
	    w=iz[i][j]/2;
	    for(int di=-1; di<=2; di++) for(int dj=-2; dj<=2; dj++) d2dz2[i][j][n+di-1][n+dj]-=w*ddz[i-1][j][n+di][n+dj];
	    for(int di=-2; di<=1; di++) for(int dj=-2; dj<=2; dj++) d2dz2[i][j][n+di+1][n+dj]+=w*ddz[i+1][j][n+di][n+dj];
	    for(int di=-1; di<=2; di++) for(int dj=-2; dj<=2; dj++) d2drz[i][j][n+di-1][n+dj]-=w*ddr[i-1][j][n+di][n+dj];
	    for(int di=-2; di<=1; di++) for(int dj=-2; dj<=2; dj++) d2drz[i][j][n+di+1][n+dj]+=w*ddr[i+1][j][n+di][n+dj];
	    w=ir[i][j]/2;
	    for(int di=-1; di<=2; di++) for(int dj=-2; dj<=2; dj++) d2dr2[i][j][n+di-1][n+dj]-=w*ddr[i-1][j][n+di][n+dj];
	    for(int di=-2; di<=1; di++) for(int dj=-2; dj<=2; dj++) d2dr2[i][j][n+di+1][n+dj]+=w*ddr[i+1][j][n+di][n+dj];
	  }

	  if(j1<j && j<IRN-1){
	    w=jz[i][j]/2;
	    for(int di=-2; di<=2; di++) for(int dj=-1; dj<=2; dj++) d2dz2[i][j][n+di][n+dj-1]-=w*ddz[i][j-1][n+di][n+dj];
	    for(int di=-2; di<=2; di++) for(int dj=-2; dj<=1; dj++) d2dz2[i][j][n+di][n+dj+1]+=w*ddz[i][j+1][n+di][n+dj];
	    for(int di=-2; di<=2; di++) for(int dj=-1; dj<=2; dj++) d2drz[i][j][n+di][n+dj-1]-=w*ddr[i][j-1][n+di][n+dj];
	    for(int di=-2; di<=2; di++) for(int dj=-2; dj<=1; dj++) d2drz[i][j][n+di][n+dj+1]+=w*ddr[i][j+1][n+di][n+dj];
	    w=jr[i][j]/2;
	    for(int di=-2; di<=2; di++) for(int dj=-1; dj<=2; dj++) d2dr2[i][j][n+di][n+dj-1]-=w*ddr[i][j-1][n+di][n+dj];
	    for(int di=-2; di<=2; di++) for(int dj=-2; dj<=1; dj++) d2dr2[i][j][n+di][n+dj+1]+=w*ddr[i][j+1][n+di][n+dj];
	  }
	}
      }

      double rhs[2][DSN][IRN]={0}; // 2: {u_r/2, u_z}
      double lhs[2][DSN][IRN][2][5][5]={0};
      double eps=0.01, abd[5]={1, -4, 6, -4, 1}; // artificial biharmonic dissipation

      for(int i=1; i<DSN-1; i++){
	for(int j1=s[i].ice_jr, j=j1+1; j<IRN-1; j++)
	  //if(rk[i][j] >= max(s[i-1].hole_R, s[i+1].hole_R)){
	  if(j > max(s[i-1].ice_jr, s[i+1].ice_jr)){
	  double wir=ir[i][j], wjr=jr[i][j];
	  double wiz=iz[i][j], wjz=jz[i][j];

	  rhs[0][i][j]=Yt*df(dT, i, j, j1, wir, wjr)+
	    Yp*(df(cr, i, j, j1, wir, wjr)+df(cb, i, j, j1, wiz, wjz)+(cr[i][j]-ch[i][j])/rk[i][j]);

	  rhs[1][i][j]=Yt*df(dT, i, j, j1, wiz, wjz)+ //-rho_i*g
	    Yp*(df(cb, i, j, j1, wir, wjr)+df(cz, i, j, j1, wiz, wjz)+cb[i][j]/rk[i][j]);

	  if(reba){
	  for(int di=-2; di<=2; di++) for(int dj=-2; dj<=2; dj++){
	      lhs[0][i][j][0][n+di][n+dj]+=Yq*(rk[i][j]*d2dr2[i][j][n+di][n+dj]+3*ddr[i][j][n+di][n+dj])+
		Yp/2*rk[i][j]*d2dz2[i][j][n+di][n+dj];
	      lhs[0][i][j][1][n+di][n+dj]+=Yb/2*d2drz[i][j][n+di][n+dj];

	      lhs[1][i][j][1][n+di][n+dj]+=Yp/2*(d2dr2[i][j][n+di][n+dj]+ddr[i][j][n+di][n+dj]/rk[i][j])+
		Yq*d2dz2[i][j][n+di][n+dj];
	      lhs[1][i][j][0][n+di][n+dj]+=Yb/2*(2*ddz[i][j][n+di][n+dj]+rk[i][j]*d2drz[i][j][n+di][n+dj]);
	    }

	  if(j>j1+1 && j<IRN-2){
	    double dri=eps*sq(jr[i][j]);
	    for(int dj=-2; dj<=2; dj++){
	      lhs[0][i][j][0][n][n+dj]-=dri*abd[n+dj]*Yq*rk[i][j];
	      lhs[1][i][j][1][n][n+dj]-=dri*abd[n+dj]*Yp/2;
	    }
	  }
	  }
	}
      }

      double P0=0; // stress at boundary (=-pressure)
      for(int i=1; i<DSN-1; i++){ // inner wall / hole center
	int j=s[i].ice_jr;
	if(s[i].hole_R>Rz){ // open hole
	  rhs[0][i][j]=P0-s[i].ice_r[j]+Yt*dT[i][j]+Yp*cr[i][j]; // r=-P
	  rhs[1][i][j]=-s[i].ice_b[j]+Yp*cb[i][j];             // b=0
	  if(reba)
	  for(int di=-2; di<=2; di++) for(int dj=-2; dj<=2; dj++){
	      lhs[0][i][j][0][n+di][n+dj]+=Yq*rk[i][j]*ddr[i][j][n+di][n+dj]+Yb*(di==0&&dj==0?1:0);
	      lhs[0][i][j][1][n+di][n+dj]+=Yb*si*ddz[i][j][n+di][n+dj];
	      lhs[1][i][j][0][n+di][n+dj]+=Yp/2*rk[i][j]*ddz[i][j][n+di][n+dj];
	      lhs[1][i][j][1][n+di][n+dj]+=Yp/2*ddr[i][j][n+di][n+dj];
	    }
	}
	else{ // closed hole
	  rhs[0][i][j]=0; // du/dr=0
	  rhs[1][i][j]=0; // dv/dr=0

	  if(reba)
	  for(int di=-2; di<=2; di++) for(int dj=-2; dj<=2; dj++){
	      lhs[0][i][j][0][n+di][n+dj]+=Yp*ddr[i][j][n+di][n+dj];
	      lhs[1][i][j][1][n+di][n+dj]+=Yq*ddr[i][j][n+di][n+dj];
	    }
	}

	j=IRN-1;
	{ // outer wall
	  rhs[0][i][j]=Yt*dT[i][j]+Yp*cr[i][j]; // r+Yp*(u*rk)=0
	  rhs[1][i][j]=Yp*cb[i][j];             // b=0
	  if(reba)
	  for(int di=-2; di<=2; di++) for(int dj=-2; dj<=2; dj++){
	      lhs[0][i][j][0][n+di][n+dj]+=Yq*(rk[i][j]*ddr[i][j][n+di][n+dj]+(di==0&&dj==0?2:0));
	      lhs[0][i][j][1][n+di][n+dj]+=Yb*si*ddz[i][j][n+di][n+dj];
	      lhs[1][i][j][0][n+di][n+dj]+=Yp/2*rk[i][j]*ddz[i][j][n+di][n+dj];
	      lhs[1][i][j][1][n+di][n+dj]+=Yp/2*ddr[i][j][n+di][n+dj];
	    }
	}
      }

      for(int i=1; i<DSN-1; i++){ // top of ice and horizontal shelf surfaces
	for(int j1=s[i].ice_jr, j=j1+1; j<IRN-1; j++){
	  //if(i==0 || rk[i][j] < max(s[i-1].hole_R, s[i+1].hole_R)){
	  if(i==0 || j <= max(s[i-1].ice_jr, s[i+1].ice_jr)){
	    rhs[0][i][j]=-s[i].ice_b[j]+Yp*cb[i][j]; // b=0
	    rhs[1][i][j]=P0-s[i].ice_z[j]+Yt*dT[i][j]+Yp*cz[i][j]; // z=-P
	    if(reba)
	    for(int di=-2; di<=2; di++) for(int dj=-2; dj<=2; dj++){
		lhs[0][i][j][0][n+di][n+dj]+=Yp/2*rk[i][j]*ddz[i][j][n+di][n+dj];
		lhs[0][i][j][1][n+di][n+dj]+=Yp/2*ddr[i][j][n+di][n+dj];
		lhs[1][i][j][0][n+di][n+dj]+=Yb*si*((di==0&&dj==0?2:0)+rk[i][j]*ddr[i][j][n+di][n+dj]);
		lhs[1][i][j][1][n+di][n+dj]+=Yq*ddz[i][j][n+di][n+dj];
	      }
	  }
	}
      }

      if(true){ // top of ice
	int i=0;
	for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	  rhs[0][i][j]=0; // u=0 (no slip)
	  rhs[1][i][j]=0; // v=0

	  if(reba){
	  lhs[0][i][j][0][n][n]+=Yp;
	  lhs[1][i][j][1][n][n]+=Yp;
	  }
	}
      }

      { // bottom of ice
	int i=DSN-1;
	for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	  rhs[0][i][j]=0; // u=0 (no slip)
	  rhs[1][i][j]=0; // v=0

	  if(reba){
	  lhs[0][i][j][0][n][n]+=Yp;
	  lhs[1][i][j][1][n][n]+=Yp;
	  }
	}
      }

      {
	int idx[DSN][IRN]={-1}, num=0;
	for(int i=0; i<DSN; i++) for(int j=0; j<IRN; j++, num++) idx[i][j]=num;

	VectorType b = VectorType::Zero(2*num);
	vector<TripletType> triplet_list;
	triplet_list.reserve(num * 25 * 4);

	for(int i=0; i<DSN; i++){
	  int j1=s[i].ice_jr;
	  for(int j=0; j<j1; j++){
	    b[0+2*idx[i][j]]=0;
	    b[1+2*idx[i][j]]=0;
	    if(reba){
	    triplet_list.push_back(TripletType(0+2*idx[i][j], 0+2*idx[i][j], Yp));
	    triplet_list.push_back(TripletType(1+2*idx[i][j], 1+2*idx[i][j], Yp));
	    triplet_list.push_back(TripletType(0+2*idx[i][j], 0+2*idx[i][j+1], -Yp));
	    triplet_list.push_back(TripletType(1+2*idx[i][j], 1+2*idx[i][j+1], -Yp));
	    }
	  }
	  for(int j=j1; j<IRN; j++){
	    b[0+2*idx[i][j]]=rhs[0][i][j];
	    b[1+2*idx[i][j]]=rhs[1][i][j];

	    if(reba)
	    for(int di=-2; di<=2; di++){
	      int ni=i+di;
	      if(ni>=0 && ni<DSN){
		int j1n=s[ni].ice_jr;
		for(int dj=-2; dj<=2; dj++){
		  int nj=j+dj;
		  if(nj>=j1n && nj<IRN){
		    double w00=lhs[0][i][j][0][n+di][n+dj];
		    double w01=lhs[0][i][j][1][n+di][n+dj];
		    double w10=lhs[1][i][j][0][n+di][n+dj];
		    double w11=lhs[1][i][j][1][n+di][n+dj];
		    if(w00!=0) triplet_list.push_back(TripletType(0+2*idx[i][j], 0+2*idx[ni][nj], w00));
		    if(w01!=0) triplet_list.push_back(TripletType(0+2*idx[i][j], 1+2*idx[ni][nj], w01));
		    if(w10!=0) triplet_list.push_back(TripletType(1+2*idx[i][j], 0+2*idx[ni][nj], w10));
		    if(w11!=0) triplet_list.push_back(TripletType(1+2*idx[i][j], 1+2*idx[ni][nj], w11));
		  }
		}
	      }
	    }
	  }
	}

	double ww[DSN][IRN], uu[DSN][IRN], vv[DSN][IRN];

	if(iter){
	  Eigen::BiCGSTAB<SparseMatrixType, Eigen::IncompleteLUT<double>> solver;
	  solver.preconditioner().setDroptol(1e-4);
	  solver.preconditioner().setFillfactor(10);
	  solver.setTolerance(1e-8).setMaxIterations(500);

	  SparseMatrixType A(2*num, 2*num);
	  A.setFromTriplets(triplet_list.begin(), triplet_list.end());
	  A.makeCompressed();
	  solver.compute(A);

	  if(solver.info() != Eigen::Success){
	    cerr << "Preconditioner failed!" << endl;
	    exit(1);
	  }

	  static VectorType displacements = VectorType::Zero(2*num);
	  displacements = solver.solveWithGuess(b, displacements);

	  if(solver.info() != Eigen::Success){
	    cerr << "BiCGSTAB failed to converge after " << solver.iterations() 
		 << " iterations (error: " << solver.error() << ")" << endl;
	    exit(1);
	  }

	  for(int i=0; i<DSN; i++){
	    for(int j1=s[i].ice_jr, j=0; j<IRN; j++){
	      ww[i][j]=displacements[0+2*idx[i][j]]; uu[i][j]=ww[i][j]*rk[i][j];
	      vv[i][j]=displacements[1+2*idx[i][j]];
	      if(i==DSN-1) if(sqrt(sq(uu[i][j])+sq(vv[i][j]))>1.e-10) cerr<<i<<" "<<j<<" "<<uu[i][j]<<" "<<vv[i][j]<<endl;
	    }
	  }
	}
	else{
	  static Eigen::SparseLU<SparseMatrixType> solver;

	  if(reba){
	    SparseMatrixType A(2*num, 2*num);
	    A.setFromTriplets(triplet_list.begin(), triplet_list.end());
	    A.makeCompressed();
	    solver.compute(A);

	    if(solver.info() != Eigen::Success){
	      cerr << "sad news: decomposition failed :(" << solver.lastErrorMessage() << endl;
	      exit(1);
	    }

	    cerr << "System solved successfully!" << endl;
	  }

	  VectorType displacements = solver.solve(b);

	  if(solver.info() != Eigen::Success){
	    cerr << "sad news: solving failed" << endl;
	    exit(1);
	  }

	  for(int i=0; i<DSN; i++){
	    for(int j1=s[i].ice_jr, j=0; j<IRN; j++){
	      ww[i][j]=displacements[0+2*idx[i][j]]; uu[i][j]=ww[i][j]*rk[i][j];
	      vv[i][j]=displacements[1+2*idx[i][j]];
	      if(i==DSN-1) if(sqrt(sq(uu[i][j])+sq(vv[i][j]))>1.e-10) cerr<<i<<" "<<j<<" "<<uu[i][j]<<" "<<vv[i][j]<<endl;
	    }
	  }
	}

	for(int i=0; i<DSN; i++){
	  double * du = s[i].ice_du;
	  double * dv = s[i].ice_dv;
	  double * u = s[i].ice_u;
	  double * v = s[i].ice_v;
	  double * r = s[i].ice_r;
	  double * h = s[i].ice_h;
	  double * z = s[i].ice_z;
	  double * b = s[i].ice_b;
	  double * d = s[i].ice_d;

	  for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	    du[j]+=uu[i][j];
	    dv[j]+=vv[i][j];

	    double wir=ir[i][j], wjr=jr[i][j];
	    double wiz=iz[i][j], wjz=jz[i][j];

	if(true){
	  r[j]+=Yq*rk[i][j]*df(ww, i, j, j1, wir, wjr)+Yb*(ww[i][j]+si*df(vv, i, j, j1, wiz, wjz))-Yt*dT[i][j]-Yp*cr[i][j];
	  h[j]+=Yb*(ww[i][j]+si*(rk[i][j]*df(ww, i, j, j1, wir, wjr)+df(vv, i, j, j1, wiz, wjz)))-Yt*dT[i][j]-Yp*ch[i][j];
	  z[j]+=Yq*df(vv, i, j, j1, wiz, wjz)+Yb*si*(2*ww[i][j]+rk[i][j]*df(ww, i, j, j1, wir, wjr))-Yt*dT[i][j]-Yp*cz[i][j];
	  b[j]+=Yp/2*(rk[i][j]*df(ww, i, j, j1, wiz, wjz)+df(vv, i, j, j1, wir, wjr))-Yp*cb[i][j];
	}
	else{
	  r[j]+=Yq*df(uu, i, j, j1, wir, wjr)+Yb*si*(ww[i][j]+df(vv, i, j, j1, wiz, wjz))-Yt*dT[i][j]-Yp*cr[i][j];
	  h[j]+=Yq*ww[i][j]+Yb*si*(df(uu, i, j, j1, wir, wjr)+df(vv, i, j, j1, wiz, wjz))-Yt*dT[i][j]-Yp*ch[i][j];
	  z[j]+=Yq*df(vv, i, j, j1, wiz, wjz)+Yb*si*(ww[i][j]+df(uu, i, j, j1, wir, wjr))-Yt*dT[i][j]-Yp*cz[i][j];
	  b[j]+=Yp/2*(df(uu, i, j, j1, wiz, wjz)+df(vv, i, j, j1, wir, wjr))-Yp*cb[i][j];
	}
	  }
	}


	if(false){
      double P0=0; // stress at boundary (=-pressure)
      for(int i=1; i<DSN-1; i++){ // inner wall / hole center
	int j=s[i].ice_jr;
	double & R = s[i].hole_R, dR=s[i].hole_dR;
	double R0=R-dR, T0=0;

	if(s[i].hole_R>Rz){ // open hole
	  s[i].ice_r[j]=P0; // r=-P
	  s[i].ice_b[j]=0;  // b=0
	}
      }

      for(int i=1; i<DSN-1; i++){ // top of ice and horizontal shelf surfaces
	double & R = s[i].hole_R, dR=s[i].hole_dR;
	double R0=R-dR, T0=0;
	for(int j1=s[i].ice_jr, j=j1+1; j<IRN-1; j++){
	  //if(i==0 || rk[i][j] < max(s[i-1].hole_R, s[i+1].hole_R)){
	  if(i==0 || j <= max(s[i-1].ice_jr, s[i+1].ice_jr)){
	    s[i].ice_b[j]=0;  // b=0
	    s[i].ice_z[j]=P0; // z=-P
	  }
	}
      }
	}
      }

      /*
      for(int i=dhole-1; i>0; i--){
	double & R = s[i].hole_R, dR=s[i].hole_dR;
	double * y = s[i].ice_y;
	double R0=R-dR;

	double * du = s[i].ice_du;
	double * dv = s[i].ice_dv;
	double * u = s[i].ice_u;
	double * v = s[i].ice_v;
	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * b = s[i].ice_b;
	double * d = s[i].ice_d;

	double T[IRN], To=0, ro=0;
	double * t = s[i].ice_t;

	int j0=s[i].ice_jr, j1=JR(R, u, j0); s[i].ice_jr=j1;

	{
	  double dP=0;

	  if(R>Rz){
	    double delta=916.7/999.84; // at 0 C
	    double eta=1/delta-1; // Volumetric expansion factor of freezing water (~9%)
	    double Kw=1.96e9-7.15*min(0., r[j1]); // Bulk modulus of liquid water, Pa (Tait's Equation)
	    dP=-(eta*(R0+dR/2)*dR+R0*du[j1])/(1+Yp/(2*Kw));
	  }

	  res[i]=dP, tos[i]=R0;
	}
      }
      */

      double dP=0, dR=0;
      for(int i=DSN-1, k=i; i>=0; i--){
	double & R = s[i].hole_R;
	double * y = s[i].ice_y;

	double * du = s[i].ice_du;
	double * dv = s[i].ice_dv;
	double * u = s[i].ice_u;
	double * v = s[i].ice_v;
	double * r = s[i].ice_r;
	double * h = s[i].ice_h;
	double * z = s[i].ice_z;
	double * b = s[i].ice_b;
	double * d = s[i].ice_d;

	int j1=s[i].ice_jr;

	/*
	if(i<k) k=i;
	if(i==k) dP=0, dR=0;
	for(; k>=0 && s[k].hole_R>Rz; k--) dP+=res[k], dR+=sq(tos[k]);
	if(k<0) dP=0, dR=0;

	double pp=dR>0?sq(R)*dP/dR:0;

	for(int j=j1; j<IRN; j++){
	  double Rj=RJ(j, R, u, j1);
	  double pu=pp/Rj, er=Yp*pu/Rj;
	  du[j]+=pu;
	  r[j]-=er;
	  h[j]+=er;
	}
	*/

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
	      double vj=dv[j], uj=du[j], w;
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
		if(strh) vj*=q*w/uj, uj=q*w; // comment out here to use du[j] directly
	      }
	      u[j]+=uj;
	      v[j]+=vj;
	    } // TODO: move this to before stresses are incremented (to scale them as needed as well)
	    if(u[j1]>dex){
	      dex=u[j1];
	      if(dex>deo) cerr<<"Max grid compression buffer exceeded: "<<dex<<" "<<deo<<endl;
	    }
	  }
	}

	if(R>Rz){
	  if(strh) R+=du[j1];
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
	  double * du = s[i].ice_du;
	  double * dv = s[i].ice_dv;
	  double * u = s[i].ice_u;
	  double * v = s[i].ice_v;
	  double * r = s[i].ice_r;
	  double * h = s[i].ice_h;
	  double * z = s[i].ice_z;
	  double * b = s[i].ice_b;
	  double * d = s[i].ice_d;

	  cout<<"AA "<<count<<" "<<i<<" "<<s[i].ice_jr<<endl;
	  for(int j1=s[i].ice_jr, j=j1; j<IRN; j++){
	    cout<<"OO "<<count<<" "<<i<<" "<<j<<" "<<du[j]<<" "<<dv[j]<<" "<<u[j]<<" "<<v[j]<<" "<<r[j]<<" "<<h[j]<<" "<<z[j]<<" "<<b[j]<<endl;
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
      t+=dt;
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
