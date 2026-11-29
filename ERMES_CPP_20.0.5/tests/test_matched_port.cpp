// Unit test for the matched Gaussian-beam port ( COMPLEX_NEUMANN_FLOW[ 5 ] = 4 ) of GenericRobin_1eg/_2eg_FullWave.
// Random triangles, beam directions and polarisations; the beam is locally a plane wave ( K0 h ~ 1e-7; waist 1e12 h, so the Rayleigh length is ~1e17 h and the Gouy phase is constant on the face ),
// so its field is a constant E0 on the face. With G = K_3 / ( -jK/mu ) ( the face Gram matrix ) and
// m( a ) = int N . a dS ( obtained from the value-3 sources of two polarisations ), it checks
//   stiffness : K_4 G^-1 m( a ) = -jK/mu m( T a )  for tangential a, and K_4 symmetric
//   source    : b_4 = jK/mu m( ( C_p E0 )_t ),   C_p = C - ( n n - I ) - T
//   fallback  : K_4 = K_3 and b_4 = b_3 exactly when | k.n | < 0.5
//   exit face : b_4 = 0 when k.n >= 0.5 ( the beam leaves through the face )
// with T = |k.n| ( I - n n ) + k_t k_t / |k.n|. Build and run with: make test ( in unix/ )
#include "../ERMES/GenericRobin_1eg_FullWave.h"
#include "../ERMES/GenericRobin_2eg_FullWave.h"
#include "../includes/variables.h"
#include "../includes/constant_property.h"
#include <cstdio>
#include <random>
using namespace Kratos;
typedef std::complex<double> cd;
static std::mt19937 rng(7); static std::uniform_real_distribution<double> U(-1,1);
struct V3{double x[3]; double&operator[](int i){return x[i];} double operator[](int i)const{return x[i];}};
V3 v3(double a,double b,double c){V3 v; v[0]=a;v[1]=b;v[2]=c; return v;}
double dot(const V3&a,const V3&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V3 cross(const V3&a,const V3&b){return v3(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]);}
V3 add(const V3&a,const V3&b,double s=1){return v3(a[0]+s*b[0],a[1]+s*b[1],a[2]+s*b[2]);}
V3 scl(const V3&a,double s){return v3(s*a[0],s*a[1],s*a[2]);}
V3 unit(const V3&a){return scl(a,1/sqrt(dot(a,a)));}
V3 rnd(){return v3(U(rng),U(rng),U(rng));}
V3 tang(const V3&a,const V3&n){return add(a,n,-dot(a,n));}
// Dense complex solve ( partial pivoting )
std::vector<cd> solve(std::vector<std::vector<cd> > A,std::vector<cd> b){int n=b.size();
  for(int c=0;c<n;c++){int p=c;for(int r=c+1;r<n;r++)if(std::abs(A[r][c])>std::abs(A[p][c]))p=r; std::swap(A[c],A[p]);std::swap(b[c],b[p]);
    for(int r=c+1;r<n;r++){cd f=A[r][c]/A[c][c];for(int k=c;k<n;k++)A[r][k]-=f*A[c][k];b[r]-=f*b[c];}}
  std::vector<cd> x(n);for(int r=n-1;r>=0;r--){cd s=b[r];for(int k=r+1;k<n;k++)s-=A[r][k]*x[k];x[r]=s/A[r][r];}return x;}
double rel(const std::vector<cd>&a,const std::vector<cd>&b){double d=0,m=0;for(size_t i=0;i<a.size();i++){d=std::max(d,std::abs(a[i]-b[i]));m=std::max(m,std::abs(b[i]));}return d/(m>0?m:1);}

const double W = 30.0;     // angular frequency: K0 = 1e-7 1/m for a face of size ~1 m

// Stiffness and residual of one face element for the given flag, beam direction and polarisation
template<class TElem> void get(std::vector<Node::Pointer>&nodes,double flag,const V3&k,const V3&pol,Matrix<cd>&K,Vector<cd>&b){
  Properties::Pointer P(new Properties());
  Vector<double> S(6,0.0),NF(6,0.0),I1(2,0.0),I2(2,0.0);
  for(int i=0;i<3;i++){S[i]=pol[i];S[i+3]=k[i];}
  NF[3]=1.0; NF[5]=flag; I2[0]=1e12; I2[1]=1e12;    // unit amplitude along pol, waist 1e12 m centred at the origin
  typedef PropertyFunction<Vector<double> >::Pointer PF; typedef ConstantProperty<Vector<double> > CP;
  P->SetProperty(SINUSOIDAL_SURFACE_CURRENT,PF(new CP(S))); P->SetProperty(COMPLEX_NEUMANN_FLOW,PF(new CP(NF)));
  P->SetProperty(COMPLEX_IBC,PF(new CP(I1)));               P->SetProperty(COMPLEX_IBC_2o,PF(new CP(I2)));
  TElem e(nodes,P); e.SetFrequency(W);
  e.GetStiffnessMatrix(K);
  int n=K.RowsNumber(); b.resize(n); for(int i=0;i<n;i++) b[i]=cd(0.0,0.0);
  Vector< Vector<double> > flux; e.GetResidualVector_Flux(flux,b);
}

template<class TElem> int test(const char*name,int nNodes,int nFaces){
  int fails=0; double worstK=0,worstB=0,worstExit=0; int nMatched=0,nFall=0,nExit=0;
  const double eo=8.8541878176e-12, mo=3.14159265358979*4.0e-7; const cd jKmu(0.0,W*sqrt(eo/mo));
  for(int t=0;t<nFaces;t++){
    V3 P1=rnd(),P2=add(P1,rnd()),P3=add(P1,rnd()), Pv[3]={P1,P2,P3};
    std::vector<Node::Pointer> nodes; for(int i=0;i<nNodes;i++){V3 p=Pv[i%3]; nodes.push_back(Node::Pointer(new Node(i+1,p[0],p[1],p[2])));}
    V3 n=unit(cross(add(P3,P1,-1),add(P2,P1,-1)));     // ERMES's exterior normal, ( P3 - P1 ) x ( P2 - P1 )
    // k.n by kind: incoming matched ( -1 .. -0.5 ), fallback ( -0.49 .. 0.49 ), exit ( 0.5 .. 1 )
    int kind=t%3; double kn = kind==0 ? -0.5-0.5*std::abs(U(rng)) : kind==1 ? 0.49*U(rng) : 0.5+0.5*std::abs(U(rng));
    V3 tt=unit(tang(rnd(),n)); V3 k=unit(add(scl(n,kn),tt,sqrt(1-kn*kn)));
    V3 p=unit(tang(rnd(),k)); V3 q=cross(k,p);
    Matrix<cd> K3,K4,Kq; Vector<cd> b3p,b3q,b4p;
    get<TElem>(nodes,3.0,k,p,K3,b3p); get<TElem>(nodes,3.0,k,q,Kq,b3q); get<TElem>(nodes,4.0,k,p,K4,b4p);
    int N=K3.RowsNumber(); std::vector<int> I; for(int i=0;i<N;i++) if(std::abs(K3[i][i])>0) I.push_back(i); int m=I.size();
    if(kind==1){
      double d=0; for(int i=0;i<N;i++){d=std::max(d,std::abs(b4p[i]-b3p[i])); for(int j=0;j<N;j++) d=std::max(d,std::abs(K4[i][j]-K3[i][j]));}
      if(d!=0){printf("FAIL %s fallback face %d k.n=%.3f differs by %g\n",name,t,kn,d);fails++;} nFall++; continue; }
    if(kind==2){
      double mb=0,m3=0; for(int i=0;i<N;i++){mb=std::max(mb,std::abs(b4p[i])); m3=std::max(m3,std::abs(b3p[i]));}
      double d=mb/m3; worstExit=std::max(worstExit,d); if(d>1e-6){printf("FAIL %s exit face %d k.n=%.3f |b4|/|b3| %g\n",name,t,kn,d);fails++;}
      nExit++; continue; }
    // Matched face. Tangential frame ( u, w ) and the maps ( C e )_t and T a
    V3 u=tt, w=cross(n,u);
    auto Ct=[&](const V3&e){ V3 r; for(int i=0;i<3;i++){r[i]=0; for(int j=0;j<3;j++) r[i]+=( n[i]*n[j]-(i==j) - ( k[i]*n[j]-(i==j)*kn ) )*e[j];} return tang(r,n); };
    auto T=[&](const V3&a){ V3 kt=tang(k,n); double c=std::abs(kn); return add(scl(tang(a,n),c),kt,dot(kt,a)/c); };
    V3 cp=Ct(p), cq=Ct(q);
    // m( a ) = int N . a dS for tangential a, as a combination of m( Ct p ) = b3p / jKmu and m( Ct q ) = b3q / jKmu
    auto M=[&](const V3&a){ double A11=dot(cp,u),A12=dot(cq,u),A21=dot(cp,w),A22=dot(cq,w),a1=dot(a,u),a2=dot(a,w),det=A11*A22-A12*A21;
      double al=(a1*A22-a2*A12)/det, be=(A11*a2-A21*a1)/det; std::vector<cd> r(m); for(int i=0;i<m;i++) r[i]=(al*b3p[I[i]]+be*b3q[I[i]])/jKmu; return r; };
    std::vector<std::vector<cd> > G(m,std::vector<cd>(m)); for(int i=0;i<m;i++)for(int j=0;j<m;j++) G[i][j]=K3[I[i]][I[j]]/(-jKmu);
    for(V3 a: {u,w}){
      std::vector<cd> x=solve(G,M(a)),lhs(m),rhs=M(T(a));
      for(int i=0;i<m;i++){lhs[i]=0; for(int j=0;j<m;j++) lhs[i]+=K4[I[i]][I[j]]*x[j]; rhs[i]*=-jKmu;}
      double d=rel(lhs,rhs); worstK=std::max(worstK,d); if(d>1e-6){printf("FAIL %s stiffness face %d k.n=%.3f rel %g\n",name,t,kn,d);fails++;} }
    double asym=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) asym=std::max(asym,std::abs(K4[i][j]-K4[j][i]));
    if(asym!=0){printf("FAIL %s stiffness not symmetric face %d: %g\n",name,t,asym);fails++;}
    V3 cpp=add(add(cp,tang(p,n)),T(p),-1);             // ( C_p p )_t = ( C p )_t + p_t - T p
    std::vector<cd> pred=M(cpp),got(m); for(int i=0;i<m;i++){pred[i]*=jKmu; got[i]=b4p[I[i]];}
    double d=rel(got,pred); worstB=std::max(worstB,d); if(d>1e-6){printf("FAIL %s source face %d k.n=%.3f rel %g\n",name,t,kn,d);fails++;}
    nMatched++;
  }
  printf("%s: %d matched faces ( stiffness rel %.1e, source rel %.1e ), %d fallback ( exact ), %d exit ( |b4|/|b3| %.1e )\n",
         name,nMatched,worstK,worstB,nFall,nExit,worstExit);
  return fails;
}

int main(){
  int fails=0;
  fails+=test<GenericRobin_1eg_FullWave>("GenericRobin_1eg",6,60);
  fails+=test<GenericRobin_2eg_FullWave>("GenericRobin_2eg",10,60);
  printf("fails=%d\n",fails); return fails;
}
