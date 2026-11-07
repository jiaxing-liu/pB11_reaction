#include "fusion_flux_volume_diagnostic.h"
#include "fusion_flux_field.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace {
using L=long double;
struct Pair { L value, derivative; };
struct Metrics {
 bool axis=false;
 int count=0,orientation=0;
 L volume=0,derivative=0;
 double min_jacobian=0;
};

Pair hermite(L y0,L y1,L d0,L d1,L h,L t){
 if(t==0)return {y0,d0};
 if(t==1)return {y1,d1};
 const L t2=t*t,t3=t2*t;
 return {(2*t3-3*t2+1)*y0+(t3-2*t2+t)*h*d0+(-2*t3+3*t2)*y1+(t3-t2)*h*d1,
  ((6*t2-6*t)*y0+(-6*t2+6*t)*y1)/h+(3*t2-4*t+1)*d0+(3*t2-2*t)*d1};
}

int compute_metrics(int n,int m,const double*x,const double*a,const double*d,
 const double*F,const double*C,int core,double q,Metrics&result){
 result={};
 if(n<3||n>10000||m<1||m>64||core<1||core>=n-1)
  return PB11_STATUS_OUT_OF_RANGE;
 if(!x||!a||!d||!F||!C||!std::isfinite(q))
  return PB11_STATUS_INVALID_ARGUMENT;
 /* Validate the supplied snapshot through the public field evaluator before
  * the axis fast path. This keeps all input/domain/conditioning checks shared
  * with the field API and makes the diagnostic reentrant and stateless. */
 fusion_flux_field_value_v1 value{};
 int rc=fusion_c_flux_field_eval(n,m,x,a,d,F,C,x[core],0,&value);
 if(rc)return rc;
 if(q==0){result.axis=true;result.count=1;return PB11_STATUS_OK;}
 rc=fusion_c_flux_field_eval(n,m,x,a,d,F,C,q,0,&value);
 if(rc)return rc;
 const int stride=1+2*m;
 int interval=std::min(int(std::upper_bound(x,x+n,q)-x)-1,n-2);
 const L h=L(x[interval+1])-L(x[interval]);
 const L t=(L(q)-L(x[interval]))/h;
 if(!(h>0))return PB11_STATUS_INVALID_ARGUMENT;
 int count=1;
 while(count<=3*m)count*=2;
 std::array<L,65> radius{},radius_xi{},zmode{},zmode_xi{};
 const L pi=std::acos(-1.L);
 L volume_sum=0,derivative_sum=0;
 int orientation=0;
 double min_jacobian=std::numeric_limits<double>::max();
 for(int j=0;j<count;++j){
  const L theta=2*pi*j/count;
  if(j){
   rc=fusion_c_flux_field_eval(n,m,x,a,d,F,C,q,double(theta),&value);
   if(rc)return rc;
  }
  const double J=value.signed_jacobian_m3;
  const int sign=J>0?1:(J<0?-1:0);
  if(!sign||(orientation&&sign!=orientation))return PB11_STATUS_NUMERICAL_FAILURE;
  orientation=sign;
  min_jacobian=std::min(min_jacobian,std::abs(J));
  for(int k=0;k<=m;++k){
   const Pair r=hermite(a[interval*stride+k],a[(interval+1)*stride+k],
                         d[interval*stride+k],d[(interval+1)*stride+k],h,t);
   const Pair z=hermite(a[interval*stride+m+k],a[(interval+1)*stride+m+k],
                         d[interval*stride+m+k],d[(interval+1)*stride+m+k],h,t);
   radius[k]=r.value;radius_xi[k]=r.derivative;
   zmode[k]=z.value;zmode_xi[k]=z.derivative;
  }
  L R=radius[0],Rx=radius_xi[0],Ztheta=0,Ztheta_xi=0;
  for(int k=1;k<=m;++k){
   const L c=std::cos(k*theta);
   R+=radius[k]*c;Rx+=radius_xi[k]*c;
   Ztheta+=k*zmode[k]*c;Ztheta_xi+=k*zmode_xi[k]*c;
  }
  /* The field evaluator is the source of truth for R and Z_theta; the
   * explicit reconstruction supplies the radial derivative of Z_theta, which
   * the legacy field ABI intentionally does not expose. */
  if(std::abs(double(R)-value.R_m)>1e-11*std::max(1.,std::abs(value.R_m))||
     std::abs(double(Rx)-value.R_xi_m)>1e-10*std::max(1.,std::abs(value.R_xi_m))||
     std::abs(double(Ztheta)-value.Z_theta_m)>1e-11*std::max(1.,std::abs(value.Z_theta_m)))
   return PB11_STATUS_NUMERICAL_FAILURE;
  volume_sum+=R*R*Ztheta;
  derivative_sum+=2*R*Rx*Ztheta+R*R*Ztheta_xi;
 }
 const L factor=2*pi*pi/count;
 result.count=count;result.orientation=orientation;result.min_jacobian=min_jacobian;
 result.volume=factor*volume_sum;result.derivative=factor*derivative_sum;
 if(!std::isfinite(result.volume)||!std::isfinite(result.derivative)||
    std::abs(result.volume)>std::numeric_limits<double>::max()||
    std::abs(result.derivative)>std::numeric_limits<double>::max()||
    result.volume==0||(result.volume>0?1:-1)!=orientation||
    static_cast<double>(result.volume)==0)
  return PB11_STATUS_NUMERICAL_FAILURE;
 return PB11_STATUS_OK;
}
}

extern "C" int fusion_c_flux_core_enclosed_volume_diagnostic_v1(
 int n,int m,const double*x,const double*a,const double*d,const double*F,
 const double*C,int core,double q,fusion_flux_volume_diagnostic_v1*out) {
 if(!out)return PB11_STATUS_NULL_OUTPUT;
 *out={};
 try {
  Metrics metrics;
  const int rc=compute_metrics(n,m,x,a,d,F,C,core,q,metrics);
  if(rc)return rc;
  out->version=1;out->angular_nodes=metrics.count;
  out->boundary_orientation=metrics.orientation;
  out->signed_volume_m3=static_cast<double>(metrics.volume);
  out->absolute_volume_m3=std::abs(out->signed_volume_m3);
  out->min_abs_boundary_jacobian_m3=metrics.min_jacobian;
  return PB11_STATUS_OK;
 }catch(...){*out={};return PB11_STATUS_EXCEPTION;}
}

extern "C" int fusion_c_flux_core_geometry_diagnostic_v1(
 int n,int m,const double*x,const double*a,const double*d,const double*F,
 const double*C,int core,double q,fusion_flux_geometry_diagnostic_v1*out) {
 if(!out)return PB11_STATUS_NULL_OUTPUT;
 *out={};
 try {
  Metrics metrics;
  const int rc=compute_metrics(n,m,x,a,d,F,C,core,q,metrics);
  if(rc)return rc;
  out->version=1;out->angular_nodes=metrics.count;
  out->boundary_orientation=metrics.orientation;
  out->signed_volume_m3=static_cast<double>(metrics.volume);
  out->absolute_volume_m3=std::abs(out->signed_volume_m3);
  out->signed_dvolume_dxi_m3=static_cast<double>(metrics.derivative);
  out->absolute_dvolume_dxi_m3=metrics.orientation*static_cast<double>(metrics.derivative);
  out->min_abs_boundary_jacobian_m3=metrics.min_jacobian;
  return PB11_STATUS_OK;
 }catch(...){*out={};return PB11_STATUS_EXCEPTION;}
}
