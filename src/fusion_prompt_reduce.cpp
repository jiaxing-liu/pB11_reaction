#include "fusion_prompt_reduce.h"
#include <cmath>
#include <limits>
namespace {
using L=long double;
struct Sum {L s=0,c=0;void add(L x){L t=s+x;if(std::abs(s)>=std::abs(x))c+=(s-t)+x;else c+=(x-t)+s;s=t;}L value()const{return s+c;}};
bool put(L x,double&v){if(!std::isfinite(x)||x<0||x>std::numeric_limits<double>::max())return false;v=double(x);return x==0||v>0;}
}
extern "C" int fusion_c_prompt_reduce(int n,const fusion_prompt_weight_v1*items,fusion_prompt_totals_v1*out){
 if(!out)return PB11_STATUS_NULL_OUTPUT;
 *out={};
 if(n<0||n>1000000)return PB11_STATUS_OUT_OF_RANGE;
 if(n&&!items)return PB11_STATUS_INVALID_ARGUMENT;
 Sum ns[3],es[3];
 for(int i=0;i<n;++i){
  const auto&r=items[i];if(r.api_status)return r.api_status;
  if(r.outcome<0||r.outcome>2||!std::isfinite(r.number_weight)||!std::isfinite(r.kinetic_energy_J)||r.number_weight<0||r.kinetic_energy_J<0)return PB11_STATUS_INVALID_ARGUMENT;
  ns[r.outcome].add(r.number_weight);es[r.outcome].add(L(r.number_weight)*r.kinetic_energy_J);
 }
 fusion_prompt_totals_v1 result{};Sum nt,et;
 for(int k=0;k<3;++k){nt.add(ns[k].value());et.add(es[k].value());if(!put(ns[k].value(),result.number[k])||!put(es[k].value(),result.energy_J[k]))return PB11_STATUS_NUMERICAL_FAILURE;}
 L N=nt.value(),E=et.value();
 if(!put(N,result.total_number)||!put(E,result.total_energy_J))return PB11_STATUS_NUMERICAL_FAILURE;
 if(N>0){
  if(!put(ns[2].value()/N,result.number_fraction_low)||!put((ns[2].value()+ns[0].value())/N,result.number_fraction_high))return PB11_STATUS_NUMERICAL_FAILURE;
  result.number_fraction_defined=1;
 }
 if(E>0){
  if(!put(es[2].value()/E,result.energy_fraction_low)||!put((es[2].value()+es[0].value())/E,result.energy_fraction_high))return PB11_STATUS_NUMERICAL_FAILURE;
  result.energy_fraction_defined=1;
 }
 *out=result;return 0;
}

extern "C" int fusion_c_prompt_classification_rate(
 double horizon_s,const fusion_prompt_totals_v1*totals,
 fusion_prompt_classification_rate_v1*out){
 if(!out)return PB11_STATUS_NULL_OUTPUT;
 *out={};
 if(!totals||!std::isfinite(horizon_s)||horizon_s<=0)return PB11_STATUS_INVALID_ARGUMENT;
 auto valid_fraction=[](double value){return std::isfinite(value)&&value>=0&&value<=1;};
 if(!std::isfinite(totals->total_number)||totals->total_number<0||
    !std::isfinite(totals->total_energy_J)||totals->total_energy_J<0||
    (totals->number_fraction_defined!=0&&totals->number_fraction_defined!=1)||
    (totals->energy_fraction_defined!=0&&totals->energy_fraction_defined!=1))
  return PB11_STATUS_INVALID_ARGUMENT;
 if(totals->number_fraction_defined&&(!valid_fraction(totals->number_fraction_low)||
                              !valid_fraction(totals->number_fraction_high)||
                              totals->number_fraction_low>totals->number_fraction_high))
  return PB11_STATUS_INVALID_ARGUMENT;
 if(totals->energy_fraction_defined&&(!valid_fraction(totals->energy_fraction_low)||
                              !valid_fraction(totals->energy_fraction_high)||
                              totals->energy_fraction_low>totals->energy_fraction_high))
  return PB11_STATUS_INVALID_ARGUMENT;
 auto rate=[](double fraction,double horizon,double&value){
  const long double result=static_cast<long double>(fraction)/horizon;
  if(!std::isfinite(result)||result<0||result>std::numeric_limits<double>::max())return false;
  value=static_cast<double>(result);
  return result==0||value>0;
 };
 fusion_prompt_classification_rate_v1 result{};
 if(totals->number_fraction_defined){
  if(!rate(totals->number_fraction_low,horizon_s,result.number_rate_low_s_inv)||
     !rate(totals->number_fraction_high,horizon_s,result.number_rate_high_s_inv))return PB11_STATUS_NUMERICAL_FAILURE;
  result.number_defined=1;
 }
 if(totals->energy_fraction_defined){
  if(!rate(totals->energy_fraction_low,horizon_s,result.energy_rate_low_s_inv)||
     !rate(totals->energy_fraction_high,horizon_s,result.energy_rate_high_s_inv))return PB11_STATUS_NUMERICAL_FAILURE;
  result.energy_defined=1;
 }
 *out=result;return 0;
}
