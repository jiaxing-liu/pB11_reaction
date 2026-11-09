#include "fusion_birth_table.h"
#include "fusion_rate_model.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double kev=1.602176634e-16, mev=1.602176634e-13;
void need(bool v,const char*m){if(!v)throw std::runtime_error(m);}
fusion_thermal_birth_options_v1 source(){fusion_thermal_birth_options_v1 o{};o.relative_max_J=2*mev;o.cm_max_kT=40;o.ground_state_q_J=91.84*kev;o.cutoff_J=.001*mev;o.l1_fraction=.76;o.narrow_peak_fraction=.051;o.continuum_peak_scale=1;o.continuation=FUSION_ENDPOINT_S;o.pb_low=FUSION_PB_LOW_TB;o.broad_mode=13;o.relative_order=4;o.cm_order=4;o.nq=o.ncos=8;return o;}
fusion_birth_table_control_v1 control(){return {1e-4,1e-4,1e-4,1e-4,.05,.05,100000,32768,20};}
std::vector<double> edges(){std::vector<double> e(9);for(int i=0;i<=8;++i)e[i]=2.4*mev*i/8.;return e;}
std::vector<unsigned char> pack(fusion_birth_table_v1*t){size_t n=0,w=0;need(fusion_c_birth_table_pack_size(t,&n)==PB11_STATUS_OK,"pack size");std::vector<unsigned char>b(n);need(fusion_c_birth_table_pack(t,b.data(),b.size(),&w)==PB11_STATUS_OK&&w==n,"pack");return b;}
}
int main(){try{
 auto s=source();auto c=control();auto e=edges();const double lo=.5*kev,hi=lo*1.01;
 fusion_birth_table_v1 *serial=nullptr,*parallel=nullptr;
 need(fusion_c_birth_table_create(0,lo,hi,&s,&c,8,e.data(),&serial)==PB11_STATUS_OK,"serial create");
 need(fusion_c_birth_table_create_parallel(0,lo,hi,&s,&c,8,e.data(),4,&parallel)==PB11_STATUS_OK,"parallel create");
 need(serial&&parallel,"published handles");
 auto a=pack(serial),b=pack(parallel);need(a==b,"serial and parallel packed bytes are identical");
 fusion_birth_table_info_v1 ia{},ib{};need(fusion_c_birth_table_info(serial,&ia)==0&&fusion_c_birth_table_info(parallel,&ib)==0,"info");
 need(std::memcmp(&ia,&ib,sizeof ia)==0,"serial and parallel metadata are identical");
 need(ia.knots>2&&ia.direct_evaluations>5,"parallel path exercises recursive refinement tree");
 std::array<double,56> ga{},gb{};fusion_birth_coefficients_v1 ca{},cb{};
 need(fusion_c_birth_table_evaluate(serial,std::sqrt(lo*hi),8,ga.data(),&ca)==0&&fusion_c_birth_table_evaluate(parallel,std::sqrt(lo*hi),8,gb.data(),&cb)==0,"evaluate");
 need(std::memcmp(ga.data(),gb.data(),sizeof ga)==0&&std::memcmp(&ca,&cb,sizeof ca)==0,"parallel evaluation parity");
 fusion_birth_table_v1 *bad=reinterpret_cast<fusion_birth_table_v1*>(uintptr_t(1));
 need(fusion_c_birth_table_create_parallel(0,lo,hi,&s,&c,8,e.data(),0,&bad)!=PB11_STATUS_OK&&bad==nullptr,"zero workers rejected");
 bad=reinterpret_cast<fusion_birth_table_v1*>(uintptr_t(1));need(fusion_c_birth_table_create_parallel(0,lo,hi,&s,&c,8,e.data(),33,&bad)!=PB11_STATUS_OK&&bad==nullptr,"worker bound rejected");
 auto failing=c;failing.max_evaluations=4;bad=reinterpret_cast<fusion_birth_table_v1*>(uintptr_t(1));need(fusion_c_birth_table_create_parallel(0,lo,hi,&s,&failing,8,e.data(),4,&bad)!=PB11_STATUS_OK&&bad==nullptr,"evaluation failure clears output");
 fusion_c_birth_table_destroy(serial);fusion_c_birth_table_destroy(parallel);
 std::cout<<"PASS deterministic parallel birth-table parity and bounded-worker failures\n";return 0;
 }catch(const std::exception&x){std::cerr<<x.what()<<'\n';return 1;}}
