#include "fusion_pb_source_bridge.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>
int main() {
    constexpr double mev=1.602176634e-13, kev=1.602176634e-16;
    const std::vector<double> edges={0, .5*mev, 1.0*mev, 2.0*mev, 4.0*mev, 8.0*mev};
    const double A=8.68*mev, q=.35*A;
    fusion_pb_source_node_v1 cold{{170*kev/(1.0+11.0/1.0)},1.0};
    double birth[5]{}; fusion_pb_source_bridge_v1 out{};
    int s=fusion_c_pb_source_composition_grid(1,0,1,&cold,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,&out);
    if(s || out.node_count!=1 || !(out.reaction_weight>0) || std::abs(out.source.mapped_number+out.source.below_number+out.source.above_number-3)>1e-10) return 1;
    fusion_pb_source_node_v1 hot[3]={{.05*mev,.2},{.15*mev,.3},{.40*mev,.5}};
    s=fusion_c_pb_source_composition_grid(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,&out);
    if(s || out.node_count!=3 || std::abs(out.source.mapped_number+out.source.below_number+out.source.above_number-3)>1e-10 || std::abs(out.source.mapped_energy_J+out.source.below_energy_J+out.source.above_energy_J-A)>1e-10*A) return 2;
    s=fusion_c_pb_source_composition_grid_policy(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,FUSION_PB_UNRESOLVED_REPORT_ONLY,0.0,&out);
    if(s || !(out.narrow_remainder_fraction+out.other_remainder_fraction>0.0)) return 4;
    const double unresolved = out.narrow_remainder_fraction + out.other_remainder_fraction;
    s=fusion_c_pb_source_composition_grid_policy(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,FUSION_PB_UNRESOLVED_REJECT,0.0,&out);
    if(s!=PB11_STATUS_OUT_OF_RANGE || out.reaction_weight!=0.0 || birth[0]!=0.0) return 5;
    // The reject gate is strict: a tolerance equal to the reported unresolved
    // fraction is accepted, while the immediately smaller representable value
    // still rejects. This protects the public boundary contract from accidental
    // >=/rounding changes.
    if (!(unresolved > 0.0 && unresolved < 1.0)) return 6;
    s=fusion_c_pb_source_composition_grid_policy(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,FUSION_PB_UNRESOLVED_REJECT,unresolved,&out);
    if(s!=PB11_STATUS_OK || out.reaction_weight<=0.0) return 7;
    const double below=std::nextafter(unresolved,0.0);
    s=fusion_c_pb_source_composition_grid_policy(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,FUSION_PB_UNRESOLVED_REJECT,below,&out);
    if(s!=PB11_STATUS_OUT_OF_RANGE || out.reaction_weight!=0.0) return 8;
    std::fill(birth,birth+5,1.0);
    s=fusion_c_pb_source_composition_grid_policy(1,0,3,hot,.051,1.0,.20,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),birth,77,std::numeric_limits<double>::quiet_NaN(),&out);
    if(s!=PB11_STATUS_INVALID_ARGUMENT || out.reaction_weight!=0.0 || birth[0]!=0.0) return 9;
    double bad[5]; fusion_pb_source_bridge_v1 z{};
    if(fusion_c_pb_source_composition_grid(1,0,3,hot,.051,1.0,-.1,A,q,13,0,.001*mev,.71,.43,8,8,5,edges.data(),bad,&z)==PB11_STATUS_OK) return 3;
    std::cout << "PASS: pB source composition bridge node weighting and three-alpha closure\n";
    return 0;
}
