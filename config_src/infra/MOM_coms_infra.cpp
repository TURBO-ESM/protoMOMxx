/// @file MOM_coms_infra.cpp
/// @brief The reductions across PEs, forwarded to TIM.

#include "MOM_coms_infra.hpp"

#include "tim_coms_infra.hpp"

namespace MOM {

int num_PEs() { return TIM::npes(); }

bool is_root_pe() { return TIM::pe() == TIM::root_pe(); }

void sum_across_PEs(int &value) { TIM::sum(value); }

void sum_across_PEs(const std::span<amrex::Long> values) { TIM::sum(values); }

void sum_across_PEs(const std::span<amrex::Real> values) { TIM::sum(values); }

void max_across_PEs(const std::span<amrex::Real> values) { TIM::max(values); }

} // namespace MOM
