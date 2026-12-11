// Tests for the reductions across PEs and the reproducing sums,
// src/framework/MOM_coms.cpp. The sums need fields on a domain, which live
// on the infra layer, hence the main() below. The tests also run on 2 ranks
// (test_MOM_coms_mpi).

#include <cmath>
#include <limits>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>

#include "MOM_coms.hpp"
#include "MOM_domain_infra.hpp"
#include "MOM_infra.hpp"
#include "MOM_logger.hpp"

namespace {

constexpr int ni = 44;  // double_gyre's NIGLOBAL
constexpr int nj = 40;  // double_gyre's NJGLOBAL
constexpr int nk = 3;

/// @brief A domain of ni x nj cells split into n_boxes boxes.
MOM::Domain make_test_domain(const int n_boxes) {
  return MOM::Domain({.ni_global = ni, .nj_global = nj, .ni_halo = 2, .nj_halo = 2,
                      .n_boxes = n_boxes});
}

/// @brief Fill the valid points of a field with i + 100 j + 10000 k, which
/// any sum adds exactly, and its ghost cells with a large value that a sum
/// over the valid points must not see.
void fill_integers(amrex::MultiFab &mf) {
  mf.setVal(1.0e10);
  for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
    const amrex::Array4<amrex::Real> a = mf.array(mfi);
    amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      a(i, j, k) = i + 100.0 * j + 10000.0 * k;
    });
  }
}

/// @brief Fill a field with values of many magnitudes and both signs, whose
/// floating-point sum depends on the order of the additions.
void fill_irregular(amrex::MultiFab &mf) {
  for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
    const amrex::Array4<amrex::Real> a = mf.array(mfi);
    amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      a(i, j, k) = std::sin(0.37 * i + 1.3 * j + 0.11 * k) * std::pow(10.0, (i + 2 * j) % 17 - 8);
    });
  }
}

/// @brief Set one valid point of a field to a NaN.
void put_nan(amrex::MultiFab &mf) {
  for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
    const amrex::Array4<amrex::Real> a = mf.array(mfi);
    const amrex::Box bx = mfi.validbox();
    const amrex::IntVect lo = bx.smallEnd();
    amrex::ParallelFor(amrex::Box(lo, lo), [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      a(i, j, k) = std::numeric_limits<double>::quiet_NaN();
    });
  }
}

} // namespace

// The values that the EFP digits can hold exactly come back unchanged.
TEST(EFPTest, RoundTrip) {
  for (const double x : {0.0, 1.0, -1.0, 0.1, 3.141592653589793, -2.5e20, 1.0e30}) {
    EXPECT_EQ(MOM::EFP_to_real(MOM::real_to_EFP(x)), x) << x;
  }
}

// EFP sums are exact, where (1e20 + 1) - 1e20 is 0 in floating point.
TEST(EFPTest, SumsAreExact) {
  const MOM::EFP big = MOM::real_to_EFP(1.0e20);
  const MOM::EFP one = MOM::real_to_EFP(1.0);
  EXPECT_EQ(MOM::EFP_to_real((big + one) - big), 1.0);
  EXPECT_EQ(MOM::EFP_to_real(one - MOM::real_to_EFP(3.0)), -2.0);
}

TEST(EFPTest, ZeroIsTheDefault) {
  EXPECT_EQ(MOM::EFP_to_real(MOM::EFP{}), 0.0);
  EXPECT_EQ(MOM::real_to_EFP(0.0).digits(), MOM::EFP{}.digits());
}

TEST(EFPTest, NaNIsFatal) {
  EXPECT_THROW((void)MOM::real_to_EFP(std::numeric_limits<double>::quiet_NaN()),
               MOM::logger::FatalError);
}

TEST(EFPTest, OverflowIsFatal) {
  EXPECT_THROW((void)MOM::real_to_EFP(1.0e50), MOM::logger::FatalError);
}

TEST(EFPTest, SumAcrossPEs) {
  MOM::EFP half = MOM::real_to_EFP(0.5);
  MOM::EFP_sum_across_PEs(half);
  EXPECT_EQ(MOM::EFP_to_real(half), 0.5 * MOM::num_PEs());
}

// The sums of integers are exact, layer by layer, and leave out the ghost cells.
TEST(ReproducingSumTest, ExactForIntegers) {
  const MOM::Domain domain = make_test_domain(6);
  amrex::MultiFab mf = domain.make_h_field({.nk = nk});
  fill_integers(mf);

  const MOM::ReproducingSum result = MOM::reproducing_sum(mf);

  ASSERT_EQ(result.sums.size(), static_cast<std::size_t>(nk));
  double total = 0.0;
  for (int k = 0; k < nk; ++k) {
    // sum over i of i is ni(ni-1)/2, and likewise for j.
    const double expected = nj * (ni * (ni - 1) / 2.0) + 100.0 * ni * (nj * (nj - 1) / 2.0) +
                            10000.0 * k * ni * nj;
    EXPECT_EQ(result.sums[k], expected) << "layer " << k;
    total = total + expected;
  }
  EXPECT_EQ(result.sum, total);
  EXPECT_EQ(MOM::EFP_to_real(result.efp_sum), total);
}

// The sums are the same, bit for bit, however the domain is split.
TEST(ReproducingSumTest, IndependentOfLayout) {
  std::vector<MOM::ReproducingSum> results;
  for (const int n_boxes : {1, 2, 6, 11}) {
    const MOM::Domain domain = make_test_domain(n_boxes);
    amrex::MultiFab mf = domain.make_h_field({.nk = nk});
    fill_irregular(mf);
    results.push_back(MOM::reproducing_sum(mf));
  }
  for (std::size_t r = 1; r < results.size(); ++r) {
    EXPECT_EQ(results[r].sum, results[0].sum);
    EXPECT_EQ(results[r].sums, results[0].sums);
    EXPECT_EQ(results[r].efp_sum.digits(), results[0].efp_sum.digits());
  }
}

// The total is the sum of the layer sums from the top down, as in MOM6.
TEST(ReproducingSumTest, TotalIsTheSumOfTheLayers) {
  const MOM::Domain domain = make_test_domain(6);
  amrex::MultiFab mf = domain.make_h_field({.nk = nk});
  fill_irregular(mf);

  const MOM::ReproducingSum result = MOM::reproducing_sum(mf);
  double total = 0.0;
  for (const double s : result.sums) total = total + s;
  EXPECT_EQ(result.sum, total);
  EXPECT_NEAR(MOM::EFP_to_real(result.efp_sum), result.sum, 1.0e-12 * std::abs(result.sum));
}

TEST(ReproducingSumTest, FaceFieldIsFatal) {
  const MOM::Domain domain = make_test_domain(1);
  amrex::MultiFab mf = domain.make_u_field({.nk = 1});
  mf.setVal(1.0);
  EXPECT_THROW((void)MOM::reproducing_sum(mf), MOM::logger::FatalError);
}

// On more than one PE, only the PE that holds the single box has the NaN,
// and every PE must throw, or the PEs fall out of step in the collectives of
// the next test.
TEST(ReproducingSumTest, NaNIsFatal) {
  const MOM::Domain domain = make_test_domain(1);
  amrex::MultiFab mf = domain.make_h_field({.nk = 1});
  mf.setVal(1.0);
  put_nan(mf);
  EXPECT_THROW((void)MOM::reproducing_sum(mf), MOM::logger::FatalError);
}

// As NaNIsFatal, for a value too large to convert to EFP form (more than
// about 2^154).
TEST(ReproducingSumTest, ConversionOverflowIsFatal) {
  const MOM::Domain domain = make_test_domain(1);
  amrex::MultiFab mf = domain.make_h_field({.nk = 1});
  mf.setVal(1.0e50);
  EXPECT_THROW((void)MOM::reproducing_sum(mf), MOM::logger::FatalError);
}

// After a fatal error on one PE, the PEs are still in step: a sum that
// follows it is collective and correct.
TEST(ReproducingSumTest, SumAfterFatalIsInStep) {
  const MOM::Domain domain = make_test_domain(1);
  amrex::MultiFab mf = domain.make_h_field({.nk = 1});
  mf.setVal(1.0);
  put_nan(mf);
  EXPECT_THROW((void)MOM::reproducing_sum(mf), MOM::logger::FatalError);

  mf.setVal(1.0);
  const MOM::ReproducingSum r = MOM::reproducing_sum(mf);
  EXPECT_EQ(r.sum, static_cast<double>(ni * nj));
}

TEST(ComsTest, SumAndMaxAcrossPEs) {
  int one = 1;
  MOM::sum_across_PEs(one);
  EXPECT_EQ(one, MOM::num_PEs());

  // Each PE has a different value; the maximum is the root's or another's.
  amrex::Vector<amrex::Real> values{1.0, MOM::is_root_pe() ? 5.0 : 2.0};
  MOM::max_across_PEs(values);
  EXPECT_EQ(values[0], 1.0);
  EXPECT_EQ(values[1], 5.0);

  amrex::Vector<amrex::Real> sums{0.25, 1.0};
  MOM::sum_across_PEs(sums);
  EXPECT_EQ(sums[0], 0.25 * MOM::num_PEs());
  EXPECT_EQ(sums[1], 1.0 * MOM::num_PEs());
}

/// @brief Test-binary entry point: initialize GTest, bring up the
/// infrastructure layer, and run all tests.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  const MOM::Infra infra(argc, argv);
  return RUN_ALL_TESTS();
}
