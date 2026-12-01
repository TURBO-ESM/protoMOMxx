// Tests for the Fortran edit descriptor formatting, src/framework/MOM_fortran_format.hpp.
// The expected strings are what gfortran writes for the same descriptors.

#include <limits>

#include <gtest/gtest.h>

#include "MOM_fortran_format.hpp"

namespace ff = MOM::fortran_format;

TEST(FortranFormatTest, ES) {
  EXPECT_EQ(ff::es(1.0, 12, 6), "1.000000E+00");
  EXPECT_EQ(ff::es(0.0, 12, 6), "0.000000E+00");
  EXPECT_EQ(ff::es(1234.5678, 12, 6), "1.234568E+03");
  EXPECT_EQ(ff::es(1.0e-5, 9, 2), " 1.00E-05");
  EXPECT_EQ(ff::es(-1.0e-5, 9, 2), "-1.00E-05");
  EXPECT_EQ(ff::es(86400.0, 8, 2), "8.64E+04");
}

TEST(FortranFormatTest, ESNegativeZeroKeepsItsSign) {
  EXPECT_EQ(ff::es(-0.0, 11, 4), "-0.0000E+00");
}

TEST(FortranFormatTest, ESThreeDigitExponentDropsTheE) {
  EXPECT_EQ(ff::es(1.0e100, 12, 6), "1.000000+100");
  EXPECT_EQ(ff::es(1.0e-100, 12, 6), "1.000000-100");
}

TEST(FortranFormatTest, ESTooWideIsAsterisks) {
  // A negative value needs 13 characters in ES12.6.
  EXPECT_EQ(ff::es(-1.0, 12, 6), "************");
}

TEST(FortranFormatTest, ESNonFinite) {
  EXPECT_EQ(ff::es(std::numeric_limits<double>::quiet_NaN(), 12, 6), "         NaN");
  EXPECT_EQ(ff::es(std::numeric_limits<double>::infinity(), 12, 6), "    Infinity");
}

TEST(FortranFormatTest, F) {
  EXPECT_EQ(ff::f(0.0, 12, 3), "       0.000");
  EXPECT_EQ(ff::f(10.0, 12, 3), "      10.000");
  EXPECT_EQ(ff::f(0.5, 8, 5), " 0.50000");
  EXPECT_EQ(ff::f(0.123456, 8, 5), " 0.12346");
}

TEST(FortranFormatTest, FDropsTheLeadingZeroWhenNarrow) {
  EXPECT_EQ(ff::f(0.5, 6, 5), ".50000");
  EXPECT_EQ(ff::f(-0.5, 7, 5), "-.50000");
}

TEST(FortranFormatTest, FTooWideIsAsterisks) {
  EXPECT_EQ(ff::f(123.0, 8, 5), "********");
}

TEST(FortranFormatTest, I) {
  EXPECT_EQ(ff::i(0, 6), "     0");
  EXPECT_EQ(ff::i(288, 6), "   288");
  EXPECT_EQ(ff::i(-12, 6), "   -12");
  EXPECT_EQ(ff::i(1234567, 6), "******");
}

TEST(FortranFormatTest, IWithMinimumDigits) {
  EXPECT_EQ(ff::i(1, 2, 2), "01");
  EXPECT_EQ(ff::i(12, 2, 2), "12");
  EXPECT_EQ(ff::i(1, 7, 4), "   0001");
  EXPECT_EQ(ff::i(2024, 7, 4), "   2024");
}

TEST(FortranFormatTest, Z16) {
  EXPECT_EQ(ff::z16(1.0), "3FF0000000000000");
  EXPECT_EQ(ff::z16(0.0), "0000000000000000");
  EXPECT_EQ(ff::z16(-2.0), "C000000000000000");
}
