#pragma once
/// @file MOM_fortran_format.hpp
/// @brief Number formatting that matches Fortran's edit descriptors (ESw.d,
///        Fw.d, Iw, Iw.m, Z16.16), so that text output can be compared with
///        MOM6's character for character.
///
/// MOM6 writes its text output (e.g. the ocean.stats file and the energy
/// lines on stdout) with Fortran format statements. printf has no direct
/// equivalent of most of them: ES drops the "E" of a three-digit exponent, F
/// drops the leading zero when the field is too narrow for it, and every
/// descriptor fills the field with asterisks when the value does not fit.
/// These functions do the same. The rounding of the decimal digits is
/// printf's, which is correct rounding, as in gfortran.

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace MOM::fortran_format {

/// @brief Right-justify a formatted value in a field, or fill the field with
/// asterisks if the value does not fit, as Fortran does.
/// @param s The formatted value.
/// @param w The field width.
/// @return The field, w characters long.
inline std::string fit(const std::string &s, const int w) {
  if (static_cast<int>(s.size()) > w) return std::string(w, '*');
  return std::string(w - s.size(), ' ') + s;
}

/// @brief The text Fortran writes for a NaN or an infinity in a field of
/// width w.
/// @param x A NaN or an infinity.
/// @param w The field width.
/// @return The field, w characters long.
inline std::string non_finite(const double x, const int w) {
  if (std::isnan(x)) return fit("NaN", w);
  if (x > 0.0) return fit(w >= 8 ? "Infinity" : "Inf", w);
  return fit(w >= 9 ? "-Infinity" : "-Inf", w);
}

/// @brief Format a real number as Fortran's ESw.d does: one nonzero digit
/// before the decimal point, d after it, and a signed two-digit exponent
/// ("1.234560E+03"). A three-digit exponent takes the place of the "E"
/// ("1.234560+103").
/// @param x The value.
/// @param w The field width.
/// @param d The number of digits after the decimal point.
/// @return The field, w characters long.
inline std::string es(const double x, const int w, const int d) {
  if (!std::isfinite(x)) return non_finite(x, w);
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.*E", d, x);
  const std::string printed(buf);
  const std::size_t e = printed.find('E');
  const int exponent = std::atoi(printed.c_str() + e + 1);
  const char sign = exponent < 0 ? '-' : '+';
  char exp_buf[16];
  if (std::abs(exponent) <= 99) {
    std::snprintf(exp_buf, sizeof(exp_buf), "E%c%02d", sign, std::abs(exponent));
  } else {
    std::snprintf(exp_buf, sizeof(exp_buf), "%c%03d", sign, std::abs(exponent));
  }
  return fit(printed.substr(0, e) + exp_buf, w);
}

/// @brief Format a real number as Fortran's Fw.d does: fixed point with d
/// digits after the decimal point. The zero before the decimal point of a
/// value below 1 in magnitude is left out when the field is too narrow for
/// it.
/// @param x The value.
/// @param w The field width.
/// @param d The number of digits after the decimal point.
/// @return The field, w characters long.
inline std::string f(const double x, const int w, const int d) {
  if (!std::isfinite(x)) return non_finite(x, w);
  char buf[400];
  std::snprintf(buf, sizeof(buf), "%.*f", d, x);
  std::string s(buf);
  if (static_cast<int>(s.size()) > w) {
    if (s.starts_with("0.")) {
      s.erase(0, 1);
    } else if (s.starts_with("-0.")) {
      s.erase(1, 1);
    }
  }
  return fit(s, w);
}

/// @brief Format an integer as Fortran's Iw does.
/// @param n The value.
/// @param w The field width.
/// @return The field, w characters long.
inline std::string i(const long long n, const int w) {
  return fit(std::to_string(n), w);
}

/// @brief Format an integer as Fortran's Iw.m does: at least m digits, with
/// leading zeros.
/// @param n The value.
/// @param w The field width.
/// @param m The minimum number of digits.
/// @return The field, w characters long.
inline std::string i(const long long n, const int w, const int m) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.*lld", m, n);
  return fit(buf, w);
}

/// @brief Format the bits of a double as Fortran's Z16.16 does: 16
/// upper-case hexadecimal digits.
/// @param x The value.
/// @return The 16 hexadecimal digits of x's bit pattern.
inline std::string z16(const double x) {
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%016llX",
                static_cast<unsigned long long>(std::bit_cast<std::uint64_t>(x)));
  return buf;
}

} // namespace MOM::fortran_format
