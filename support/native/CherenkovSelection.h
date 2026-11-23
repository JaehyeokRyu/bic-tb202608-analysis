#ifndef CHERENKOV_SELECTION_H
#define CHERENKOV_SELECTION_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace cherenkov {

// BothAbove/BothBelow describe the detector response only.  ElectronLike and
// MuonLike are retained as compatibility aliases for older macros; particle
// identity must not be inferred without the run's momentum/pressure setting.
enum class Selection {
  All,
  BothAbove,
  BothBelow,
  ElectronLike = BothAbove,
  MuonLike = BothBelow
};

inline double Peak(int length, const unsigned short *wave,
                   int pedestalSamples = 20) {
  if (!wave || length < pedestalSamples || length > 4096 ||
      pedestalSamples <= 0)
    return std::numeric_limits<double>::quiet_NaN();
  double pedestal = 0.;
  for (int i = 0; i < pedestalSamples; ++i) pedestal += wave[i];
  pedestal /= pedestalSamples;
  double peak = -std::numeric_limits<double>::infinity();
  for (int i = 0; i < length; ++i) peak = std::max(peak, pedestal - wave[i]);
  return peak;
}

inline bool PassCherenkov(double peak1, double peak2,
                          double cut1, double cut2,
                          Selection selection = Selection::ElectronLike) {
  if (!std::isfinite(peak1) || !std::isfinite(peak2)) return false;
  if (selection == Selection::All) return true;
  if (selection == Selection::BothAbove)
    return peak1 >= cut1 && peak2 >= cut2;
  return peak1 < cut1 && peak2 < cut2;
}

inline bool IsOneSided(double peak1, double peak2,
                       double cut1, double cut2) {
  if (!std::isfinite(peak1) || !std::isfinite(peak2)) return false;
  return (peak1 >= cut1) != (peak2 >= cut2);
}

} // namespace cherenkov

#endif
