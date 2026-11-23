#pragma once
#include "support/BICCommon.h"

namespace bic {
// Gaussian fit of the peak. The reported resolution is sigma / mean.
struct Fit {
  int status = -1;
  bool valid = false;
  double low = 0, high = 0, mean = 0, meanError = 0, sigma = 0, sigmaError = 0,
         resolution = 0, resolutionError = 0, chi2 = 0;
  std::unique_ptr<TF1> function;
};
inline Fit gaussian(TH1D &h, const std::string &name, bool combined) {
  Fit x;
  x.low = std::max(0., h.GetMean() - 1.5 * h.GetRMS());
  x.high = combined ? std::min(10000., h.GetMean() + 1.5 * h.GetRMS())
                    : h.GetMean() + 1.5 * h.GetRMS();
  if (combined && (h.GetEntries() < 20 || !(h.GetMean() > 0) ||
                   !(h.GetRMS() > 0) || !(x.high > x.low)))
    return x;
  x.function = std::make_unique<TF1>(name.c_str(), "gaus", x.low, x.high);
  if (combined)
    x.function->SetParameters(h.GetMaximum(), h.GetMean(), h.GetRMS());
  auto result = h.Fit(x.function.get(), combined ? "RQ0SN" : "RQ0S");
  x.status = int(result);
  x.mean = x.function->GetParameter(1);
  x.sigma = x.function->GetParameter(2);
  x.meanError = x.function->GetParError(1);
  x.sigmaError = x.function->GetParError(2);
  x.valid = x.status == 0 && std::isfinite(x.mean) && std::isfinite(x.sigma) &&
            x.mean > 0 && x.sigma > 0 && (combined || result->IsValid());
  if (x.valid) {
    x.resolution = x.sigma / x.mean;
    x.resolutionError =
        x.resolution * std::hypot(x.meanError / x.mean, x.sigmaError / x.sigma);
    x.chi2 = x.function->GetNDF() > 0
                 ? x.function->GetChisquare() / x.function->GetNDF()
                 : 0;
  }
  return x;
}
} // namespace bic
