#pragma once
#include "support/BICCommon.h"

namespace bic {
enum class EnergyFitModel { Gaussian, CrystalBall };

inline EnergyFitModel energyFitModel(const std::string &name) {
  if (name == "gaussian")
    return EnergyFitModel::Gaussian;
  if (name == "crystalball")
    return EnergyFitModel::CrystalBall;
  throw std::runtime_error("Energy fit model must be gaussian or crystalball: " + name);
}

// Both models report the Gaussian core width divided by its location.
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

inline Fit crystalBall(TH1D &h, const std::string &name) {
  Fit x;
  const double mean = h.GetMean(), rms = h.GetRMS(), peak = h.GetMaximum();
  // Low-side tail and fit settings from the 2025 CERN energy-resolution analysis.
  x.low = std::max(h.GetXaxis()->GetXmin(), mean - 2.5 * rms);
  x.high = std::min(h.GetXaxis()->GetXmax(), mean + 2.5 * rms);
  if (h.GetEntries() < 20 || !(mean > 0) || !(rms > 0) || !(peak > 0) ||
      !(x.high > x.low))
    return x;

  x.function = std::make_unique<TF1>(name.c_str(), "crystalball", x.low, x.high);
  x.function->SetParameters(peak, mean, rms, 1.5, 2.0);
  x.function->SetParLimits(0, 0.1 * peak, 10.0 * peak);
  x.function->SetParLimits(1, x.low, x.high);
  x.function->SetParLimits(2, 0.01 * mean, 0.5 * mean);
  x.function->SetParLimits(3, 0.5, 5.0);
  x.function->SetParLimits(4, 0.5, 10.0);
  auto result = h.Fit(x.function.get(), "RQ0SN");
  x.status = int(result);
  x.mean = x.function->GetParameter(1);
  x.sigma = x.function->GetParameter(2);
  x.meanError = x.function->GetParError(1);
  x.sigmaError = x.function->GetParError(2);
  x.valid = x.status == 0 && result->IsValid() && x.function->GetNDF() > 0 &&
            std::isfinite(x.mean) && std::isfinite(x.sigma) && x.mean > 0 &&
            x.sigma > 0 && std::isfinite(x.meanError) && std::isfinite(x.sigmaError);
  if (x.valid) {
    x.resolution = x.sigma / x.mean;
    x.resolutionError =
        x.resolution * std::hypot(x.meanError / x.mean, x.sigmaError / x.sigma);
    x.chi2 = x.function->GetChisquare() / x.function->GetNDF();
  }
  return x;
}
} // namespace bic
