#pragma once
#include "BICCommon.h"
namespace bicfit {
constexpr double kSignalLow = 500., kSignalHigh = 30000.;
struct FitResult {
  bool valid = false;
  int status = -999;
  double value = 0.;
  double error = 0.;
  double width = 0.;
  double chi2NDF = 0.;
  double fitLow = 0.;
  double fitHigh = 0.;
  std::string reason = "not_fitted";
  std::unique_ptr<TF1> function;
};

FitResult FitDataMPV(TH1D &hist, const TString &name) {
  FitResult result;
  const int first = hist.GetXaxis()->FindBin(kSignalLow);
  const int last = hist.GetXaxis()->FindBin(kSignalHigh);
  if (hist.Integral(first, last) < 100.) {
    result.reason = "invalid_fewer_than_100_signal_entries";
    return result;
  }
  int modeBin = first;
  for (int bin = first + 1; bin <= last; ++bin)
    if (hist.GetBinContent(bin) > hist.GetBinContent(modeBin))
      modeBin = bin;
  const double mode = hist.GetBinCenter(modeBin);
  const double binWidth = hist.GetBinWidth(modeBin);
  // Exclude the zero-response population and retain the full visible MIP
  // Landau shape, including its high-side tail, with one common rule for all
  // connected channels.
  result.fitLow = std::max(kSignalLow, .40 * mode);
  result.fitHigh = std::min(kSignalHigh, 2.80 * mode);
  if (!(result.fitHigh > result.fitLow)) {
    result.reason = "invalid_fit_range";
    return result;
  }
  result.function = std::make_unique<TF1>(name, "landau", result.fitLow, result.fitHigh);
  result.function->SetParameters(hist.GetBinContent(modeBin), mode,
                                 std::max(2. * binWidth, .15 * mode));
  result.function->SetParLimits(1, result.fitLow, result.fitHigh);
  result.function->SetParLimits(2, binWidth, std::max(20. * binWidth, mode));
  result.status = hist.Fit(result.function.get(), "QLNR");
  if (result.status != 0 || !std::isfinite(result.function->GetParameter(1)) ||
      !std::isfinite(result.function->GetParameter(2))) {
    result.reason = "invalid_landau_fit_failure";
    return result;
  }
  result.value = result.function->GetParameter(1);
  result.error = result.function->GetParError(1);
  result.width = std::abs(result.function->GetParameter(2));
  result.chi2NDF = result.function->GetNDF() > 0
                       ? result.function->GetChisquare() / result.function->GetNDF()
                       : 0.;
  if (result.value < result.fitLow || result.value > result.fitHigh ||
      !(result.width >= binWidth)) {
    result.reason = "invalid_landau_fit_parameters";
    return result;
  }
  result.valid = true;
  result.reason = "valid";
  return result;
}

FitResult FitSimulationMPV(TH1 &hist, const TString &name) {
  FitResult result;
  if (hist.GetEntries() < 100.) {
    result.reason = "invalid_sim_low_statistics";
    return result;
  }
  // Use ROOT's predefined Landau fit exactly as hist.Fit("landau").  Do not
  // inject the previous coarse-bin initial values or the QLNR likelihood fit.
  // The source histogram is only modified in memory by attaching the fit.
  TFitResultPtr fitResult = hist.Fit("landau", "QS0");
  auto *rootFit = hist.GetFunction("landau");
  result.status = static_cast<int>(fitResult);
  result.fitLow = hist.GetXaxis()->GetXmin();
  result.fitHigh = hist.GetXaxis()->GetXmax();
  if (!rootFit || result.status != 0 || !std::isfinite(rootFit->GetParameter(1)) ||
      !(rootFit->GetParameter(1) > 0.)) {
    result.reason = "invalid_sim_landau_fit";
    return result;
  }
  result.function.reset(dynamic_cast<TF1 *>(rootFit->Clone(name)));
  result.value = result.function->GetParameter(1);
  result.error = result.function->GetParError(1);
  result.width = std::abs(result.function->GetParameter(2));
  result.chi2NDF = result.function->GetNDF() > 0
                       ? result.function->GetChisquare() / result.function->GetNDF()
                       : 0.;
  result.valid = true;
  result.reason = "valid";
  return result;
}

} // namespace bicfit
namespace sfilfit {
struct Estimate {
  bool valid = false;
  double value = 0, fitLow = 0, fitHigh = 0;
  int fitStatus = -999;
  std::string status;
};
Estimate DataMuonMPV(TH1 &hist, const TString &fitName) {
  Estimate result;
  if (hist.GetEntries() < 100) {
    result.fitStatus = -1;
    result.status = "invalid_low_statistics";
    return result;
  }

  constexpr double searchLow = 500.;
  constexpr double searchHigh = 30000.;
  int modeBin = -1;
  double modeCount = -1.;
  for (int bin = 1; bin <= hist.GetNbinsX(); ++bin) {
    const double x = hist.GetBinCenter(bin);
    if (x < searchLow || x > searchHigh)
      continue;
    if (hist.GetBinContent(bin) > modeCount) {
      modeCount = hist.GetBinContent(bin);
      modeBin = bin;
    }
  }
  if (modeBin < 0 || modeCount < 5.) {
    result.fitStatus = -2;
    result.status = "invalid_no_positive_mip_peak";
    return result;
  }

  const double mode = hist.GetBinCenter(modeBin);
  const double binWidth = hist.GetBinWidth(modeBin);
  result.fitLow = std::max(searchLow, mode - std::max(5. * binWidth, .35 * mode));
  result.fitHigh = std::min(searchHigh, mode + std::max(10. * binWidth, .80 * mode));
  TF1 fit(fitName, "landau", result.fitLow, result.fitHigh);
  fit.SetParameters(modeCount, mode, std::max(2. * binWidth, .15 * mode));
  fit.SetParLimits(1, result.fitLow, result.fitHigh);
  fit.SetParLimits(2, binWidth, std::max(20. * binWidth, mode));
  result.fitStatus = hist.Fit(&fit, "QLNR");
  hist.GetListOfFunctions()->Add(new TF1(fit));
  result.value = fit.GetParameter(1);
  result.valid = result.fitStatus == 0 && std::isfinite(result.value) &&
                 result.value >= result.fitLow && result.value <= result.fitHigh &&
                 std::isfinite(fit.GetParameter(2)) && std::abs(fit.GetParameter(2)) >= binWidth;
  result.status = result.valid ? "valid_landau_mpv" : "invalid_landau_fit";
  return result;
}

} // namespace sfilfit
