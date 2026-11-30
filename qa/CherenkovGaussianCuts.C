#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLine.h"
#include "TLatex.h"
#include "TParameter.h"
#include "TString.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>

namespace {
struct SignalPeakFit {
  double mode = 0., mean = 0., sigma = 0., cut = 0., nSigma = 3.;
  double fitLow = 0., fitHigh = 0.;
  int status = -1;
  bool usedSeed = false;
  TF1 *function = nullptr;
};

SignalPeakFit FitElectronPeak(TH1D *hist, bool isIntegral, const TString &fitName)
{
  SignalPeakFit result;
  // Explicitly exclude the pedestal/no-signal peak before locating the
  // electron response maximum. The lower bounds are fit-selection aids only.
  const double searchMin = isIntegral ? 100. : 20.;
  const int first = std::max(1, hist->FindBin(searchMin));
  int modeBin = first;
  for (int bin = first + 1; bin <= hist->GetNbinsX(); ++bin)
    if (hist->GetBinContent(bin) > hist->GetBinContent(modeBin)) modeBin = bin;
  result.mode = hist->GetBinCenter(modeBin);
  const double halfHeight = 0.5 * hist->GetBinContent(modeBin);
  int left = modeBin, right = modeBin;
  while (left > first && hist->GetBinContent(left - 1) >= halfHeight) --left;
  while (right < hist->GetNbinsX() && hist->GetBinContent(right + 1) >= halfHeight) ++right;
  const double halfWidth = 0.5 * (hist->GetBinCenter(right) - hist->GetBinCenter(left));
  const double sigmaSeed = std::max(isIntegral ? 25. : 4., halfWidth / 1.17741);
  const double fitHalfWidth = std::max(isIntegral ? 75. : 20., 2.5 * sigmaSeed);
  result.fitLow = std::max(searchMin, result.mode - fitHalfWidth);
  result.fitHigh = std::min(hist->GetXaxis()->GetXmax(), result.mode + fitHalfWidth);
  result.function = new TF1(fitName, "gaus", result.fitLow, result.fitHigh);
  result.function->SetParameters(hist->GetBinContent(modeBin), result.mode, sigmaSeed);
  result.status = hist->Fit(result.function, "RQ0");
  result.mean = result.function->GetParameter(1);
  result.sigma = std::abs(result.function->GetParameter(2));
  if (result.status != 0 || !(result.sigma > 0.) || !std::isfinite(result.mean) ||
      !std::isfinite(result.sigma)) {
    result.usedSeed = true;
    result.mean = result.mode;
    result.sigma = sigmaSeed;
  }
  // Use a 2-sigma threshold only when the nominal 3-sigma lower edge falls
  // below zero. The actual fitted signal peak and the chosen nSigma are saved.
  result.nSigma = (result.mean - 3. * result.sigma < 0.) ? 2. : 3.;
  result.cut = result.mean - result.nSigma * result.sigma;
  return result;
}
}

// Derive explicit per-run, per-channel Cherenkov thresholds from the signal
// component: cut = fitted electron-peak mean - 3 sigma, or 2 sigma if that
// threshold would be negative. Does not apply cuts to
// calorimeter data; it outputs candidate cuts and diagnostic fit plots.
void CherenkovGaussianCuts(
    const char *inputRoot =
        "results_cutQA/distributions/CherenkovPeakVsIntegral.root",
    const char *outputDirectory =
        "results_cutQA/fits")
{
  const int runs[] = {676, 674, 670, 668, 677, 778, 780, 779, 781, 782, 786, 815};
  const double energies[] = {0.5, 1., 2., 3., 4., 0.5, 0.5, 1., 2., 3., 4., 3.};
  constexpr int nRuns = sizeof(runs) / sizeof(runs[0]);
  gSystem->mkdir(outputDirectory, true);
  TFile *input = TFile::Open(inputRoot, "READ");
  if (!input || input->IsZombie()) {
    std::cerr << "[CherenkovGaussianCuts] Cannot open " << inputRoot << std::endl;
    if (input) input->Close();
    return;
  }
  TFile output(Form("%s/CherenkovGaussianCuts.root", outputDirectory), "RECREATE");
  std::ofstream table(Form("%s/CherenkovGaussianCuts.tsv", outputDirectory));
  if (output.IsZombie() || !table) {
    std::cerr << "[CherenkovGaussianCuts] Cannot create outputs.\n";
    input->Close(); output.Close(); return;
  }
  table << "run\tenergy_GeV\tchannel\tvariable\tfit_mode\tfit_mean\tfit_sigma\tcut_mu_minus_nsigma\tfit_low\tfit_high\tfit_status\tnSigma\n";

  for (int ir = 0; ir < nRuns; ++ir) {
    TCanvas canvas(Form("cGaussianCuts_Run%05d", runs[ir]), "Cherenkov electron peak fits", 1400, 900);
    canvas.Divide(2, 2);
    for (int ch = 1; ch <= 2; ++ch) {
      for (int variable = 0; variable < 2; ++variable) {
        const bool integral = variable == 1;
        const char *varName = integral ? "integral" : "peak";
        TH1D *hist = dynamic_cast<TH1D *>(input->Get(Form("Run%05d/h%s_Run%05d_CH%d",
                                                           runs[ir], integral ? "Integral" : "Peak",
                                                           runs[ir], ch)));
        if (!hist) {
          std::cerr << "[CherenkovGaussianCuts] Missing " << varName << " histogram for run "
                    << runs[ir] << " CH" << ch << std::endl;
          input->Close(); output.Close(); return;
        }
        auto fit = FitElectronPeak(hist, integral,
            Form("fElectronPeak_Run%05d_CH%d_%s", runs[ir], ch, varName));
        const int pad = (ch - 1) * 2 + variable + 1;
        canvas.cd(pad);
        hist->SetTitle(Form("Run %05d (%.1f GeV), CH%d %s; %s;Events",
                            runs[ir], energies[ir], ch, varName,
                            integral ? "Integrated ADC (ADC samples)" : "Peak amplitude (ADC)"));
        hist->SetStats(false);
        hist->SetLineColor(kBlue + 1); hist->SetLineWidth(2); hist->Draw("hist");
        fit.function->SetLineColor(kRed + 1); fit.function->SetLineWidth(2); fit.function->Draw("same");
        TLine cutLine(fit.cut, 0., fit.cut, hist->GetMaximum() * 1.05);
        cutLine.SetLineColor(kGreen + 2); cutLine.SetLineStyle(2); cutLine.SetLineWidth(3); cutLine.DrawClone("same");
        TLatex fitLabel;
        fitLabel.SetNDC(); fitLabel.SetTextSize(0.042);
        fitLabel.DrawLatex(0.47, 0.82,
                          Form("%s: #mu = %.2f %s",
                               fit.usedSeed ? "Fit failed, legacy seed" : "Gaussian fit",
                               fit.mean, integral ? "ADC samples" : "ADC"));
        fitLabel.DrawLatex(0.47, 0.75, Form("#sigma = %.2f", fit.sigma));
        fitLabel.SetTextColor(kGreen + 2);
        fitLabel.DrawLatex(0.47, 0.68, Form("#mu - %.0f#sigma = %.2f", fit.nSigma, fit.cut));
        table << runs[ir] << '\t' << energies[ir] << '\t' << ch << '\t' << varName << '\t'
              << fit.mode << '\t' << fit.mean << '\t' << fit.sigma << '\t' << fit.cut << '\t'
              << fit.fitLow << '\t' << fit.fitHigh << '\t' << fit.status << '\t' << fit.nSigma << '\n';
        std::cout << Form("Run %05d E=%.1f CH%d %-8s mode=%.2f fitMean=%.2f sigma=%.2f cut(μ-%.0fσ)=%.2f status=%d\n",
                          runs[ir], energies[ir], ch, varName, fit.mode, fit.mean, fit.sigma,
                          fit.nSigma, fit.cut, fit.status);
        TDirectory *runDir = output.GetDirectory(Form("Run%05d", runs[ir]));
        if (!runDir) runDir = output.mkdir(Form("Run%05d", runs[ir]));
        runDir->cd();
        hist->Write(Form("h%s_CH%d", integral ? "Integral" : "Peak", ch), TObject::kOverwrite);
        fit.function->Write(Form("f%s_CH%d", integral ? "Integral" : "Peak", ch), TObject::kOverwrite);
        TParameter<double>(Form("cut%s_CH%d", integral ? "Integral" : "Peak", ch), fit.cut)
            .Write(nullptr, TObject::kOverwrite);
        TParameter<double>(Form("nSigma%s_CH%d", integral ? "Integral" : "Peak", ch), fit.nSigma)
            .Write(nullptr, TObject::kOverwrite);
        TParameter<double>(Form("fitMean%s_CH%d", integral ? "Integral" : "Peak", ch), fit.mean)
            .Write(nullptr, TObject::kOverwrite);
        TParameter<double>(Form("fitSigma%s_CH%d", integral ? "Integral" : "Peak", ch), fit.sigma)
            .Write(nullptr, TObject::kOverwrite);
        output.cd();
      }
    }
    output.cd();
    canvas.Write();
    canvas.SaveAs(Form("%s/Run%05d_GaussianCuts.pdf", outputDirectory, runs[ir]));
    canvas.SaveAs(Form("%s/Run%05d_GaussianCuts.png", outputDirectory, runs[ir]));
  }
  table.close(); output.Close(); input->Close();
  std::cout << "[CherenkovGaussianCuts] Wrote candidate thresholds and fit diagnostics to "
            << outputDirectory << std::endl;
}
