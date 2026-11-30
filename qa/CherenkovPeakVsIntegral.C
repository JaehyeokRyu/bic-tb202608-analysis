#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <iostream>

// Compare MID2 Cherenkov peak amplitude and integrated ADC for the bulk and
// SFIL+Bulk electron runs. The pedestal and signed pulse convention match NKFADC_QA.C:
// mean of the first 30 samples, signal = pedestal - ADC, and integrate the
// complete stored waveform. This macro only makes distributions; no cuts are
// applied and no energy-resolution calculation is performed.
void CherenkovPeakVsIntegral(
    const char *dataDirectory = "data",
    const char *outputDirectory =
        "results_cutQA/distributions")
{
  const int runs[] = {676, 674, 670, 668, 677, 778, 780, 779, 781, 782, 786, 815};
  const double energies[] = {0.5, 1., 2., 3., 4., 0.5, 0.5, 1., 2., 3., 4., 3.};
  constexpr int nRuns = sizeof(runs) / sizeof(runs[0]);
  gSystem->mkdir(outputDirectory, true);
  TFile output(Form("%s/CherenkovPeakVsIntegral.root", outputDirectory), "RECREATE");
  if (output.IsZombie()) {
    std::cerr << "[CherenkovPeakVsIntegral] Could not create output ROOT file.\n";
    return;
  }

  for (int ir = 0; ir < nRuns; ++ir) {
    const int run = runs[ir];
    TString inputPath = Form("%s/Run%05d.root", dataDirectory, run);
    TFile *input = TFile::Open(inputPath, "READ");
    if (!input || input->IsZombie()) {
      std::cerr << "[CherenkovPeakVsIntegral] Could not open " << inputPath << std::endl;
      if (input) input->Close();
      output.Close();
      return;
    }
    TTree *trees[2] = {
        dynamic_cast<TTree *>(input->Get("FADC_2_0")),
        dynamic_cast<TTree *>(input->Get("FADC_2_1"))};
    if (!trees[0] || !trees[1]) {
      std::cerr << "[CherenkovPeakVsIntegral] Missing FADC_2_0/1 in " << inputPath << std::endl;
      input->Close(); output.Close(); return;
    }
    Int_t lengths[2] = {};
    UShort_t waves[2][4096] = {};
    for (int ch = 0; ch < 2; ++ch) {
      trees[ch]->SetBranchAddress("wave_length", &lengths[ch]);
      trees[ch]->SetBranchAddress("wave_data", waves[ch]);
    }

    TH1D *peakHist[2] = {}, *integralHist[2] = {};
    TH2D *correlation[2] = {};
    for (int ch = 0; ch < 2; ++ch) {
      peakHist[ch] = new TH1D(Form("hPeak_Run%05d_CH%d", run, ch + 1),
          Form("Run %05d (%.1f GeV), CH%d peak;Peak amplitude (ADC);Events",
               run, energies[ir], ch + 1), 600, -100, 1100);
      integralHist[ch] = new TH1D(Form("hIntegral_Run%05d_CH%d", run, ch + 1),
          Form("Run %05d (%.1f GeV), CH%d integrated ADC;Integrated ADC (ADC samples);Events",
               run, energies[ir], ch + 1), 700, -2000, 5000);
      correlation[ch] = new TH2D(Form("hPeakVsIntegral_Run%05d_CH%d", run, ch + 1),
          Form("Run %05d (%.1f GeV), CH%d;Peak amplitude (ADC);Integrated ADC (ADC samples)",
               run, energies[ir], ch + 1), 300, -100, 1100, 300, -2000, 5000);
      peakHist[ch]->SetDirectory(nullptr);
      integralHist[ch]->SetDirectory(nullptr);
      correlation[ch]->SetDirectory(nullptr);
      peakHist[ch]->SetStats(false);
      integralHist[ch]->SetStats(false);
      correlation[ch]->SetStats(false);
    }

    const Long64_t n = std::min(trees[0]->GetEntries(), trees[1]->GetEntries());
    Long64_t valid[2] = {};
    for (Long64_t event = 0; event < n; ++event) {
      for (int ch = 0; ch < 2; ++ch) {
        trees[ch]->GetEntry(event);
        const int length = lengths[ch];
        if (length < 1 || length > 4096) continue;
        const int pedestalSamples = std::min(length, 30);
        double pedestal = 0.;
        for (int i = 0; i < pedestalSamples; ++i) pedestal += waves[ch][i];
        pedestal /= pedestalSamples;
        double peak = 0., integral = 0.;
        for (int i = 0; i < length; ++i) {
          const double signal = pedestal - waves[ch][i];
          peak = std::max(peak, signal);
          integral += signal;
        }
        peakHist[ch]->Fill(peak);
        integralHist[ch]->Fill(integral);
        correlation[ch]->Fill(peak, integral);
        ++valid[ch];
      }
    }

    output.cd();
    TDirectory *runDir = output.mkdir(Form("Run%05d", run));
    runDir->cd();
    for (int ch = 0; ch < 2; ++ch) {
      peakHist[ch]->Write(); integralHist[ch]->Write(); correlation[ch]->Write();
      std::cout << Form("Run %05d E=%.1f GeV CH%d entries=%lld peak mean=%.2f integral mean=%.2f\n",
                        run, energies[ir], ch + 1, valid[ch], peakHist[ch]->GetMean(), integralHist[ch]->GetMean());
    }

    TCanvas canvas(Form("cPeakIntegral_Run%05d", run), Form("Cherenkov peak/integral Run %05d", run), 1400, 900);
    canvas.Divide(2, 2);
    for (int ch = 0; ch < 2; ++ch) {
      canvas.cd(ch * 2 + 1);
      gPad->SetLogy(); peakHist[ch]->SetLineColor(kBlue + 1); peakHist[ch]->SetLineWidth(2); peakHist[ch]->Draw("hist");
      canvas.cd(ch * 2 + 2);
      gPad->SetLogy(); integralHist[ch]->SetLineColor(kRed + 1); integralHist[ch]->SetLineWidth(2); integralHist[ch]->Draw("hist");
    }
    canvas.SaveAs(Form("%s/Run%05d_PeakVsIntegratedADC.pdf", outputDirectory, run));
    canvas.SaveAs(Form("%s/Run%05d_PeakVsIntegratedADC.png", outputDirectory, run));

    TCanvas corrCanvas(Form("cPeakIntegralCorrelation_Run%05d", run), "Peak vs integrated ADC", 1100, 500);
    corrCanvas.Divide(2, 1);
    for (int ch = 0; ch < 2; ++ch) {
      corrCanvas.cd(ch + 1);
      gPad->SetLeftMargin(0.16);
      gPad->SetRightMargin(0.15);
      correlation[ch]->GetYaxis()->SetTitleOffset(1.45);
      correlation[ch]->Draw("COLZ");
    }
    corrCanvas.SaveAs(Form("%s/Run%05d_PeakIntegralCorrelation.pdf", outputDirectory, run));
    corrCanvas.SaveAs(Form("%s/Run%05d_PeakIntegralCorrelation.png", outputDirectory, run));
    input->Close(); delete input;
  }
  output.Close();
  std::cout << "[CherenkovPeakVsIntegral] Wrote distributions to " << outputDirectory << std::endl;
}
