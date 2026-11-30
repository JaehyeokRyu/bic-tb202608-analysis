// Three-point DWC calibration directly from the Run_%05d_FADC_{3,4}.dat files.
// The raw FADC polarity is negative: the signal is reconstructed as pedestal - ADC.

#include "DWCConstants.h"

#include <TFile.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TF1.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "DWCRaw.h"

using dwc::DWCEvent;
using dwc::ReadEvent;

namespace {

Long64_t ProcessRun(int runNumber, int dwcNumber, const char* inputDirectory,
                    int nEvents, TH1D* deltaLR[2], TH1D* deltaUD[2],
                    double thresholdFraction)
{
  Long64_t processed = 0;
  const int firstDWC = dwcNumber == 0 ? 0 : dwcNumber - 1;
  const int lastDWC = dwcNumber == 0 ? 1 : dwcNumber - 1;
  for (int dwc = firstDWC; dwc <= lastDWC; ++dwc) {
    const int fadc = dwc + 3;
    const TString path = Form("%s/Run_%05d_FADC_%d.dat", inputDirectory,
                              runNumber, fadc);
    std::ifstream input(path.Data(), std::ios::binary);
    if (!input.is_open()) {
      std::cerr << "Cannot open " << path << std::endl;
      return -1;
    }

    Long64_t events = 0;
    while (nEvents < 0 || events < nEvents) {
      DWCEvent event;
      if (!ReadEvent(input, event, thresholdFraction)) {
        break;
      }
      if (std::isfinite(event.time[0]) && std::isfinite(event.time[1])) {
        // Channels are L, R, U, D. Positive x/y follow R-L and U-D.
        deltaLR[dwc]->Fill(event.time[1] - event.time[0]);
      }
      if (std::isfinite(event.time[2]) && std::isfinite(event.time[3])) {
        deltaUD[dwc]->Fill(event.time[2] - event.time[3]);
      }
      ++events;
    }
    if (dwc == firstDWC) {
      processed = events;
    } else if (events != processed) {
      std::cerr << "Warning: DWC1/DWC2 event counts differ for run "
                << runNumber << ": " << processed << " vs " << events
                << std::endl;
    }
    std::cout << "Run " << runNumber << ", FADC_" << fadc
              << ": processed " << events << " events" << std::endl;
  }
  return processed;
}

bool FitPeak(TH1D* histogram, double& mean, double& error,
             TF1** savedFit = nullptr)
{
  if (!histogram || histogram->GetEntries() <= 0) {
    return false;
  }
  const int maximumBin = histogram->GetMaximumBin();
  const double center = histogram->GetXaxis()->GetBinCenter(maximumBin);
  const double binWidth = histogram->GetXaxis()->GetBinWidth(maximumBin);

  // Fit the signal peak only. The full-distribution RMS includes the broad
  // background/tails, so cap the fit window and use a local width estimate.
  double fitHalfWidth = histogram->GetRMS();
  if (!(fitHalfWidth > 0.0) || !std::isfinite(fitHalfWidth)) {
    fitHalfWidth = 2.0;
  }
  fitHalfWidth = std::clamp(fitHalfWidth, 3.0 * binWidth, 8.0);

  double localSum = 0.0;
  double localSum2 = 0.0;
  double localEntries = 0.0;
  const double localWidth = std::min(2.0, fitHalfWidth);
  const int localFirstBin = histogram->GetXaxis()->FindBin(center - localWidth);
  const int localLastBin = histogram->GetXaxis()->FindBin(center + localWidth);
  for (int bin = localFirstBin; bin <= localLastBin; ++bin) {
    const double content = histogram->GetBinContent(bin);
    const double x = histogram->GetBinCenter(bin);
    localSum += content * x;
    localSum2 += content * x * x;
    localEntries += content;
  }
  double initialSigma = binWidth;
  if (localEntries > 0.0) {
    initialSigma = std::sqrt(std::max(0.0, localSum2 / localEntries -
                                             (localSum / localEntries) *
                                               (localSum / localEntries)));
  }
  initialSigma = std::clamp(initialSigma, binWidth / 2.0, fitHalfWidth / 2.0);

  TF1 peakFit("dwc_peak_fit", "gaus", center - fitHalfWidth, center + fitHalfWidth);
  peakFit.SetParameters(histogram->GetBinContent(maximumBin), center, initialSigma);
  peakFit.SetParLimits(1, center - fitHalfWidth, center + fitHalfWidth);
  peakFit.SetParLimits(2, binWidth / 4.0, fitHalfWidth);
  const int fitStatus = histogram->Fit(&peakFit, "Q0R");
  if (fitStatus == 0 && std::isfinite(peakFit.GetParameter(1)) &&
      peakFit.GetParError(1) >= 0.0) {
    mean = peakFit.GetParameter(1);
    error = peakFit.GetParError(1);
    if (!(error > 0.0) || !std::isfinite(error)) {
      error = binWidth / std::sqrt(12.0);
    }
    if (savedFit) {
      *savedFit = static_cast<TF1*>(peakFit.Clone(
          Form("%s_peakFit", histogram->GetName())));
    }
    return true;
  }

  // Fallback: a peak-centred weighted mean is still preferable to the global
  // histogram mean when the Gaussian fit is underconstrained.
  std::cerr << histogram->GetName() << ": Gaussian peak fit was unusable (status "
            << fitStatus << "). Trying the historical local mean.\n";
  double weightedSum = 0.0;
  double weightedSum2 = 0.0;
  double entries = 0.0;
  const int firstBin = histogram->GetXaxis()->FindBin(center - localWidth);
  const int lastBin = histogram->GetXaxis()->FindBin(center + localWidth);
  for (int bin = firstBin; bin <= lastBin; ++bin) {
    const double content = histogram->GetBinContent(bin);
    const double x = histogram->GetBinCenter(bin);
    weightedSum += content * x;
    weightedSum2 += content * x * x;
    entries += content;
  }
  if (entries <= 0.0) {
    return false;
  }
  mean = weightedSum / entries;
  const double variance = std::max(0.0, weightedSum2 / entries - mean * mean);
  error = std::sqrt(variance / entries);
  if (!(error > 0.0) || !std::isfinite(error)) {
    error = histogram->GetXaxis()->GetBinWidth(maximumBin) / std::sqrt(12.0);
  }
  return std::isfinite(mean);
}

bool CalibrateAxis(const char* name, const double positions[3],
                   TH1D* histograms[3], TGraphErrors& graph,
                   double& slope, double& offset,
                   TF1* peakFits[3])
{
  double means[3]{};
  double errors[3]{};
  for (int point = 0; point < 3; ++point) {
    if (!FitPeak(histograms[point], means[point], errors[point],
                 &peakFits[point])) {
      std::cerr << "Could not fit " << name << " at calibration point "
                << point << std::endl;
      return false;
    }
    graph.SetPoint(point, means[point], positions[point]);
    graph.SetPointError(point, errors[point], 0.0);
  }
  // For three calibration points, calculate the ordinary least-squares line
  // directly. ROOT can reject TGraphErrors::Fit here because the position
  // errors are intentionally zero, even though the three points are valid.
  double meanTime = 0.0;
  double meanPosition = 0.0;
  for (int point = 0; point < 3; ++point) {
    meanTime += means[point];
    meanPosition += positions[point];
  }
  meanTime /= 3.0;
  meanPosition /= 3.0;

  double covariance = 0.0;
  double variance = 0.0;
  for (int point = 0; point < 3; ++point) {
    covariance += (means[point] - meanTime) *
                  (positions[point] - meanPosition);
    variance += (means[point] - meanTime) *
                (means[point] - meanTime);
  }
  if (!(variance > 0.0) || !std::isfinite(variance)) {
    std::cerr << "Linear fit failed for " << name
              << ": degenerate timing points=("
              << means[0] << "," << positions[0] << "),"
              << " (" << means[1] << "," << positions[1] << "),"
              << " (" << means[2] << "," << positions[2] << ")\n";
    return false;
  }

  slope = covariance / variance;
  offset = meanPosition - slope * meanTime;
  if (!std::isfinite(slope) || !std::isfinite(offset)) {
    std::cerr << "Linear fit failed for " << name
              << ": non-finite result\n";
    return false;
  }
  return true;
}

} // namespace

void DWC_FADC_3PointCalibration(
    int dwcNumber, int runLU, int runC, int runRD,
    const char* inputDirectory = "data_dwc",
    const char* outputDirectory = "results_dwc_calibration",
    double calibrationPositionMM = 30.0,
    int nEvents = -1,
    double thresholdFraction = 0.20)
{
  if (dwcNumber < 1 || dwcNumber > 2) {
    std::cerr << "dwcNumber must be 1 or 2" << std::endl;
    return;
  }

  gSystem->mkdir(outputDirectory, true);
  const TString diagnosticPath =
      Form("%s/DWC%d_FADC_3point_%05d_%05d_%05d.root", outputDirectory,
           dwcNumber, runLU, runC, runRD);
  TFile output(diagnosticPath, "RECREATE");

  const int runs[3] = {runLU, runC, runRD};
  const char* labels[3] = {"LU", "C", "RD"};
  TH1D* deltaLR[2][3]{};
  TH1D* deltaUD[2][3]{};
  for (int dwc = 0; dwc < 2; ++dwc) {
    for (int point = 0; point < 3; ++point) {
      deltaLR[dwc][point] = new TH1D(
          Form("h_deltaDWC%d_LR_%s", dwc + 1, labels[point]),
          Form("DWC%d R-L, %s;#Delta t_{R-L} (ns);Events", dwc + 1,
               labels[point]), 400, -40.0, 40.0);
      deltaUD[dwc][point] = new TH1D(
          Form("h_deltaDWC%d_UD_%s", dwc + 1, labels[point]),
          Form("DWC%d U-D, %s;#Delta t_{U-D} (ns);Events", dwc + 1,
               labels[point]), 400, -40.0, 40.0);
    }
  }

  Long64_t nProcessed[3]{};
  for (int point = 0; point < 3; ++point) {
    TH1D* lr[2] = {deltaLR[0][point], deltaLR[1][point]};
    TH1D* ud[2] = {deltaUD[0][point], deltaUD[1][point]};
    nProcessed[point] = ProcessRun(runs[point], dwcNumber, inputDirectory, nEvents,
                                   lr, ud, thresholdFraction);
    if (nProcessed[point] < 0) {
      output.Close();
      return;
    }
  }

  // The three runs are LU, C, and RD.  Use the physical x/y coordinates
  // separately: LU=(-30,+30), C=(0,0), and RD=(+30,-30) mm.
  const double positionsX[3] = {-calibrationPositionMM, 0.0,
                                 calibrationPositionMM};
  const double positionsY[3] = {calibrationPositionMM, 0.0,
                                 -calibrationPositionMM};
  TGraphErrors graphs[4];
  const char* axisNames[4] = {"DWC1_X", "DWC1_Y", "DWC2_X", "DWC2_Y"};
  for (int i = 0; i < 4; ++i) {
    graphs[i].SetName(Form("g_%s", axisNames[i]));
    graphs[i].SetTitle(Form("%s calibration;#Delta t (ns);position (mm)",
                            axisNames[i]));
  }

  double slopes[4] = {1.0, 1.0, 1.0, 1.0};
  double offsets[4] = {0.0, 0.0, 0.0, 0.0};
  TF1* peakFits[2][3]{};

  const TString constantsPath =
      Form("%s/DWC_calibration_constants.txt", outputDirectory);
  DWCConstants existing;
  LoadDWCConstants(constantsPath.Data(), existing);
  slopes[0] = existing.dwc1x.slope;
  offsets[0] = existing.dwc1x.offset;
  slopes[1] = existing.dwc1y.slope;
  offsets[1] = existing.dwc1y.offset;
  slopes[2] = existing.dwc2x.slope;
  offsets[2] = existing.dwc2x.offset;
  slopes[3] = existing.dwc2y.slope;
  offsets[3] = existing.dwc2y.offset;

  bool success = true;
  const int dwc = dwcNumber - 1;
  TF1* linearFits[2] = {nullptr, nullptr};
  success &= CalibrateAxis(Form("DWC%d_X", dwcNumber), positionsX,
                           deltaLR[dwc], graphs[2 * dwc], slopes[2 * dwc],
                           offsets[2 * dwc], peakFits[0]);
  success &= CalibrateAxis(Form("DWC%d_Y", dwcNumber), positionsY,
                           deltaUD[dwc], graphs[2 * dwc + 1],
                           slopes[2 * dwc + 1], offsets[2 * dwc + 1],
                           peakFits[1]);

  if (success) {
    gStyle->SetOptFit(1);
    for (int axis = 0; axis < 2; ++axis) {
      const int graphIndex = 2 * dwc + axis;
      double xMin = 0.0;
      double xMax = 0.0;
      double y = 0.0;
      for (int point = 0; point < 3; ++point) {
        double x = 0.0;
        graphs[graphIndex].GetPoint(point, x, y);
        if (point == 0) {
          xMin = x;
          xMax = x;
        } else {
          xMin = std::min(xMin, x);
          xMax = std::max(xMax, x);
        }
      }
      const double margin = std::max(1.0, 0.1 * (xMax - xMin));
      linearFits[axis] = new TF1(
          Form("f_%s", axisNames[graphIndex]), "pol1",
          xMin - margin, xMax + margin);
      linearFits[axis]->SetParameters(offsets[graphIndex], slopes[graphIndex]);
      linearFits[axis]->SetTitle(Form("%s linear calibration;#Delta t (ns);position (mm)",
                                      axisNames[graphIndex]));
    }
  }

  // Store ready-to-inspect canvases in addition to the individual ROOT
  // objects. Each timing histogram is shown with its peak fit and stats box;
  // each calibration graph is shown with its linear fit and fit parameters.
  for (int point = 0; point < 3; ++point) {
    for (int axis = 0; axis < 2; ++axis) {
      TH1D* histogram = axis == 0 ? deltaLR[dwc][point] : deltaUD[dwc][point];
      auto* canvas = new TCanvas(
          Form("c_%s_%s", histogram->GetName(), labels[point]),
          histogram->GetTitle(), 900, 700);
      histogram->SetStats(true);
      histogram->Draw();
      if (peakFits[axis][point]) {
        peakFits[axis][point]->SetLineColor(kRed + 1);
        peakFits[axis][point]->SetLineWidth(2);
        peakFits[axis][point]->Draw("SAME");
      }
      canvas->Write();
    }
  }

  if (success) {
    for (int axis = 0; axis < 2; ++axis) {
      const int graphIndex = 2 * dwc + axis;
      auto* canvas = new TCanvas(Form("c_%s", axisNames[graphIndex]),
                                 graphs[graphIndex].GetTitle(), 900, 700);
      graphs[graphIndex].SetMarkerStyle(20);
      graphs[graphIndex].SetMarkerSize(1.1);
      graphs[graphIndex].Draw("AP");
      linearFits[axis]->SetLineColor(kRed + 1);
      linearFits[axis]->SetLineWidth(2);
      linearFits[axis]->Draw("SAME");

      double chi2 = 0.0;
      for (int point = 0; point < 3; ++point) {
        double time = 0.0;
        double position = 0.0;
        graphs[graphIndex].GetPoint(point, time, position);
        const double residual = position -
                                linearFits[axis]->Eval(time);
        const double positionError = graphs[graphIndex].GetErrorY(point);
        if (positionError > 0.0) {
          chi2 += residual * residual / (positionError * positionError);
        } else {
          chi2 += residual * residual;
        }
      }
      auto* fitInfo = new TPaveText(0.58, 0.72, 0.89, 0.89, "NDC");
      fitInfo->SetBorderSize(1);
      fitInfo->SetFillColor(kWhite);
      fitInfo->SetTextAlign(12);
      fitInfo->AddText(Form("slope = %.6g mm/ns", slopes[graphIndex]));
      fitInfo->AddText(Form("offset = %.6g mm", offsets[graphIndex]));
      fitInfo->AddText(Form("#chi^{2}/NDF = %.4g/1", chi2));
      fitInfo->Draw();
      canvas->Write();
    }
  }

  for (int dwc = 0; dwc < 2; ++dwc) {
    for (int point = 0; point < 3; ++point) {
      deltaLR[dwc][point]->Write();
      deltaUD[dwc][point]->Write();
    }
  }
  for (TGraphErrors& graph : graphs) {
    graph.Write();
  }
  for (TF1* linearFit : linearFits) {
    if (linearFit) {
      linearFit->Write();
    }
  }
  for (int axis = 0; axis < 2; ++axis) {
    for (int point = 0; point < 3; ++point) {
      if (peakFits[axis][point]) {
        peakFits[axis][point]->Write();
      }
    }
  }
  output.Write();
  output.Close();

  if (!success) {
    std::cerr << "Calibration failed; no constants file was written."
              << std::endl;
    return;
  }

  std::ofstream constants(constantsPath.Data());
  constants << "# position_mm = slope_mm_per_ns * delta_t_ns + offset_mm\n";
  constants << "DWC1_X_SLOPE " << slopes[0] << "\n";
  constants << "DWC1_X_OFFSET " << offsets[0] << "\n";
  constants << "DWC1_X_ALIGNMENT 0\n";
  constants << "DWC1_Y_SLOPE " << slopes[1] << "\n";
  constants << "DWC1_Y_OFFSET " << offsets[1] << "\n";
  constants << "DWC1_Y_ALIGNMENT 0\n";
  constants << "DWC2_X_SLOPE " << slopes[2] << "\n";
  constants << "DWC2_X_OFFSET " << offsets[2] << "\n";
  constants << "DWC2_X_ALIGNMENT 0\n";
  constants << "DWC2_Y_SLOPE " << slopes[3] << "\n";
  constants << "DWC2_Y_OFFSET " << offsets[3] << "\n";
  constants << "DWC2_Y_ALIGNMENT 0\n";
  constants << "# updated_DWC " << dwcNumber << "\n";
  constants << "# calibration_runs_LU_C_RD " << runLU << " " << runC
            << " " << runRD << "\n";
  constants.close();

  std::cout << "Wrote " << diagnosticPath << "\n"
            << "Wrote " << constantsPath << std::endl;
}
