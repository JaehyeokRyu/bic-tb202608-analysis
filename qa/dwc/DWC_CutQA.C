#include "../../BulkScanRuns.h"
#include "../../FitEnergy.h"
#include "../../support/BulkResolutionInput.h"

#include <TBox.h>

namespace dwcCutQA {
using namespace bic;

// Match the pre-anchor Bulk histogram used by BulkResolution.C.
constexpr double bulkStartingScale = .481640136368236;

std::vector<double> bulkEnergies(TFile &events, int run,
                                 const fs::path &work) {
  const auto input = bulkScanInput::readEvents(events, run);
  const auto calibration = constants(work / "Bulk/BulkElectron.dat");
  double weights[30];
  for (int ch = 0; ch < 30; ++ch) {
    const auto &g = input.geometry[ch];
    weights[ch] = calibration.at({1, g[0], g[1], g[2]});
  }
  std::vector<double> energies;
  energies.reserve(input.q.size());
  for (const auto &adc : input.q) {
    double energy = 0;
    for (int ch = 0; ch < 30; ++ch)
      energy += adc[ch] * weights[ch];
    energies.push_back(energy * bulkStartingScale);
  }
  return energies;
}

double bulkAnchor(const fs::path &work) {
  for (const auto &row : table(work / "Energy/Scales.tsv"))
    if (row.at("name") == "BulkElectron")
      return std::stod(row.at("value")) / bulkStartingScale;
  throw std::runtime_error("Missing BulkElectron in Scales.tsv");
}

enum Sample { Baseline, DWCValid, Correlation, Geometry, Both, NSamples };
const char *names[] = {"baseline", "dwc_valid", "correlation", "geometry", "both"};
const char *labels[] = {"All energy events", "Both DWC valid", "Correlation",
                         "Geometry", "Both cuts"};

void draw(const fs::path &pdf, int run, bool bulk, double correlationMM,
          double geometryMM, TH2D *coordinates[],
          const std::array<std::unique_ptr<TH1D>, NSamples> &spectra) {
  TCanvas c("cDWCCutQA", "DWC cut QA", 1200, 900);
  const std::string path = pdf.string();
  c.Print((path + "[").c_str());
  c.Divide(2, 2);
  for (int pad = 0; pad < 4; ++pad) {
    c.cd(pad + 1);
    gPad->SetRightMargin(0.16);
    gPad->SetBottomMargin(0.13);
    coordinates[pad]->SetStats(false);
    coordinates[pad]->Draw("COLZ");
    if (pad < 2) {
      TBox box(-geometryMM, -geometryMM, geometryMM, geometryMM);
      box.SetFillStyle(0);
      box.SetLineColor(kRed + 1);
      box.SetLineWidth(2);
      box.DrawClone();
    } else {
      for (double offset : {-correlationMM, correlationMM}) {
        double lo = std::max(-40., -40. - offset);
        double hi = std::min(40., 40. - offset);
        if (lo >= hi)
          continue;
        TLine edge(lo, lo + offset, hi, hi + offset);
        edge.SetLineColor(kRed + 1);
        edge.SetLineWidth(2);
        edge.DrawClone();
      }
    }
  }
  c.Print(path.c_str());

  c.Clear();
  c.cd();
  const int colors[] = {kBlack, kGray + 2, kBlue + 1, kGreen + 2, kRed + 1};
  const int styles[] = {1, 7, 1, 2, 1};
  std::array<std::unique_ptr<TH1D>, NSamples> shapes;
  double maximum = 0;
  for (int i = 0; i < NSamples; ++i) {
    shapes[i].reset(static_cast<TH1D *>(spectra[i]->Clone(Form("shape%d", i))));
    auto &h = *shapes[i];
    h.SetDirectory(nullptr);
    const double entries = h.Integral();
    if (entries > 0)
      h.Scale(1. / entries);
    maximum = std::max(maximum, h.GetMaximum());
    h.SetStats(false);
    h.SetLineColor(colors[i]);
    h.SetLineStyle(styles[i]);
    h.SetLineWidth(2);
  }
  auto &base = *shapes[Baseline];
  const char *axis = bulk ? "Bulk energy before MC anchor (MeV)" : "Energy (MeV)";
  base.SetTitle(Form("Run %05d, correlation %.3g mm, geometry %.3g mm;%s;Fraction per bin",
                     run, correlationMM, geometryMM, axis));
  base.SetMaximum(1.13 * maximum);
  base.Draw("hist");
  TLegend legend(.69, .66, .89, .89);
  for (int i = 0; i < NSamples; ++i) {
    if (i != Baseline)
      shapes[i]->Draw("hist same");
    legend.AddEntry(shapes[i].get(),
                    Form("%s (%lld)", labels[i],
                         static_cast<Long64_t>(spectra[i]->GetEntries())), "l");
  }
  legend.Draw();
  c.Print(path.c_str());
  c.Print((path + "]").c_str());
  // Detach the histograms and legend before they go out of scope.
  c.Clear();
}
} // namespace dwcCutQA

void DWC_CutQA(int run, const char *workDirectory, const char *dwcFile,
               const char *outputDirectory = "results_dwc_cuts",
               double correlationMM = 5.0, double geometryMM = 10.0) {
  using namespace dwcCutQA;
  try {
    require(std::isfinite(correlationMM) && correlationMM > 0 &&
                std::isfinite(geometryMM) && geometryMM > 0,
            "Give positive correlation and geometry widths in mm");
    const fs::path work(workDirectory), out(outputDirectory);
    const bool bulk = std::any_of(std::begin(bulkScanRuns), std::end(bulkScanRuns),
                                  [run](const auto &point) { return point.run == run; });
    const std::string runName = Form("Run%05d", run);
    TFile stored((work / "Energy" /
                  (bulk ? "BulkSpectra.root" : "CombinedSpectra.root")).c_str(), "READ");
    TFile dwc(dwcFile, "READ");
    require(!stored.IsZombie() && !dwc.IsZombie(), "Cannot open energy or DWC ROOT");
    const auto *inputRun = get<TNamed>(dwc, "DWCInput");
    require(fs::path(inputRun->GetTitle()).filename() == runName + ".root",
            "DWC ROOT was made from a different run");
    const auto *constantsFile = get<TNamed>(dwc, "DWCConstants");
    const std::string method = bulk ? "channel_e" : "bulkPed10PlusSFIL_e";
    const std::string baselineName = (bulk ? "h" : "hEnergy_") +
                                     method + "_Run" + std::to_string(run);
    auto *baseline = get<TH1D>(stored, baselineName);
    auto *positions = get<TTree>(dwc, "events");

    TTree *events = nullptr;
    std::unique_ptr<TFile> bulkFile;
    std::vector<double> bulkValues;
    double anchor = 1;
    if (bulk) {
      bulkFile = std::make_unique<TFile>((work / "Events/BulkEvents.root").c_str(), "READ");
      require(!bulkFile->IsZombie(), "Cannot open BulkEvents.root");
      events = get<TTree>(*bulkFile, runName + "/events");
      bulkValues = bulkEnergies(*bulkFile, run, work);
      anchor = bulkAnchor(work);
    } else {
      events = get<TTree>(stored, runName + "/events");
    }
    const Long64_t entries = events->GetEntries();
    require(entries > 0 && entries == positions->GetEntries(),
            "Use the DWC ROOT made with the same prepared event list");

    UInt_t trigger = 0, dwcTrigger = 0;
    Int_t status1 = 0, status2 = 0;
    double x1 = 0, y1 = 0, x2 = 0, y2 = 0, energy = 0;
    require(events->SetBranchAddress("trigger", &trigger) >= 0 &&
                (bulk || events->SetBranchAddress("totalElectronMeV", &energy) >= 0),
            "Missing energy event branches");
    require(positions->SetBranchAddress("trigger", &dwcTrigger) >= 0 &&
                positions->SetBranchAddress("status1", &status1) >= 0 &&
                positions->SetBranchAddress("status2", &status2) >= 0 &&
                positions->SetBranchAddress("x1_mm", &x1) >= 0 &&
                positions->SetBranchAddress("y1_mm", &y1) >= 0 &&
                positions->SetBranchAddress("x2_mm", &x2) >= 0 &&
                positions->SetBranchAddress("y2_mm", &y2) >= 0,
            "Missing DWC coordinate or status branches");

    std::array<std::unique_ptr<TH1D>, NSamples> spectra;
    for (int i = 0; i < NSamples; ++i)
      spectra[i] = histogram(names[i], {}, baseline->GetNbinsX(),
                              baseline->GetXaxis()->GetXmin(), baseline->GetXaxis()->GetXmax());
    TH2D xy1("dwc1_xy", Form("%s DWC1;X (mm);Y (mm)", runName.c_str()),
             200, -40, 40, 200, -40, 40);
    TH2D xy2("dwc2_xy", Form("%s DWC2;X (mm);Y (mm)", runName.c_str()),
             200, -40, 40, 200, -40, 40);
    TH2D xx("x_correlation", Form("%s X correlation;DWC1 X (mm);DWC2 X (mm)", runName.c_str()),
            200, -40, 40, 200, -40, 40);
    TH2D yy("y_correlation", Form("%s Y correlation;DWC1 Y (mm);DWC2 Y (mm)", runName.c_str()),
            200, -40, 40, 200, -40, 40);
    TH2D *coordinates[] = {&xy1, &xy2, &xx, &yy};
    for (auto *h : coordinates)
      h->SetDirectory(nullptr);

    fs::create_directories(out);
    const auto stem = out / (runName + "_DWCCutQA");
    TFile output((stem.string() + ".root").c_str(), "RECREATE");
    require(!output.IsZombie(), "Cannot write DWC cut QA ROOT");
    TTree decisions("decisions", "One row per baseline event");
    bool validDWC = false, passCorrelation = false, passGeometry = false;
    decisions.Branch("trigger", &trigger);
    decisions.Branch("status1", &status1);
    decisions.Branch("status2", &status2);
    decisions.Branch("validDWC", &validDWC);
    decisions.Branch("passCorrelation", &passCorrelation);
    decisions.Branch("passGeometry", &passGeometry);
    for (Long64_t i = 0; i < entries; ++i) {
      require(events->GetEntry(i) > 0 && positions->GetEntry(i) > 0 &&
                  trigger == dwcTrigger,
              "Energy and DWC triggers do not match in the prepared order");
      if (bulk)
        energy = bulkValues.at(i);
      require(std::isfinite(energy), "Nonfinite energy");
      validDWC = status1 == 0 && status2 == 0;
      if (validDWC)
        require(std::isfinite(x1) && std::isfinite(y1) &&
                    std::isfinite(x2) && std::isfinite(y2),
                "DWC status is valid but a coordinate is nonfinite");

      // Require both projections for the correlation and both chambers for the box.
      passCorrelation = validDWC && std::abs(x2 - x1) <= correlationMM &&
                        std::abs(y2 - y1) <= correlationMM;
      passGeometry = validDWC && std::abs(x1) <= geometryMM &&
                     std::abs(y1) <= geometryMM && std::abs(x2) <= geometryMM &&
                     std::abs(y2) <= geometryMM;
      const bool include[] = {true, validDWC, passCorrelation, passGeometry,
                              passCorrelation && passGeometry};
      for (int i = 0; i < NSamples; ++i)
        if (include[i])
          spectra[i]->Fill(energy);
      if (validDWC) {
        xy1.Fill(x1, y1);
        xy2.Fill(x2, y2);
        xx.Fill(x1, x2);
        yy.Fill(y1, y2);
      }
      decisions.Fill();
    }
    require(baseline->GetEntries() == entries, "Baseline spectrum event count differs");
    for (int bin = 0; bin <= baseline->GetNbinsX() + 1; ++bin)
      require(spectra[Baseline]->GetBinContent(bin) == baseline->GetBinContent(bin),
              "Baseline spectrum does not match the stored energy analysis");

    std::vector<Row> summary;
    for (int i = 0; i < NSamples; ++i) {
      auto &h = *spectra[i];
      Fit fit;
      if (h.GetEntries() >= 20 && h.GetMean() > 0 && h.GetRMS() > 0)
        fit = gaussian(h, "fit_" + std::string(names[i]), !bulk);
      Row r = {{"run", std::to_string(run)}, {"method", method},
               {"correlationMM", number(correlationMM)}, {"geometryMM", number(geometryMM)},
               {"sample", names[i]}, {"events", number(h.GetEntries())},
               {"fractionOfBaseline", number(h.GetEntries() / entries)},
               {"fitStatus", std::to_string(fit.status)}, {"fitValid", fit.valid ? "1" : "0"}};
      const double validCount = spectra[DWCValid]->GetEntries();
      if (i != Baseline && validCount > 0)
        r["fractionOfDWCValid"] = number(h.GetEntries() / validCount);
      if (fit.valid) {
        r["meanMeV"] = number(fit.mean * anchor);
        r["sigmaMeV"] = number(fit.sigma * anchor);
        r["resolution"] = number(fit.resolution);
        r["resolutionError"] = number(fit.resolutionError);
      }
      summary.push_back(r);
      output.cd();
      h.Write();
      if (fit.valid)
        fit.function->Write();
    }
    TNamed("EnergyMethod", method.c_str()).Write();
    TNamed("DWCConstants", constantsFile->GetTitle()).Write();
    TParameter<double>("CorrelationMM", correlationMM).Write();
    TParameter<double>("GeometryMM", geometryMM).Write();
    for (auto *h : coordinates)
      h->Write();
    decisions.Write();
    writeTable(stem.string() + ".tsv", summary,
               {"run", "method", "correlationMM", "geometryMM", "sample", "events",
                "fractionOfBaseline", "fractionOfDWCValid", "fitStatus", "fitValid",
                "meanMeV", "sigmaMeV", "resolution", "resolutionError"});
    draw(stem.string() + ".pdf", run, bulk, correlationMM, geometryMM, coordinates, spectra);
    std::cout << "DWC cut QA written to " << stem << " (.root, .tsv, .pdf)\n";
  } catch (const std::exception &error) {
    std::cerr << "DWC cut QA: " << error.what() << '\n';
    if (gROOT->IsBatch())
      gSystem->Exit(1);
  }
}
