#include "DWCConstants.h"
#include "DWCTiming.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const double invalid = std::numeric_limits<double>::quiet_NaN();

struct DWCTimes {
  std::array<int, 8> copies{};
  std::array<double, 8> time{};
};

enum DWCStatus { Good, Missing, Duplicate, InvalidTiming };

// Attach each channel's time by trigger. A repeated hit remains ambiguous.
void ReadChannel(TFile &input, int channel, bool useCohort,
                 std::map<UInt_t, DWCTimes> &times) {
  const std::string name = Form("FADC_%d_%d", 3 + channel / 4, channel % 4);
  auto *tree = input.Get<TTree>(name.c_str());
  if (!tree || !tree->GetBranch("trig_number") || !tree->GetBranch("wave_data"))
    throw std::runtime_error("Missing DWC tree or branches: " + name);
  TTreeReader reader(tree);
  TTreeReaderValue<UInt_t> trigger(reader, "trig_number");
  TTreeReaderArray<UShort_t> wave(reader, "wave_data");

  while (reader.Next()) {
    auto hit = times.find(*trigger);
    if (hit == times.end()) {
      if (useCohort)
        continue;
      hit = times.try_emplace(*trigger).first;
    }
    auto &event = hit->second;
    if (++event.copies[channel] == 1)
      event.time[channel] = dwc::FindLeadingEdgeTime(wave, wave.GetSize(), 0.20);
  }
  if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
    throw std::runtime_error("Could not read DWC waveform tree: " + name);
}

DWCStatus StationStatus(const DWCTimes &event, int first) {
  DWCStatus status = Good;
  for (int ch = first; ch < first + 4; ++ch) {
    if (event.copies[ch] == 0)
      return Missing;
    if (event.copies[ch] > 1)
      status = Duplicate;
    else if (status == Good && !std::isfinite(event.time[ch]))
      status = InvalidTiming;
  }
  return status;
}

double Position(double delta, const DWCAxisCalibration &calibration) {
  return calibration.slope * delta + calibration.offset + calibration.alignment;
}
} // namespace

void DWC_FADC_DrawCalibrated(
    int run = 668, const char *dataDirectory = "data",
    const char *outputDirectory = "results_dwc",
    const char *constantsFile = "reference/dwc/DWC_calibration_constants.txt",
    const char *cohortFile = "") {
  try {
    const bool useCohort = *cohortFile;
    DWCConstants calibration;
    if (!LoadDWCConstants(constantsFile, calibration, true))
      throw std::runtime_error(std::string("Need all 12 DWC constants in ") +
                               constantsFile);

    TFile input(Form("%s/Run%05d.root", dataDirectory, run), "READ");
    if (input.IsZombie())
      throw std::runtime_error("Could not open the event-built run ROOT file");
    std::vector<UInt_t> sequence;
    std::map<UInt_t, DWCTimes> times;
    if (useCohort) {
      TFile cohort(cohortFile, "READ");
      auto *tree = cohort.Get<TTree>(Form("Run%05d/events", run));
      if (!tree || !tree->GetBranch("trigger"))
        throw std::runtime_error("Could not find the run's prepared trigger tree");
      TTreeReader reader(tree);
      TTreeReaderValue<UInt_t> trigger(reader, "trigger");
      while (reader.Next()) {
        sequence.push_back(*trigger);
        times.try_emplace(*trigger);
      }
      if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("Could not read the prepared trigger list");
    }
    for (int ch = 0; ch < 8; ++ch)
      ReadChannel(input, ch, useCohort, times);
    if (!useCohort)
      for (const auto &entry : times)
        sequence.push_back(entry.first);

    gSystem->mkdir(outputDirectory, true);
    const std::string outputPath = Form("%s/Run%05d_DWC", outputDirectory, run);
    TFile output((outputPath + ".root").c_str(), "RECREATE");
    if (output.IsZombie())
      throw std::runtime_error("Could not write " + outputPath + ".root");
    TH2D xy1("dwc1_xy", Form("Run %05d DWC1;X (mm);Y (mm)", run),
             400, -40, 40, 400, -40, 40);
    TH2D xy2("dwc2_xy", Form("Run %05d DWC2;X (mm);Y (mm)", run),
             400, -40, 40, 400, -40, 40);
    TH2D x("dwc_x_correlation", Form("Run %05d X correlation;DWC1 X (mm);DWC2 X (mm)", run),
           400, -40, 40, 400, -40, 40);
    TH2D y("dwc_y_correlation", Form("Run %05d Y correlation;DWC1 Y (mm);DWC2 Y (mm)", run),
           400, -40, 40, 400, -40, 40);
    TTree events("events", "DWC coordinates indexed by input trigger");
    UInt_t trigger = 0;
    Int_t status1 = 0, status2 = 0;
    double x1 = invalid, y1 = invalid, x2 = invalid, y2 = invalid;
    events.Branch("trigger", &trigger);
    events.Branch("status1", &status1);
    events.Branch("status2", &status2);
    events.Branch("x1_mm", &x1);
    events.Branch("y1_mm", &y1);
    events.Branch("x2_mm", &x2);
    events.Branch("y2_mm", &y2);
    Long64_t counts[2][4]{};
    for (UInt_t id : sequence) {
      trigger = id;
      const auto &event = times.at(id);
      const auto &t = event.time; // L, R, U, D at each station
      status1 = StationStatus(event, 0);
      status2 = StationStatus(event, 4);
      ++counts[0][status1];
      ++counts[1][status2];
      x1 = y1 = x2 = y2 = invalid;
      if (status1 == Good) {
        x1 = Position(t[1] - t[0], calibration.dwc1x);
        y1 = Position(t[2] - t[3], calibration.dwc1y);
        xy1.Fill(x1, y1);
      }
      if (status2 == Good) {
        x2 = Position(t[5] - t[4], calibration.dwc2x);
        y2 = Position(t[6] - t[7], calibration.dwc2y);
        xy2.Fill(x2, y2);
      }
      if (status1 == Good && status2 == Good) {
        x.Fill(x1, x2);
        y.Fill(y1, y2);
      }
      events.Fill();
    }
    TNamed("DWCConstants", constantsFile).Write();
    TNamed("DWCInput", input.GetName()).Write();
    TNamed("Cohort", useCohort ? cohortFile : "Union of DWC trigger IDs").Write();
    TNamed("DWCStatus", "0: good, 1: missing, 2: duplicate, 3: invalid timing").Write();
    TParameter<Long64_t>("BothValid", x.GetEntries()).Write();
    TCanvas canvas("cDWC", Form("Run %05d DWC", run), 1200, 900);
    canvas.Divide(2, 2);
    TH2D *plots[] = {&xy1, &xy2, &x, &y};
    for (int pad = 0; pad < 4; ++pad) {
      canvas.cd(pad + 1);
      gPad->SetLeftMargin(0.13);
      gPad->SetRightMargin(0.16);
      gPad->SetBottomMargin(0.13);
      plots[pad]->SetStats(false);
      plots[pad]->Draw("COLZ");
    }
    output.Write();
    canvas.SaveAs((outputPath + ".pdf").c_str());

    std::cout << "Run " << run << " input rows=" << sequence.size()
              << ", both stations valid=" << x.GetEntries() << '\n';
    for (int station = 0; station < 2; ++station)
      std::cout << "DWC" << station + 1 << " good=" << counts[station][Good]
                << " missing=" << counts[station][Missing]
                << " duplicate=" << counts[station][Duplicate]
                << " invalid timing=" << counts[station][InvalidTiming] << '\n';
  } catch (const std::exception &error) {
    std::cerr << "DWC QA: " << error.what() << '\n';
    if (gROOT->IsBatch())
      gSystem->Exit(1);
  }
}
