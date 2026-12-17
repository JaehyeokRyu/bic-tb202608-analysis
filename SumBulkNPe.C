#include "support/BICCommon.h"
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <TUUID.h>
#include <bitset>

namespace bulkNPe {
constexpr int nRows = 3, nColumns = 5;
constexpr int nModules = nRows * nColumns, nReadouts = 2 * nModules;

struct Event {
  UInt_t trigger;
  std::array<double, nReadouts> integratedADC{}, npe{};
  std::bitset<nReadouts> matched;
};
} // namespace bulkNPe

// Match CalcBulkNPe's waveform rows to the triggers already selected by PrepareEvents.
void SumBulkNPe(int run = 668, const char *npeDirectory = "results_npe",
               const char *preparedFile = "results/Events/BulkEvents.root") {
  using namespace bic;
  using namespace bulkNPe;
  fs::path temporary;
  try {
    require(run > 0, "Run number must be positive");
    const std::string runName = Form("Run%05d", run);
    const fs::path out(npeDirectory);
    TFile waveforms((out / (runName + "_PeakNPe.root")).c_str(), "READ");
    TFile prepared(preparedFile, "READ");
    require(!waveforms.IsZombie() && !prepared.IsZombie(),
            "Open the CalcBulkNPe output and the prepared BulkEvents.root");
    require(get<TParameter<int>>(waveforms, "Run")->GetVal() == run,
            "Wrong run in the CalcBulkNPe output");
    const double peakADCPerPE = get<TParameter<double>>(waveforms, "PeakADCPerPE")->GetVal();
    require(std::isfinite(peakADCPerPE) && peakADCPerPE > 0,
            "Invalid peak ADC per photoelectron");

    // Use the same readout order as the prepared Bulk energy analysis.
    auto *runDir = get<TDirectory>(prepared, runName);
    auto *geometry = get<TTree>(*runDir, "geometry");
    TTreeReader channels(geometry);
    TTreeReaderArray<int> cell(channels, "values"); // z, y, side, MID, CID
    std::map<std::pair<int, int>, int> readout;
    std::array<int, nReadouts> module{};
    std::bitset<nReadouts> sides;
    int ch = 0;
    while (channels.Next()) {
      require(ch < nReadouts && cell.GetSize() == 5 &&
                  cell[0] >= 0 && cell[0] < nColumns && cell[1] >= 0 &&
                  cell[1] < nRows && (cell[2] == 0 || cell[2] == 1),
              "Invalid prepared Bulk geometry");
      module[ch] = nRows * cell[0] + cell[1];
      const int side = 2 * module[ch] + cell[2];
      require(!sides.test(side) && readout.emplace(std::make_pair(cell[3], cell[4]), ch).second,
              "Repeated Bulk readout in geometry");
      sides.set(side);
      ++ch;
    }
    require(sides.all() && channels.GetEntryStatus() == TTreeReader::kEntryBeyondEnd,
            "Expected two readouts for each of the 15 Bulk modules");

    // Read the selected triggers and retain the ADCs as a check on the match.
    TTreeReader selected(get<TTree>(*runDir, "events"));
    TTreeReaderValue<UInt_t> trigger(selected, "trigger");
    TTreeReaderArray<double> correctedADC(selected, "correctedADC");
    std::map<UInt_t, size_t> eventIndex;
    std::vector<Event> events;
    while (selected.Next()) {
      require(correctedADC.GetSize() == nReadouts &&
                  eventIndex.emplace(*trigger, events.size()).second,
              "Invalid or repeated prepared event");
      events.push_back({*trigger});
      std::copy(correctedADC.begin(), correctedADC.end(), events.back().integratedADC.begin());
    }
    require(!events.empty() && selected.GetEntryStatus() == TTreeReader::kEntryBeyondEnd,
            "Cannot read selected Bulk events");

    TTreeReader waves(get<TTree>(waveforms, "npe"));
    TTreeReaderValue<UInt_t> waveTrigger(waves, "trigger");
    TTreeReaderValue<int> mid(waves, "mid"), cid(waves, "cid");
    TTreeReaderValue<double> integral(waves, "integratedADC"), npe(waves, "npe");
    while (waves.Next()) {
      const auto match = eventIndex.find(*waveTrigger);
      if (match == eventIndex.end())
        continue;
      auto &event = events[match->second];
      const auto channel = readout.find({*mid, *cid});
      require(channel != readout.end(), "Unknown Bulk readout in the NPe input");
      const int index = channel->second;
      // Keep the first waveform for each trigger/readout, as in PrepareEvents.
      if (event.matched.test(index))
        continue;
      require(*integral == event.integratedADC[index] && std::isfinite(*npe),
              "Waveform mismatch at trigger " + std::to_string(event.trigger));
      event.npe[index] = *npe;
      event.matched.set(index);
    }
    require(waves.GetEntryStatus() == TTreeReader::kEntryBeyondEnd, "Cannot read waveform NPe");
    for (const auto &event : events)
      require(event.matched.all(), "Missing Bulk readout at trigger " + std::to_string(event.trigger));

    const auto result = out / (runName + "_PeakNPeEvents.root");
    temporary = out / ("." + runName + "_PeakNPeEvents_" + TUUID().AsString() + ".root");
    {
      TFile output(temporary.c_str(), "CREATE");
      require(!output.IsZombie(), "Cannot write " + temporary.string());
      TTree sums("events", "Peak NPe for the selected Bulk events");
      UInt_t eventTrigger = 0;
      double npeByReadout[nReadouts], npeByModule[nModules], totalNPe = 0;
      sums.Branch("trigger", &eventTrigger);
      sums.Branch("npeByReadout", npeByReadout, "npeByReadout[30]/D");
      sums.Branch("npeByModule", npeByModule, "npeByModule[15]/D");
      sums.Branch("totalNPe", &totalNPe);
      for (const auto &event : events) {
        eventTrigger = event.trigger;
        std::fill(npeByModule, npeByModule + nModules, 0.);
        totalNPe = 0;
        for (int i = 0; i < nReadouts; ++i) {
          npeByReadout[i] = event.npe[i];
          npeByModule[module[i]] += event.npe[i]; // Add the +X and -X counts.
          totalNPe += event.npe[i];
        }
        require(sums.Fill() >= 0, "Cannot write event NPe");
      }
      output.cd();
      auto *outputGeometry = geometry->CloneTree();
      require(outputGeometry && outputGeometry->Write() > 0 && sums.Write() > 0 &&
                  TParameter<int>("Run", run).Write() > 0 &&
                  TParameter<double>("PeakADCPerPE", peakADCPerPE).Write() > 0 &&
                  TNamed("PreparedEvents", preparedFile).Write() > 0,
              "Cannot write event NPe output");
      output.Flush();
      require(!output.TestBit(TFile::kWriteError), "NPe event output write failed");
    }
    fs::rename(temporary, result);
    std::cout << result << ": " << events.size() << " selected Bulk events\n";
  } catch (const std::exception &error) {
    if (!temporary.empty()) {
      std::error_code ignored;
      fs::remove(temporary, ignored);
    }
    std::cerr << "SumBulkNPe: " << error.what() << '\n';
    if (gROOT->IsBatch())
      gSystem->Exit(1);
  }
}
