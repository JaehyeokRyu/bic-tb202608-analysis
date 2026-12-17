#include "IntegrateADC.h"
#include "support/BulkReadoutMap.h"
#include "support/ReadWaveform.h"
#include <TUUID.h>

// root -l -b -q 'CalcBulkNPe.C(668,1.333,"/path/to/data","results_npe")'
// One row per waveform for the 30 mapped Bulk readouts.
// peakADCPerPE is the pedestal-subtracted peak height of one photoelectron.
void CalcBulkNPe(int run = 668, double peakADCPerPE = 1.333,
                 const char *dataDirectory = "data",
                 const char *outputDirectory = "results_npe") {
  using namespace bic;
  fs::path temporary;
  try {
    require(run > 0, "Run number must be positive");
    require(std::isfinite(peakADCPerPE) && peakADCPerPE > 0,
            "peakADCPerPE must be finite and positive");
    const std::string runName = Form("Run%05d", run);
    const fs::path inputPath = fs::path(dataDirectory) / (runName + ".root");
    TFile input(inputPath.c_str(), "READ");
    require(!input.IsZombie(), "Cannot read " + inputPath.string());

    const char *map = bulkMapName(run);
    const fs::path maps = fs::absolute(__FILE__).parent_path() / "maps";
    const auto channels = readBulkGeometry(maps / map);
    const fs::path out(outputDirectory);
    fs::create_directories(out);
    const auto result = out / (runName + "_PeakNPe.root");
    temporary = out / ("." + runName + "_PeakNPe_" + TUUID().AsString() + ".root");
    Long64_t rows = 0;
    {
      TFile output(temporary.c_str(), "CREATE");
      require(!output.IsZombie(), "Cannot write " + temporary.string());
      TTree values("npe", "Bulk peak-based NPe and ADC per waveform");
      UInt_t trigger = 0;
      int z = 0, y = 0, side = 0, mid = 0, cid = 0;
      double pedestal = 0, integratedADC = 0, peakADC = 0, npe = 0;
      values.Branch("trigger", &trigger);
      values.Branch("z", &z);
      values.Branch("y", &y);
      values.Branch("xSide", &side);
      values.Branch("mid", &mid);
      values.Branch("cid", &cid);
      values.Branch("pedestal", &pedestal);
      values.Branch("integratedADC", &integratedADC);
      values.Branch("peakADC", &peakADC);
      values.Branch("npe", &npe);

      for (const auto &[column, row, xSide, readoutMID, readoutCID] : channels) {
        z = column;
        y = row;
        side = xSide;
        mid = readoutMID;
        cid = readoutCID;
        const std::string name = Form("BIC_%d_%d", mid, cid);
        auto *tree = get<TTree>(input, name);
        Waveform<Short_t> wave(tree);
        TBranch *triggerBranch = nullptr;
        require(tree->SetBranchAddress("trig_number", &trigger, &triggerBranch) >= 0,
                "Missing trigger in " + name);
        const Long64_t waveforms = tree->GetEntries();
        require(waveforms > 0, "Empty Bulk channel " + name);
        for (Long64_t entry = 0; entry < waveforms; ++entry) {
          if (triggerBranch->GetEntry(entry) <= 0 || !wave.Read(entry, 51))
            throw std::runtime_error(name + " cannot read waveform at entry " +
                                     std::to_string(entry));
          // Use the same pedestal as the Bulk integral. Keep the integral in ADC units.
          const Charge charge = IntegrateADC(wave.samples);
          pedestal = charge.pedestal;
          integratedADC = charge.corrected;

          // Take the maximum in samples 20 through 50 and subtract the pedestal.
          double peak = wave.samples[20];
          for (int sample = 21; sample <= 50; ++sample)
            peak = std::max(peak, double(wave.samples[sample]));
          peakADC = peak - pedestal;
          npe = peakADC / peakADCPerPE;
          require(std::isfinite(npe), "Nonfinite NPe in " + name);
          require(values.Fill() >= 0, "Cannot write NPe row");
        }
        tree->ResetBranchAddresses();
      }
      rows = values.GetEntries();
      output.cd();
      require(values.Write() > 0 &&
                  TParameter<double>("PeakADCPerPE", peakADCPerPE).Write() > 0 &&
                  TParameter<int>("Run", run).Write() > 0 &&
                  TNamed("Mapping", map).Write() > 0,
              "Cannot write NPe output");
      output.Flush();
      require(!output.TestBit(TFile::kWriteError), "NPe output write failed");
    }
    fs::rename(temporary, result);
    std::cout << result << ": " << rows << " waveforms, peak ADC per PE = "
              << peakADCPerPE << '\n';
  } catch (const std::exception &error) {
    if (!temporary.empty()) {
      std::error_code ignored;
      fs::remove(temporary, ignored);
    }
    std::cerr << "CalcBulkNPe: " << error.what() << '\n';
    if (gROOT->IsBatch())
      gSystem->Exit(1);
  }
}
