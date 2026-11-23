#include "support/BICFit.h"
#include "support/BulkCalibrationInput.h"
#include "support/WriteConstants.h"

// Run ROOT -> BIC waveform -> ADC spectrum -> C = MC / data.
void Calibration_Bulk(
    const char *dataDirectory = "data",
    const char *outputDirectory = "results/Bulk",
    const char *referenceDirectory = "reference", const char *runList = "") {
  using namespace bic;
  try {
    require(*dataDirectory, "Give the directory containing RunNNNNN.root");
    fs::path out(outputDirectory), ref(referenceDirectory),
        dataPath(dataDirectory);
    auto runs = table(*runList ? fs::path(runList) : ref / "BulkRuns.tsv");
    fs::create_directories(out);
    TFile spectra((out / "Calibration.root").c_str(), "RECREATE");
    require(!spectra.IsZombie(), "Cannot write Bulk calibration spectra");
    std::vector<Row> constantsTable, pedestalAudit;
    std::set<std::pair<std::string, int>> usedRows;

    for (const auto &item : runs) {
      std::string particle = item.at("particle");
      bool electron = particle == "e-";
      int run = std::stoi(item.at("run")), y = std::stoi(item.at("row")) - 1;
      require((electron || particle == "mu-") && y >= 0 && y < 3 &&
                  usedRows.emplace(particle, y).second,
              "Invalid Bulk run-list row");
      fs::path fileName = dataPath / Form("Run%05d.root", run);
      TFile input(fileName.c_str(), "READ");
      require(!input.IsZombie(), "Cannot read " + fileName.string());

      // 전자는 Cherenkov 두 채널을 통과한 trigger, 뮤온은 각 채널의 전체 entry.
      std::vector<UInt_t> selected;
      if (electron)
        selected = bulkInput::ElectronTriggers(input);
      auto channels = bulkInput::CalibrationMap(electron);
      TFile mc((ref / (electron ? "BK2_e-_3_GeV_hist.root"
                                : "BK2_mu-_3_GeV_hist.root"))
                   .c_str(),
               "READ");

      for (const auto &channel : channels) {
        if (channel.key.yIndex != y)
          continue;
        int z = channel.key.zIndex, side = channel.key.xSide;
        std::string name = Form("Run%d_z%d_y%d_side%d", run, z, y, side);
        std::string treeName = Form("BIC_%d_%d", channel.mid, channel.cid);
        auto *tree = get<TTree>(input, treeName);
        auto entries = bulkInput::BICEntries(*tree, electron, selected);
        Waveform<Short_t> wave(tree);
        TH1D adc(("h" + std::string(electron ? "Electron_" : "Muon_") + name)
                     .c_str(),
                 ";Pedestal-corrected ADC;Events", electron ? 8000 : 6000,
                 electron ? -1280000. : -30000., electron ? 1280000. : 270000.);
        adc.SetDirectory(nullptr);

        // Bulk 캘리브레이션은 샘플마다 pedestal을 뺀 뒤 합한다.
        double pedestalSum = 0.;
        Long64_t valid = 0;
        for (Long64_t entry : entries) {
          if (!wave.Read(entry, 51))
            continue;
          double pedestal = 0.;
          for (int sample = 0; sample < 10; ++sample)
            pedestal += wave.samples[sample];
          pedestal /= 10.;
          double integral = 0.;
          for (int sample = 20; sample <= 50; ++sample)
            integral += wave.samples[sample] - pedestal;
          adc.Fill(integral);
          pedestalSum += pedestal;
          ++valid;
        }
        tree->ResetBranchAddresses();
        std::string label = fileName.filename().string() + " " + treeName;
        require(valid > 0, "No valid calibration waveforms: " + label);
        double pedestalMean = pedestalSum / valid;
        require(pedestalMean < 100,
                "Calibration run excluded by pedestal mean: " + label);
        pedestalAudit.push_back({{"species", electron ? "electron" : "muon"},
                                 {"run", item.at("run")},
                                 {"row", item.at("row")},
                                 {"zIndex", std::to_string(z)},
                                 {"xSide", std::to_string(side)},
                                 {"MID", std::to_string(channel.mid)},
                                 {"CID", std::to_string(channel.cid)},
                                 {"validWaveforms", std::to_string(valid)},
                                 {"pedestalMean", number(pedestalMean)},
                                 {"excludedRun100", "False"},
                                 {"excludedRun90", "False"}});

        // 같은 열의 가운데 MC 셀을 기준으로 쓴다.
        int simID = 27 + 3 * z;
        auto *sim = get<TH1>(mc, Form("Edep_M%d", simID));
        bool unplugged = z == 5 && side == 0;
        double measured = adc.GetMean(), simulated = sim->GetMean();
        if (!electron) {
          auto dataFit = bicfit::FitDataMPV(
              adc, Form("fDataMPV_Run%05d_z%d_y%d_s%d", run, z, y, side));
          auto mcFit = bicfit::FitSimulationMPV(
              *sim,
              Form("fSimMPV_M%d_Run%05d_z%d_y%d_s%d", simID, run, z, y, side));
          require(unplugged || (dataFit.valid && mcFit.valid),
                  "Muon fit failed: " + label + " " + dataFit.reason + ", " +
                      mcFit.reason);
          measured = dataFit.value;
          simulated = mcFit.value;
          spectra.cd();
          if (dataFit.function)
            dataFit.function->Write();
        }
        spectra.cd();
        adc.Write();

        double constant = unplugged ? 0. : simulated / measured;
        require(std::isfinite(constant) && constant >= 0,
                "Invalid Bulk constant: " + label);
        std::ostringstream value;
        value << std::setprecision(12) << constant;
        constantsTable.push_back(
            {{"particle", particle},
             {"run", item.at("run")},
             {"detectorType", "1"},
             {"MID", std::to_string(channel.mid)},
             {"CID", std::to_string(channel.cid)},
             {"simID", std::to_string(simID)},
             {"zIndex", std::to_string(z)},
             {"yIndex", std::to_string(y)},
             {"xSide", std::to_string(side)},
             {"dataReference", number(measured)},
             {"simReference", number(simulated)},
             {"constant", number(std::stod(value.str()))},
             {"status", unplugged ? "unplugged" : "valid"}});
      }
    }
    require(usedRows.size() == 6,
            "Bulk run list must include three rows for each particle");
    writeTable(out / "Constants.tsv", constantsTable,
               {"particle", "run", "MID", "CID", "simID", "zIndex", "yIndex",
                "xSide", "dataReference", "simReference", "constant",
                "status"});
    WriteConstants(out / "BulkElectron.dat", constantsTable, "e-");
    WriteConstants(out / "BulkMuon.dat", constantsTable, "mu-");
    for (auto &r : pedestalAudit)
      for (const auto &other : pedestalAudit)
        if (other.at("run") == r.at("run") &&
            std::stod(other.at("pedestalMean")) >= 90)
          r["excludedRun90"] = "True";
    writeTable(out / "PedestalAudit.tsv", pedestalAudit,
               {"species", "run", "row", "zIndex", "xSide", "MID", "CID",
                "validWaveforms", "pedestalMean", "excludedRun100",
                "excludedRun90"});
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(1);
  }
}
