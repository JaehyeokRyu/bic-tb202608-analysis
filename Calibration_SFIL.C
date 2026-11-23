#include "IntegrateADC.h"
#include "support/BICFit.h"
#include "support/SFILCalibrationInput.h"
#include "support/WriteConstants.h"

// Run ROOT -> BIC waveform -> positive ADC spectrum -> C = 0.5 * MC / data.
void Calibration_SFIL(
    const char *dataDirectory = "data",
    const char *outputDirectory = "results/SFIL",
    const char *referenceDirectory = "reference", const char *runList = "") {
  using namespace bic;
  try {
    require(*dataDirectory, "Give the directory containing RunNNNNN.root");
    fs::path out(outputDirectory), ref(referenceDirectory),
        dataPath(dataDirectory);
    auto runs = table(*runList ? fs::path(runList) : ref / "SFILRuns.tsv");
    auto mc = table(ref / "SFILMC.tsv");
    fs::create_directories(out);
    TFile spectra((out / "Calibration.root").c_str(), "RECREATE");
    require(!spectra.IsZombie(), "Cannot write SFIL calibration spectra");
    TNamed("SFILIntegration", "20..50;31*p10").Write();
    std::vector<Row> results;
    std::set<std::tuple<int, std::string, int>> usedLayers;

    for (const auto &item : runs) {
      int run = std::stoi(item.at("run")),
          module = std::stoi(item.at("physicalSFIL"));
      int layer = std::stoi(item.at("layer"));
      std::string particle = item.at("particle");
      bool electron = particle == "e-";
      require((electron || particle == "mu-") && (module == 6 || module == 7) &&
                  layer >= 1 && layer <= 5 &&
                  usedLayers.emplace(module, particle, layer).second,
              "Invalid SFIL run-list row");

      fs::path fileName = dataPath / Form("Run%05d.root", run);
      TFile input(fileName.c_str(), "READ");
      require(!input.IsZombie(), "Cannot read " + fileName.string());
      auto *ck1 = get<TTree>(input, "FADC_2_0");
      auto *ck2 = get<TTree>(input, "FADC_2_1");
      Waveform<UShort_t> first(ck1), second(ck2);
      for (int side : {0, 1}) {
        auto [mid, cid] = SFILChannel(module, layer, side);
        std::string treeName = Form("BIC_%d_%d", mid, cid);
        auto *tree = get<TTree>(input, treeName);
        Waveform<Short_t> wave(tree);
        TH1D adc(Form("SFIL%d_Run%d_MID%d_CID%d", module, run, mid, cid),
                 ";Pedestal-corrected ADC;Events", electron ? 6000 : 24000,
                 -600000, 600000);
        adc.SetDirectory(nullptr);

        double pedestalSum = 0.;
        Long64_t valid = 0, positive = 0;
        // SFIL 캘리브레이션은 두 Cherenkov 트리와 BIC 트리의 같은 entry를
        // 읽는다.
        for (Long64_t entry = 0;
             entry < std::min(ck1->GetEntries(), ck2->GetEntries()); ++entry) {
          if (electron) {
            if (!first.Read(entry, 20) || !second.Read(entry, 20))
              continue;
            double peak1 = cherenkov::Peak(first.length, first.samples);
            double peak2 = cherenkov::Peak(second.length, second.samples);
            if (!cherenkov::PassCherenkov(peak1, peak2, 50, 30))
              continue;
          }
          if (!wave.Read(entry, 51))
            continue;
          Charge charge = IntegrateADC(wave.samples);
          pedestalSum += charge.pedestal;
          ++valid;
          if (charge.corrected > 0) {
            adc.Fill(charge.corrected);
            ++positive;
          }
        }
        tree->ResetBranchAddresses();
        std::string label = fileName.filename().string() + " " + treeName;
        require(valid > 0 && pedestalSum / valid < 100,
                "Missing waveforms or excluded by pedestal mean: " + label);

        double measured = adc.GetMean();
        if (!electron) {
          auto fit = sfilfit::DataMuonMPV(
              adc, Form("fSFIL%d_Run%d_side%d", module, run, side));
          require(fit.valid, "SFIL fit failed: " + label + " " + fit.status);
          measured = fit.value;
        }
        require(positive > 0 && std::isfinite(measured) && measured > 0,
                "Invalid SFIL ADC: " + label);
        auto sim = std::find_if(mc.begin(), mc.end(), [&](const Row &r) {
          return r.at("physicalSFIL") == item.at("physicalSFIL") &&
                 r.at("particle") == particle &&
                 r.at("layer") == item.at("layer") &&
                 r.at("xSide") == std::to_string(side);
        });
        require(sim != mc.end(), "Missing SFIL reference MC: " + label);
        double simulated = std::stod(sim->at("simReference"));
        Row result = item;
        result["detectorType"] = "0";
        result["zIndex"] = module == 6 ? "3" : "4";
        result["yIndex"] = std::to_string(layer - 1);
        result["xSide"] = std::to_string(side);
        result["MID"] = std::to_string(mid);
        result["CID"] = std::to_string(cid);
        result["simReference"] = sim->at("simReference");
        result["dataReference"] = number(measured);
        result["constant"] = number(0.5 * simulated / measured);
        result["positiveEntries"] = std::to_string(positive);
        results.push_back(result);
        spectra.cd();
        adc.Write();
      }
    }
    require(usedLayers.size() == 20,
            "SFIL list must include five layers per module and particle");
    writeTable(out / "Constants.tsv", results,
               {"physicalSFIL", "particle", "run", "layer", "MID", "CID",
                "zIndex", "yIndex", "xSide", "dataReference", "simReference",
                "constant", "positiveEntries"});
    WriteConstants(out / "SFILElectron.dat", results, "e-");
    WriteConstants(out / "SFILMuon.dat", results, "mu-");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(1);
  }
}
