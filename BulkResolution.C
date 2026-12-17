#include "BulkScanRuns.h"
#include "FitEnergy.h"
#include "support/BulkResolutionInput.h"

// Bare Bulk. Compare channel-by-channel constants and one uniform conversion.
// The 3 GeV electron MC mean sets the final energy scale.
void BulkResolution(const char *workDirectory = "results",
                    const char *referenceDirectory = "reference",
                    const char *eventDirectory = "",
                    const char *fitModel = "gaussian") {
  using namespace bic;
  try {
    const bool useCrystalBall = energyFitModel(fitModel) == EnergyFitModel::CrystalBall;
    bool hasScaleRun = false;
    for (const auto &point : bulkScanRuns)
      if (point.run == 668 && point.energyGeV == 3.0)
        hasScaleRun = true;
    require(hasScaleRun,
            "Keep Run668 at 3 GeV in BulkScanRuns.h for the Bulk energy scale");

    fs::path work(workDirectory), ref(referenceDirectory);
    fs::path out = work / "Energy";
    fs::create_directories(out);
    fs::path cache =
        (*eventDirectory ? fs::path(eventDirectory) : work / "Events") /
        "BulkEvents.root";
    constexpr double electronStartingScale = .481640136368236;
    TFile input(cache.c_str(), "READ"),
        target((out / "BulkSpectra.root").c_str(), "RECREATE"),
        emc((ref / "BK2_e-_3_GeV_hist.root").c_str(), "READ"),
        mmc((ref / "BK2_mu-_3_GeV_tree.root").c_str(), "READ");
    require(!target.IsZombie(), "Cannot write Bulk spectra");
    double mcMean = get<TH1>(emc, "totEdep")->GetMean();
    auto electronConstants = constants(work / "Bulk/BulkElectron.dat");
    auto muonConstants = constants(work / "Bulk/BulkMuon.dat");
    auto uniform = bulkScanInput::uniformReferences(input, target, mmc, mcMean);
    double ke = uniform.electron, km = uniform.muon;
    std::map<int, Fit> rawFits;
    std::map<std::string, double> anchorMeans;
    std::map<int, std::pair<Long64_t, size_t>> counts;
    std::vector<Row> rows;
    auto fitSpectrum = [&](TH1D &hist, const std::string &name, int run,
                           const std::string &method) {
      if (!useCrystalBall || run == 668) {
        auto f = gaussian(hist, name, false);
        require(f.valid, "Bare Bulk Gaussian failed for " + name);
        if (run == 668)
          anchorMeans[method] = f.mean;
        if (!useCrystalBall)
          return f;
        // The Gaussian in this branch supplies the common energy scale.
        hist.GetListOfFunctions()->Delete();
      }
      auto f = crystalBall(hist, name);
      if (!f.valid)
        std::cerr << "Crystal Ball fit failed for " << name << " (status "
                  << f.status << ")\n";
      return f;
    };
    for (const auto &point : bulkScanRuns) {
      int run = point.run;
      auto a = bulkScanInput::readEvents(input, run);
      std::vector<double> raw;
      for (auto &q : a.q)
        raw.push_back(sum30(q.data()));
      auto hraw = histogram("hRawTotal_Run" + std::to_string(run), raw, 1000,
                            -500 / ke, 10000 / ke);
      auto r = fitSpectrum(*hraw, "fRawTotal_Run" + std::to_string(run), run, "raw");
      target.cd();
      hraw->Write();
      if (r.function)
        r.function->Write();
      rawFits[run] = std::move(r);
      for (std::string method : {"channel_e", "channel_mu"}) {
        bool electron = method == "channel_e";
        const auto &constants = electron ? electronConstants : muonConstants;
        double startingScale = electron ? electronStartingScale : 1.;
        std::vector<double> values;
        std::array<double, 30> weights{};
        for (int ch = 0; ch < 30; ++ch) {
          const auto &g = a.geometry[ch];
          weights[ch] = constants.at({1, g[0], g[1], g[2]});
          require(weights[ch] > 0 && std::isfinite(weights[ch]),
                  "Invalid active Bulk constant");
        }
        // Each event contains the 30 signed, pedestal-subtracted ADC integrals.
        for (const auto &adc : a.q) {
          double energy = 0;
          for (int ch = 0; ch < 30; ++ch)
            energy += weights[ch] * adc[ch];
          values.push_back(energy * startingScale);
        }
        auto h = histogram("h" + method + "_Run" + std::to_string(run), values,
                           electron ? 1000 : 2000, electron ? -500 : -1000,
                           electron ? 10000 : 39000);
        auto f = fitSpectrum(*h, "f" + method + "_Run" + std::to_string(run), run, method);
        auto row = fitrow(f);
        row["method"] = method;
        row["run"] = std::to_string(run);
        row["beamEnergyGeV"] = number(point.energyGeV);
        row["selected"] = std::to_string(a.selected);
        row["complete"] = std::to_string(a.q.size());
        rows.push_back(row);
        target.cd();
        h->Write();
        if (f.function)
          f.function->Write();
      }
      counts[run] = {a.selected, a.q.size()};
    }

    // Scale the fitted mean and sigma using the 3 GeV MC anchor.
    double effective = mcMean / anchorMeans.at("raw"),
           adjustment = mcMean / anchorMeans.at("channel_e");
    double electronScale = electronStartingScale * adjustment;
    double muonScale = mcMean / anchorMeans.at("channel_mu");
    for (const auto &point : bulkScanRuns) {
      int run = point.run;
      for (std::string method : {"sum_e", "sum_mu"}) {
        auto row = fitrow(rawFits.at(run));
        row["method"] = method;
        row["run"] = std::to_string(run);
        row["beamEnergyGeV"] = number(point.energyGeV);
        row["selected"] = std::to_string(counts.at(run).first);
        row["complete"] = std::to_string(counts.at(run).second);
        for (std::string field :
             {"low", "high", "mean", "meanError", "sigma", "sigmaError"})
          row[field] = number(std::stod(row[field]) * effective);
        rows.push_back(row);
      }
    }
    for (auto &r : rows) {
      double scale = r["method"] == "channel_e"    ? adjustment
                     : r["method"] == "channel_mu" ? muonScale
                                                   : 1.;
      if (scale != 1)
        for (std::string field :
             {"low", "high", "mean", "meanError", "sigma", "sigmaError"})
          r[field] = number(std::stod(r[field]) * scale);
      if (r.at("valid") == "True") {
        double beam = 1000 * std::stod(r["beamEnergyGeV"]);
        r["linearity"] = number(std::stod(r["mean"]) / beam);
        r["linearityError"] = number(std::stod(r["meanError"]) / beam);
      } else {
        for (const char *field : {"mean", "meanError", "sigma", "sigmaError",
                                  "chi2NDF", "resolution", "resolutionError"})
          r[field].clear();
      }
    }
    writeTable(out / "BulkFits.tsv", rows,
               {"method", "beamEnergyGeV", "run", "selected", "complete",
                "status", "valid", "low", "high", "mean", "meanError", "sigma",
                "sigmaError", "chi2NDF", "resolution", "resolutionError",
                "linearity", "linearityError"});
    writeTable(out / "Scales.tsv",
               {{{"name", "BulkElectron"}, {"value", number(electronScale)}},
                {{"name", "BulkMuon"}, {"value", number(muonScale)}},
                {{"name", "UniformEffective"}, {"value", number(effective)}},
                {{"name", "UniformElectronK"}, {"value", number(ke)}},
                {{"name", "UniformMuonK"}, {"value", number(km)}},
                {{"name", "MC3GeVAnchor"}, {"value", number(mcMean)}}},
               {"name", "value"});
    target.cd();
    if (useCrystalBall)
      TNamed("EnergyFitModel", fitModel).Write();
    TNamed("HistogramScope", "Pre-anchor histograms and fits retained for "
                             "comparison; final anchored "
                             "parameters are in BulkFits.tsv and Scales.tsv")
        .Write();
    target.Close();
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(1);
  }
}
