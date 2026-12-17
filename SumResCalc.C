#include "FitEnergy.h"
#include "support/CombinedInput.h"

// 매 이벤트에 대해 E = g * sum(C_Bulk * ADC) + E_SFIL.
// SFIL의 전자/뮤온 유래 상수 두 가지를 같은 이벤트에 적용한다.
void SumResCalc(const char *workDirectory = "results",
                const char *eventDirectory = "",
                const char *fitModel = "gaussian") {
  using namespace bic;
  try {
    const bool useCrystalBall = energyFitModel(fitModel) == EnergyFitModel::CrystalBall;
    fs::path work(workDirectory);
    fs::path out = work / "Energy";
    auto prep = *eventDirectory ? fs::path(eventDirectory) : work / "Events";
    auto inputPath = prep / "BulkPedestal10_MatchedADC.root";
    auto weights = combinedInput::bulkWeights(
        work / "Bulk", work / "SFIL", inputPath, prep / "channel_mapping.tsv");
    double scale = combinedInput::electronScale(out / "Scales.tsv");
    TFile input(inputPath.c_str(), "READ");
    TFile output((out / "CombinedSpectra.root").c_str(), "RECREATE");
    require(!output.IsZombie(), "Cannot write combined spectra");

    const int runs[] = {778, 779, 781, 782, 786, 815};
    const double beamGeV[] = {.5, 1, 2, 3, 4, 3};
    const std::string methods[] = {"bulkPed10Only", "bulkPed10PlusSFIL_e",
                                   "bulkPed10PlusSFIL_mu"};
    std::vector<Row> rows;

    for (int scan = 0; scan < 6; ++scan) {
      int run = runs[scan];
      auto *events = get<TTree>(input, Form("Run%05d/events", run));
      UInt_t trigger = 0;
      double adc[30], raw[30], pedestal[30], sfilElectron = 0, sfilMuon = 0;
      events->SetBranchAddress("trigger", &trigger);
      events->SetBranchAddress("correctedADC", adc);
      events->SetBranchAddress("rawADC", raw);
      events->SetBranchAddress("pedestal10", pedestal);
      events->SetBranchAddress("sfElectronMeV", &sfilElectron);
      events->SetBranchAddress("sfMuonMeV", &sfilMuon);

      output.cd();
      auto *directory = output.mkdir(Form("Run%05d", run));
      directory->cd();
      TTree energies("events", "Energy of each matched event");
      double bulk = 0, totalElectron = 0, totalMuon = 0;
      energies.Branch("trigger", &trigger);
      energies.Branch("bulkPed10MeV", &bulk);
      energies.Branch("sfElectronMeV", &sfilElectron);
      energies.Branch("sfMuonMeV", &sfilMuon);
      energies.Branch("totalElectronMeV", &totalElectron);
      energies.Branch("totalMuonMeV", &totalMuon);
      std::vector<double> bulkEnergies, electronEnergies, muonEnergies;

      for (Long64_t entry = 0; entry < events->GetEntries(); ++entry) {
        events->GetEntry(entry);
        double sum = 0;
        for (int ch = 0; ch < 30; ++ch) {
          require(std::abs(adc[ch] - (raw[ch] - 31 * pedestal[ch])) < 1e-9,
                  "Prepared ADC fails pedestal check");
          sum += adc[ch] * weights[ch];
        }
        bulk = sum * scale;
        totalElectron = bulk + sfilElectron;
        totalMuon = bulk + sfilMuon;
        require(std::isfinite(totalElectron) && std::isfinite(totalMuon),
                "Nonfinite energy");
        bulkEnergies.push_back(bulk);
        electronEnergies.push_back(totalElectron);
        muonEnergies.push_back(totalMuon);
        energies.Fill();
      }
      energies.Write();
      events->ResetBranchAddresses();

      const std::vector<double> *spectra[] = {&bulkEnergies, &electronEnergies,
                                              &muonEnergies};
      for (int i = 0; i < 3; ++i) {
        std::string label = methods[i] + "_Run" + std::to_string(run);
        auto hist =
            histogram("hEnergy_" + label, *spectra[i], 800, -500, 10000);
        auto fit = useCrystalBall ? crystalBall(*hist, "fCrystalBall_" + label)
                                  : gaussian(*hist, "fGaussian_" + label, true);
        if (useCrystalBall && !fit.valid)
          std::cerr << "Crystal Ball fit failed for " << label << " (status "
                    << fit.status << ")\n";
        rows.push_back(combinedInput::fitSummary(run, beamGeV[scan], methods[i],
                                                 *hist, fit));
        output.cd();
        hist->Write();
        if (fit.function)
          fit.function->Write();
      }
    }
    output.cd();
    if (useCrystalBall)
      TNamed("EnergyFitModel", fitModel).Write();
    combinedInput::writeFits(out / "CombinedFits.tsv", rows);
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(1);
  }
}
