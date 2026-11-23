#include "../../IntegrateADC.h"

#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TTree.h"
#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace matchedBulkPed10 {
struct Channel {
  int mid = 0, cid = 0;
  double oldConstant = 0;
  TTree *tree = nullptr;
  Int_t length = 0;
  UInt_t trigger = 0;
  Short_t wave[4096]{};
  double sumPed = 0, sumPedSq = 0, maxPed = -1e300;
};
void Run(const char *dir, const char *data) {
  std::string out(dir);
  std::ifstream mapping(out + "/channel_mapping.tsv");
  std::string line;
  std::getline(mapping, line);
  std::vector<Channel> prototype;
  prototype.reserve(30);
  while (std::getline(mapping, line)) {
    std::istringstream row(line);
    int d, z, y, s, mid, cid;
    double c, ce, cm;
    if (!(row >> d >> z >> y >> s >> mid >> cid >> c >> ce >> cm))
      throw std::runtime_error("Badmappingrow");
    if (d == 1) {
      Channel ch;
      ch.mid = mid;
      ch.cid = cid;
      ch.oldConstant = c;
      prototype.push_back(ch);
    }
  }
  if (prototype.size() != 30)
    throw std::runtime_error("Expected30Bulkchannels");
  TFile source((out + "/EnergyResponses.root").c_str(), "READ"),
      target((out + "/BulkPedestal10_MatchedADC.root").c_str(), "RECREATE");
  if (source.IsZombie() || target.IsZombie())
    throw std::runtime_error("Fileopen");
  TNamed("Cohort", "EXACTtriggerIDsfromEnergyResponses.root/events; no new cut "
                   "or event exclusion")
      .Write();
  TNamed("BulkCorrection",
         "rawADC=sum20..50inclusive; pedestal10=mean0..9; "
         "corrected=rawADC-31*pedestal10; signed values retained")
      .Write();
  std::ofstream stats(out + "/matched_bulk_pedestal_summary.tsv");
  stats << "run\tMID\tCID\tcohortEvents\tmeanPedestal10\tRMSPedestal10\tmaximum"
           "Pedestal10\n";
  for (int run : {778, 779, 781, 782, 786, 815}) {
    auto *events =
        dynamic_cast<TTree *>(source.Get(Form("Run%05d/events", run)));
    if (!events)
      throw std::runtime_error("Missingsourceevents");
    auto *inputName = dynamic_cast<TNamed *>(source.Get("InputDataDirectory"));
    // The approved projectinputlocation is fixedin the metadata and
    // parentmanifest.
    TFile input(Form("%s/Run%05d.root", data, run), "READ");
    if (input.IsZombie())
      throw std::runtime_error("Inputmissing");
    auto channels = prototype;
    for (auto &ch : channels) {
      ch.tree =
          dynamic_cast<TTree *>(input.Get(Form("BIC_%d_%d", ch.mid, ch.cid)));
      if (!ch.tree || ch.tree->GetEntries() == 0 ||
          ch.tree->BuildIndex("trig_number") < 0)
        throw std::runtime_error("Missing/invalidchannelindex");
      ch.tree->SetBranchAddress("wave_length", &ch.length);
      ch.tree->SetBranchAddress("trig_number", &ch.trigger);
      ch.tree->SetBranchAddress("wave_data", ch.wave);
    }
    UInt_t trigger = 0;
    double oldBulk = 0, sfE = 0, sfMu = 0;
    events->SetBranchAddress("trigger", &trigger);
    events->SetBranchAddress("bulkMeV", &oldBulk);
    events->SetBranchAddress("sfElectronMeV", &sfE);
    events->SetBranchAddress("sfMuonMeV", &sfMu);
    target.cd();
    auto *dir = target.mkdir(Form("Run%05d", run));
    dir->cd();
    TTree cache("events", "Frozen common cohort, 30BulkrawADC/pedestal10pairs");
    double rawADC[30]{}, pedestal10[30]{}, correctedADC[30]{};
    cache.Branch("trigger", &trigger);
    cache.Branch("rawADC", rawADC, "rawADC[30]/D");
    cache.Branch("pedestal10", pedestal10, "pedestal10[30]/D");
    cache.Branch("correctedADC", correctedADC, "correctedADC[30]/D");
    cache.Branch("originalBulkMeV", &oldBulk);
    cache.Branch("sfElectronMeV", &sfE);
    cache.Branch("sfMuonMeV", &sfMu);
    for (Long64_t i = 0; i < events->GetEntries(); ++i) {
      events->GetEntry(i);
      double reproduced = 0;
      for (int j = 0; j < 30; ++j) {
        auto &ch = channels[j];
        const Long64_t entry = ch.tree->GetEntryNumberWithIndex(trigger);
        if (entry < 0)
          throw std::runtime_error("Frozenacceptedtriggermissing");
        ch.tree->GetBranch("wave_length")->GetEntry(entry);
        ch.tree->GetBranch("trig_number")->GetEntry(entry);
        if (ch.trigger != trigger || ch.length < 51 || ch.length > 4096)
          throw std::runtime_error("Frozenacceptedwaveforminvalid");
        ch.tree->GetBranch("wave_data")->GetEntry(entry);
        auto [q, p, corrected] = IntegrateADC(ch.wave);
        rawADC[j] = q;
        pedestal10[j] = p;
        correctedADC[j] = corrected;
        reproduced += q * ch.oldConstant * .481640136368236;
        ch.sumPed += p;
        ch.sumPedSq += p * p;
        ch.maxPed = std::max(ch.maxPed, p);
      }
      if (std::abs(reproduced - oldBulk) >
          1e-8 * std::max(1., std::abs(oldBulk)))
        throw std::runtime_error("OriginalBulkclosurefailed");
      cache.Fill();
    }
    cache.Write();
    for (const auto &ch : channels) {
      const double n = cache.GetEntries(), mean = ch.sumPed / n;
      stats << run << '\t' << ch.mid << '\t' << ch.cid << '\t'
            << cache.GetEntries() << '\t' << mean << '\t'
            << std::sqrt(std::max(0., ch.sumPedSq / n - mean * mean)) << '\t'
            << ch.maxPed << '\n';
    }
    std::cout << "PASS matchedBulkped10 Run" << run
              << " N=" << cache.GetEntries() << std::endl;
  }
  target.Close();
  source.Close();
}
} // namespace matchedBulkPed10
