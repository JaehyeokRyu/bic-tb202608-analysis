#pragma once
#include "BICFit.h"

namespace bulkScanInput {
using namespace bic;
struct Events {
  std::vector<std::array<double, 30>> q;
  std::array<std::array<int, 5>, 30> geometry;
  Long64_t selected = 0;
};
Events readEvents(TFile &f, int run) {
  Events a;
  auto *d = get<TDirectory>(f, Form("Run%05d", run));
  a.selected = get<TParameter<Long64_t>>(*d, "Selected")->GetVal();
  auto *g = get<TTree>(*d, "geometry");
  int v[5];
  g->SetBranchAddress("values", v);
  require(g->GetEntries() == 30, "30 channels required");
  for (int j = 0; j < 30; ++j) {
    g->GetEntry(j);
    std::copy(v, v + 5, a.geometry[j].begin());
  }
  g->ResetBranchAddresses();
  auto *t = get<TTree>(*d, "events");
  double q[30];
  t->SetBranchAddress("correctedADC", q);
  a.q.reserve(t->GetEntries());
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    std::array<double, 30> r;
    std::copy(q, q + 30, r.begin());
    a.q.push_back(r);
  }
  t->ResetBranchAddresses();
  return a;
}

struct UniformReferences {
  double electron;
  double muon;
};

UniformReferences uniformReferences(TFile &input, TFile &target, TFile &mmc,
                                    double mcMean) {
  auto ecentral = readEvents(input, 631), mcentral = readEvents(input, 734);
  std::vector<double> es, ms;
  for (auto &q : ecentral.q)
    es.push_back(sum30(q.data()));
  for (auto &q : mcentral.q)
    ms.push_back(sum30(q.data()));
  auto he = histogram("hElectronCentralRawTotal", es, 20000, -30000, 1970000),
       hm = histogram("hMuonCentralRawTotal", ms, 20000, -30000, 1970000);
  double ke = mcMean / he->GetMean();
  auto *mt = get<TTree>(mmc, "Ttree");
  auto *ids = mt->GetLeaf("moduleN_E");
  auto *edep = mt->GetLeaf("edep1");
  require(ids && edep, "Muon MC schema");
  std::vector<double> mcs;
  for (Long64_t i = 0; i < mt->GetEntries(); ++i) {
    mt->GetEntry(i);
    double sum = 0;
    int count = 0;
    std::array<int, 18> occurrences{};
    require(ids->GetNdata() == edep->GetNdata(),
            "Muon MC module/Edep array size");
    for (int j = 0; j < ids->GetNdata(); ++j) {
      int id = ids->GetValue(j);
      if (id >= 26 && id <= 43) {
        sum += edep->GetValue(j);
        ++count;
        ++occurrences[id - 26];
      }
    }
    require(count == 18, "Muon MC Bulk coverage");
    require(std::all_of(occurrences.begin(), occurrences.end(),
                        [](int n) { return n == 1; }),
            "Muon MC must contain exactly one of each M26..43");
    mcs.push_back(sum);
  }
  auto hmc = histogram("hMuonSimulationBulkTotalEdep", mcs, 15000, 0, 1500);
  auto simfit = hmc->Fit("landau", "QS0");
  auto *sf = hmc->GetFunction("landau");
  require(int(simfit) == 0 && simfit->IsValid() && sf &&
              sf->GetParameter(1) > 0,
          "Invalid uniform muon MC fit");
  auto datafit = bicfit::FitDataMPV(*hm, "fMuonDataTotalLandau");
  require(datafit.valid, "Invalid uniform muon data fit");
  double km = sf->GetParameter(1) / datafit.value;
  target.cd();
  he->Write();
  hm->Write();
  hmc->Write();
  datafit.function->Write();
  return {ke, km};
}
} // namespace bulkScanInput
