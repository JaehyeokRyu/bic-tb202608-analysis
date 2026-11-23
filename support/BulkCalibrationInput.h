#pragma once
#include "ReadWaveform.h"
#include "native/BulkMappingValidation.h"
#include "native/CherenkovSelection.h"

// The archived headers have the same function name. Keep each map in its own
// namespace.
#pragma push_macro("CALO_MAP_260826_H")
#undef CALO_MAP_260826_H
namespace electronMap {
#include "../maps/caloMap_260826.h"
}
#pragma pop_macro("CALO_MAP_260826_H")

#pragma push_macro("CALO_MAP_260827_H")
#undef CALO_MAP_260827_H
namespace muonMap {
#include "../maps/caloMap_260827_SFIL.h"
}
#pragma pop_macro("CALO_MAP_260827_H")

namespace bulkInput {
using namespace bic;

std::vector<bulkmap::Channel> CalibrationMap(bool electron) {
  std::vector<bulkmap::Channel> channels;
  const auto raw =
      electron ? electronMap::GetCaloChMap() : muonMap::GetCaloChMap();
  require(bulkmap::Validate(raw, electron ? "260826" : "260827_SFIL", channels,
                            std::cerr),
          "Invalid Bulk calibration map");
  if (!electron)
    std::sort(channels.begin(), channels.end(),
              [](const auto &a, const auto &b) {
                return std::tie(a.key.xSide, a.key.zIndex) <
                       std::tie(b.key.xSide, b.key.zIndex);
              });
  return channels;
}

std::map<UInt_t, Long64_t> TriggerIndex(TTree &tree) {
  auto *branch = tree.GetBranch("trig_number");
  require(branch, std::string("Missing trigger branch in ") + tree.GetName());
  UInt_t trigger = 0;
  branch->SetAddress(&trigger);
  std::map<UInt_t, Long64_t> index;
  for (Long64_t entry = 0; entry < tree.GetEntries(); ++entry) {
    branch->GetEntry(entry);
    require(index.emplace(trigger, entry).second,
            std::string("Duplicate trigger in ") + tree.GetName() + ": " +
                std::to_string(trigger));
  }
  branch->ResetAddress();
  return index;
}

std::vector<UInt_t> ElectronTriggers(TFile &run) {
  auto *ck1 = get<TTree>(run, "FADC_2_0");
  auto *ck2 = get<TTree>(run, "FADC_2_1");
  auto second = TriggerIndex(*ck2);
  Waveform<UShort_t> firstWave(ck1), secondWave(ck2);
  UInt_t trigger = 0;
  TBranch *triggerBranch = nullptr;
  require(ck1->SetBranchAddress("trig_number", &trigger, &triggerBranch) >= 0,
          "Missing FADC_2_0 trigger branch");
  std::vector<UInt_t> selected;
  for (Long64_t entry = 0; entry < ck1->GetEntries(); ++entry) {
    triggerBranch->GetEntry(entry);
    auto match = second.find(trigger);
    if (match == second.end() || !firstWave.Read(entry, 20) ||
        !secondWave.Read(match->second, 20))
      continue;
    double peak1 = cherenkov::Peak(firstWave.length, firstWave.samples);
    double peak2 = cherenkov::Peak(secondWave.length, secondWave.samples);
    if (cherenkov::PassCherenkov(peak1, peak2, 60, 40))
      selected.push_back(trigger);
  }
  ck1->ResetBranchAddresses();
  ck2->ResetBranchAddresses();
  return selected;
}

std::vector<Long64_t> BICEntries(TTree &tree, bool electron,
                                 const std::vector<UInt_t> &selected) {
  std::vector<Long64_t> entries;
  if (electron) {
    auto index = TriggerIndex(tree);
    for (UInt_t trigger : selected) {
      auto match = index.find(trigger);
      if (match != index.end())
        entries.push_back(match->second);
    }
  } else {
    entries.resize(tree.GetEntries());
    std::iota(entries.begin(), entries.end(), 0LL);
  }
  return entries;
}
} // namespace bulkInput
