#include "../../IntegrateADC.h"

#include "../../maps/caloMap_260827_SFIL.h"
#include "../native/BulkMappingValidation.h"
#include "TBranch.h"
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TTree.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
namespace ped10resolution {
using Key = std::tuple<int, int, int, int>; // detector,z,y,side
struct Channel {
  int detector = 0, z = 0, y = 0, side = 0, mid = 0, cid = 0;
  double cBulk = 0, cE = 0, cMu = 0;
  TTree *tree = nullptr;
  Int_t length = 0;
  Short_t wave[4096]{};
  UInt_t trigger = 0;
  std::map<UInt_t, Long64_t> index;
  Long64_t duplicate = 0, missing = 0, invalid = 0;
};
struct CK {
  TTree *tree = nullptr;
  Int_t length = 0;
  UShort_t wave[4096]{};
  UInt_t trigger = 0;
  std::map<UInt_t, Long64_t> index;
  Long64_t duplicate = 0;
};
template <class T> bool Read(T &c, Long64_t entry) {
  if (!c.tree || entry < 0 || entry >= c.tree->GetEntries())
    return false;
  c.tree->GetBranch("trig_number")->GetEntry(entry);
  c.tree->GetBranch("wave_length")->GetEntry(entry);
  if (c.length < 0 || c.length > 4096)
    return false;
  c.tree->GetBranch("wave_data")->GetEntry(entry);
  return true;
}
template <class T> void Bind(T &c, TTree *t) {
  if (!t || !t->GetBranch("trig_number") || !t->GetBranch("wave_length") ||
      !t->GetBranch("wave_data"))
    throw std::runtime_error("Missingtree/branches");
  c.tree = t;
  t->SetBranchAddress("trig_number", &c.trigger);
  t->SetBranchAddress("wave_length", &c.length);
  t->SetBranchAddress("wave_data", c.wave);
}
template <class T> void Index(T &c) {
  for (Long64_t i = 0; i < c.tree->GetEntries(); ++i) {
    const bool valid = Read(c, i);
    const auto trigger = c.trigger;
    const auto length = c.length;
    const auto inserted = c.index.emplace(trigger, i);
    if (!inserted.second) {
      if (!valid)
        throw std::runtime_error("Ambiguous invalid-length duplicate trigger");
      std::vector<int> wave;
      for (int j = 0; j < length; ++j)
        wave.push_back(c.wave[j]);
      if (!Read(c, inserted.first->second) || c.length != length ||
          c.trigger != trigger)
        throw std::runtime_error("Conflictingduplicateheader");
      for (int j = 0; j < length; ++j)
        if (c.wave[j] != wave[j])
          throw std::runtime_error("Conflictingduplicatewaveform");
      ++c.duplicate;
    }
  }
}
std::map<Key, double> Constants(const char *path) {
  std::ifstream input(path);
  if (!input)
    throw std::runtime_error("Cannotopenconstants");
  std::map<Key, double> out;
  std::string line;
  while (std::getline(input, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream row(line);
    int d, z, y, s;
    double c;
    if (!(row >> d >> z >> y >> s >> c) ||
        !out.emplace(Key{d, z, y, s}, c).second)
      throw std::runtime_error("Badconstants");
  }
  return out;
}
double Peak30(const CK &c) {
  if (c.length < 30 || c.length > 4096)
    return std::numeric_limits<double>::quiet_NaN();
  double p = 0;
  for (int i = 0; i < 30; ++i)
    p += c.wave[i];
  p /= 30;
  double maximum = 0;
  for (int i = 0; i < c.length; ++i)
    maximum = std::max(maximum, p - c.wave[i]);
  return maximum;
}
void Run(const char *data, const char *outdir, const char *bulkPath,
         const char *ePath, const char *muPath, bool combined,
         const std::vector<double> &cuts) {
  auto map = GetCaloChMap();
  std::vector<bulkmap::Channel> checked;
  if (!bulkmap::Validate(map, "260827_SFIL", checked, std::cout))
    throw std::runtime_error("Mapvalidation");
  const auto bulk = Constants(bulkPath), e = Constants(ePath),
             mu = Constants(muPath);
  std::vector<Channel> prototype;
  prototype.reserve(50);
  std::set<std::pair<int, int>> hardware;
  std::ofstream mapping(std::string(outdir) + "/channel_mapping.tsv");
  mapping << "detectorType\tzIndex\tyIndex\txSide\tMID\tCID\tbulkConstant\telec"
             "tronSFILConstant\tmuonSFILConstant\n"
          << std::setprecision(17);
  for (const auto &entry : map) {
    const auto &v = entry.second;
    if (v.size() < 5)
      continue;
    const bool isBulk = v[0] == 1 && v[3] < 5;
    const bool isSF = v[0] == 0 && (v[3] == 3 || v[3] == 4);
    if (!(isSF || (combined && isBulk)))
      continue;
    Channel c;
    c.detector = v[0];
    c.z = v[3];
    c.y = v[4];
    c.side = v[1];
    c.mid = entry.first.first;
    c.cid = entry.first.second;
    const Key key{c.detector, c.z, c.y, c.side};
    if (!hardware.emplace(c.mid, c.cid).second)
      throw std::runtime_error("Hardwaredoubleuse");
    if (isBulk) {
      c.cBulk = bulk.at(key);
      if (!(c.cBulk > 0))
        throw std::runtime_error("InactiveBulkchannelunexpected");
    } else {
      c.cE = e.at(key);
      c.cMu = mu.at(key);
    }
    prototype.push_back(c);
    mapping << c.detector << '\t' << c.z << '\t' << c.y << '\t' << c.side
            << '\t' << c.mid << '\t' << c.cid << '\t' << c.cBulk << '\t' << c.cE
            << '\t' << c.cMu << '\n';
  }
  if (prototype.size() != (combined ? 50 : 20))
    throw std::runtime_error("Wrongchannelcoverage");
  // Excluded run780 auditedat tree level; never zero-filled or partially used.
  std::ofstream excluded(std::string(outdir) + "/excluded_run780.tsv");
  excluded << "run\tMID\tCID\tentries\treason\n";
  {
    TFile f((std::string(data) + "/Run00780.root").c_str(), "READ");
    if (f.IsZombie())
      throw std::runtime_error("Missingexcludedruninput");
    int empty = 0;
    for (const auto &c : prototype) {
      auto *t = dynamic_cast<TTree *>(f.Get(Form("BIC_%d_%d", c.mid, c.cid)));
      const Long64_t n = t ? t->GetEntries() : -1;
      if (n <= 0)
        ++empty;
      excluded << 780 << '\t' << c.mid << '\t' << c.cid << '\t' << n
               << "\twhole_run_excluded_empty_required_readout\n";
    }
    if (empty != (combined ? 40 : 10))
      throw std::runtime_error(
          "Excludedrun780coveragechanged; reviewdefinition");
  }
  std::ofstream counts(std::string(outdir) + "/run_counts.tsv"),
      channels(std::string(outdir) + "/channel_event_audit.tsv"),
      duplicates(std::string(outdir) + "/duplicate_audit.tsv");
  counts << "run\tenergyGeV\trole\trunUsable\tck1Rows\tck1Unique\tck2Rows\tck2U"
            "nique\tfiniteCK\tmissingCK2\tCKpass\tmissingChannelEvents\tinvalid"
            "WaveformEvents\tincompleteAnyEvents\tcompleteEvents\tenergyNonFini"
            "teEvents\n";
  channels << "run\tMID\tCID\ttreeRows\tuniqueTriggers\tmissingMatchAmongCKpass"
              "\tinvalidWaveformAmongCKpass\n";
  duplicates << "run\ttree\trows\tuniqueTriggers\tidenticalWaveformDuplicatesRe"
                "tainedFirst\n";
  TFile output((std::string(outdir) + "/EnergyResponses.root").c_str(),
               "RECREATE");
  if (output.IsZombie())
    throw std::runtime_error("Cannot write EnergyResponses.root");
  TNamed("MappingHeader", "caloMap_260827_SFIL.h ONLY; fresh translationunit")
      .Write();
  TNamed("SFILIntegration", "20..50;31*p10").Write();
  TNamed("Scope", combined ? "30Bulk+20SFIL" : "20SFILonly").Write();
  TNamed("ZeroPeakPolicy", "No event energyzero veto; signed channel integrals")
      .Write();
  TParameter<double>("BulkGlobalScale", combined ? .481640136368236 : 0.)
      .Write();
  const int runs[] = {778, 779, 781, 782, 786, 815};
  const double energies[] = {.5, 1, 2, 3, 4, 3};
  for (int ir = 0; ir < 6; ++ir) {
    const int run = runs[ir];
    TFile input((std::string(data) + Form("/Run%05d.root", run)).c_str(),
                "READ");
    if (input.IsZombie())
      throw std::runtime_error("Inputmissing");
    CK ck1, ck2;
    Bind(ck1, dynamic_cast<TTree *>(input.Get("FADC_2_0")));
    Bind(ck2, dynamic_cast<TTree *>(input.Get("FADC_2_1")));
    Index(ck1);
    Index(ck2);
    auto active = prototype;
    for (auto &c : active) {
      Bind(c,
           dynamic_cast<TTree *>(input.Get(Form("BIC_%d_%d", c.mid, c.cid))));
      if (c.tree->GetEntries() == 0)
        throw std::runtime_error("Requiredtreeempty");
      Index(c);
    }
    duplicates << run << "\tFADC_2_0\t" << ck1.tree->GetEntries() << '\t'
               << ck1.index.size() << '\t' << ck1.duplicate << '\n';
    duplicates << run << "\tFADC_2_1\t" << ck2.tree->GetEntries() << '\t'
               << ck2.index.size() << '\t' << ck2.duplicate << '\n';
    for (const auto &c : active)
      duplicates << run << '\t' << c.tree->GetName() << '\t'
                 << c.tree->GetEntries() << '\t' << c.index.size() << '\t'
                 << c.duplicate << '\n';
    output.cd();
    auto *dir = output.mkdir(Form("Run%05d", run));
    dir->cd();
    TTree events("events",
                 "Identical complete selected cohort for all energy cases");
    UInt_t trigger = 0;
    double peak1 = 0, peak2 = 0, bulkMeV = 0, sfElectronMeV = 0, sfMuonMeV = 0,
           totalElectronMeV = 0, totalMuonMeV = 0;
    events.Branch("trigger", &trigger);
    events.Branch("peak1", &peak1);
    events.Branch("peak2", &peak2);
    events.Branch("bulkMeV", &bulkMeV);
    events.Branch("sfElectronMeV", &sfElectronMeV);
    events.Branch("sfMuonMeV", &sfMuonMeV);
    events.Branch("totalElectronMeV", &totalElectronMeV);
    events.Branch("totalMuonMeV", &totalMuonMeV);
    const std::vector<std::string> names =
        combined ? std::vector<std::string>{"bulkOnly", "bulkPlusSFIL_e",
                                            "bulkPlusSFIL_mu"}
                 : std::vector<std::string>{"sfil_e", "sfil_mu"};
    std::vector<std::unique_ptr<TH1D>> spectra;
    for (const auto &name : names) {
      spectra.emplace_back(
          new TH1D(("hEnergy_" + name).c_str(),
                   (name + ";Reconstructed energy (MeV);Events").c_str(), 800,
                   -500, 10000));
      spectra.back()->SetDirectory(nullptr);
    }
    Long64_t finite = 0, missingCK = 0, pass = 0, missingEvents = 0,
             invalidEvents = 0, incomplete = 0, complete = 0, badEnergy = 0;
    for (const auto &anchor : ck1.index) {
      if (!Read(ck1, anchor.second))
        continue;
      trigger = anchor.first;
      const auto other = ck2.index.find(trigger);
      if (other == ck2.index.end()) {
        ++missingCK;
        continue;
      }
      if (!Read(ck2, other->second))
        continue;
      peak1 = Peak30(ck1);
      peak2 = Peak30(ck2);
      if (!std::isfinite(peak1) || !std::isfinite(peak2))
        continue;
      ++finite;
      if (peak1 < cuts[2 * ir] || peak2 < cuts[2 * ir + 1])
        continue;
      ++pass;
      bool missing = false, invalid = false;
      bulkMeV = sfElectronMeV = sfMuonMeV = 0;
      for (auto &c : active) {
        const auto it = c.index.find(trigger);
        if (it == c.index.end()) {
          missing = true;
          ++c.missing;
          continue;
        }
        if (!Read(c, it->second) || c.length < 51 || c.length > 4096) {
          invalid = true;
          ++c.invalid;
          continue;
        }
        const Charge charge = IntegrateADC(c.wave);
        if (c.detector == 1) {
          // Retain the original Bulk sum for the QA cross-check.
          bulkMeV += charge.raw * c.cBulk * .481640136368236;
        } else {
          sfElectronMeV += charge.corrected * c.cE;
          sfMuonMeV += charge.corrected * c.cMu;
        }
      }
      missingEvents += missing;
      invalidEvents += invalid;
      if (missing || invalid) {
        ++incomplete;
        continue;
      }
      totalElectronMeV = bulkMeV + sfElectronMeV;
      totalMuonMeV = bulkMeV + sfMuonMeV;
      if (!std::isfinite(totalElectronMeV) || !std::isfinite(totalMuonMeV) ||
          !std::isfinite(bulkMeV)) {
        ++badEnergy;
        continue;
      }
      ++complete;
      events.Fill();
      if (combined) {
        spectra[0]->Fill(bulkMeV);
        spectra[1]->Fill(totalElectronMeV);
        spectra[2]->Fill(totalMuonMeV);
      } else {
        spectra[0]->Fill(sfElectronMeV);
        spectra[1]->Fill(sfMuonMeV);
      }
    }
    dir->cd();
    events.Write();
    for (auto &h : spectra)
      h->Write();
    TParameter<double>("BeamEnergyGeV", energies[ir]).Write();
    TNamed("Role", run == 815 ? "separate3GeVcheck" : "mainenergy-scanpoint")
        .Write();
    for (const auto &c : active)
      channels << run << '\t' << c.mid << '\t' << c.cid << '\t'
               << c.tree->GetEntries() << '\t' << c.index.size() << '\t'
               << c.missing << '\t' << c.invalid << '\n';
    counts << run << '\t' << energies[ir] << '\t'
           << (run == 815 ? "check" : "main") << "\t1\t"
           << ck1.tree->GetEntries() << '\t' << ck1.index.size() << '\t'
           << ck2.tree->GetEntries() << '\t' << ck2.index.size() << '\t'
           << finite << '\t' << missingCK << '\t' << pass << '\t'
           << missingEvents << '\t' << invalidEvents << '\t' << incomplete
           << '\t' << complete << '\t' << badEnergy << '\n';
    std::cout << "PASS Run" << run << " CKpass=" << pass
              << " complete=" << complete << " missing=" << missingEvents
              << " invalid=" << invalidEvents << std::endl;
  }
  output.Close();
}
} // namespace ped10resolution
