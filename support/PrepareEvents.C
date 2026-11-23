#include "../BulkScanRuns.h"
#include "../IntegrateADC.h"
// Raw reader for the current approved analysis. This stage does event selection
// and matching. BulkResolution.C and SumResCalc.C apply the constants and fit the spectra.
#include "BICCommon.h"
#include "native/CherenkovSelection.h"
#include <TMD5.h>
namespace inputs2026 {
using namespace bic;
using Geometry = std::array<int, 5>; // z,y,side,MID,CID
std::vector<Geometry> geometry(const fs::path &path) {
  std::ifstream f(path);
  require(bool(f), "Missing dated map");
  std::string l;
  std::regex pattern(R"(chMap\s*\[\s*\{\s*(\d+)\s*,\s*(\d+)\s*\}\s*\]\s*=\s*\{([^}]+)\})");
  std::map<std::pair<int, int>, std::array<int, 5>> m;
  while (std::getline(f, l)) {
    if (l.find_first_not_of(" \t") == std::string::npos ||
        l.substr(l.find_first_not_of(" \t"), 2) == "//")
      continue;
    std::smatch match;
    if (!std::regex_search(l, match, pattern))
      continue;
    auto v = split(match[3], ',');
    require(v.size() == 5, "Map schema");
    std::array<int, 5> a;
    for (int i = 0; i < 5; ++i)
      a[i] = std::stoi(v[i]);
    m[{std::stoi(match[1]), std::stoi(match[2])}] = a;
  }
  std::vector<Geometry> result;
  for (auto &entry : m) {
    auto &v = entry.second;
    if (v[0] == 1 && v[3] < 5)
      result.push_back({v[3], v[4], v[1], entry.first.first, entry.first.second});
  }
  std::sort(result.begin(), result.end());
  require(result.size() == 30, "Bare Bulk map must contain30 readouts");
  return result;
}
struct Sample {
  double raw = std::numeric_limits<double>::quiet_NaN(),
         ped = std::numeric_limits<double>::quiet_NaN();
};
std::map<UInt_t, Sample> channel(TFile &file, int mid, int cid) {
  auto *t = get<TTree>(file, Form("BIC_%d_%d", mid, cid));
  Int_t n = 0;
  UInt_t trigger = 0;
  Short_t w[4096]{};
  t->SetBranchAddress("wave_length", &n);
  t->SetBranchAddress("trig_number", &trigger);
  t->SetBranchAddress("wave_data", w);
  std::map<UInt_t, Sample> values;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetBranch("wave_length")->GetEntry(i);
    t->GetBranch("trig_number")->GetEntry(i);
    Sample s;
    if (n >= 51 && n <= 4096) {
      t->GetBranch("wave_data")->GetEntry(i);
      const Charge charge = IntegrateADC(w);
      s.raw = charge.raw;
      s.ped = charge.pedestal;
    }
    values.emplace(trigger, s);
  }
  t->ResetBranchAddresses();
  return values;
}
std::vector<std::pair<UInt_t, double>> ck(TFile &file, int side) {
  auto *t = get<TTree>(file, Form("FADC_2_%d", side));
  Int_t n = 0;
  UInt_t trigger = 0;
  UShort_t w[4096]{};
  t->SetBranchAddress("wave_length", &n);
  t->SetBranchAddress("trig_number", &trigger);
  t->SetBranchAddress("wave_data", w);
  std::vector<std::pair<UInt_t, double>> v;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetBranch("wave_length")->GetEntry(i);
    t->GetBranch("trig_number")->GetEntry(i);
    double peak = std::numeric_limits<double>::quiet_NaN();
    if (n >= 0 && n <= 4096) {
      t->GetBranch("wave_data")->GetEntry(i);
      peak = cherenkov::Peak(n, w);
    }
    v.emplace_back(trigger, peak);
  }
  t->ResetBranchAddresses();
  return v;
}
std::map<std::pair<int, int>, double> cuts(const fs::path &ref) {
  std::map<std::pair<int, int>, double> v;
  for (auto &r : table(ref / "CherenkovCuts.tsv"))
    if (r["variable"] == "peak")
      v[{std::stoi(r["run"]), std::stoi(r["channel"])}] = std::stod(r["cut_mu_minus_nsigma"]);
  return v;
}
void bareBulk(const fs::path &data, const fs::path &out, const fs::path &package,
              const std::map<std::pair<int, int>, double> &cut) {
  // Keep the two uniform-weight reference runs before the scan runs.
  std::vector<int> runs = {631, 734};
  for (const auto &point : bulkScanRuns) {
    require(std::find(runs.begin(), runs.end(), point.run) == runs.end(),
            "Repeated Bulk run: " + std::to_string(point.run));
    require(cut.count({point.run, 1}) && cut.count({point.run, 2}),
            "Bulk run needs both peak cuts in CherenkovCuts.tsv: " + std::to_string(point.run));
    runs.push_back(point.run);
  }
  TFile target((out / "BulkEvents.root").c_str(), "RECREATE");
  require(!target.IsZombie(), "Cannot write Bulk events");
  for (int run : runs) {
    bool central = run == 631 || run == 734;
    std::string map = run == 631   ? "caloMap_260826.h"
                      : run == 734 ? "caloMap_260827_SFIL.h"
                                   : "caloMap_260827.h";
    auto geom = geometry(package.parent_path() / "maps" / map);
    TFile input((data / Form("Run%05d.root", run)).c_str(), "READ");
    require(!input.IsZombie(), "Missing raw run");
    std::array<std::map<UInt_t, Sample>, 30> q;
    for (int j = 0; j < 30; ++j)
      q[j] = channel(input, geom[j][3], geom[j][4]);
    auto a = ck(input, 0), b = ck(input, 1);
    std::map<UInt_t, double> second;
    for (auto &v : b)
      second.emplace(v);
    target.cd();
    auto *d = target.mkdir(Form("Run%05d", run));
    d->cd();
    TTree geometryTree("geometry", "z,y,side,MID,CID; dated map");
    int values[5];
    geometryTree.Branch("values", values, "values[5]/I");
    for (auto &g : geom) {
      std::copy(g.begin(), g.end(), values);
      geometryTree.Fill();
    }
    geometryTree.Write();
    TNamed("Mapping", map.c_str()).Write();
    TTree events("events", "Existing first-trigger policy and complete30readout cohort");
    UInt_t trigger = 0;
    double raw[30], ped[30], corr[30];
    events.Branch("trigger", &trigger);
    events.Branch("rawADC", raw, "rawADC[30]/D");
    events.Branch("pedestal10", ped, "pedestal10[30]/D");
    events.Branch("correctedADC", corr, "correctedADC[30]/D");
    Long64_t selected = 0;
    for (auto &anchor : a) {
      trigger = anchor.first;
      auto it = second.find(trigger);
      if (it == second.end())
        continue;
      if (run != 734) {
        double c1 = central ? 60 : cut.at({run, 1}), c2 = central ? 40 : cut.at({run, 2});
        if (!(anchor.second >= c1 && it->second >= c2))
          continue;
      }
      ++selected;
      bool complete = true;
      for (int j = 0; j < 30; ++j) {
        auto v = q[j].find(trigger);
        if (v == q[j].end() || !std::isfinite(v->second.raw) || !std::isfinite(v->second.ped)) {
          complete = false;
          break;
        }
        raw[j] = v->second.raw;
        ped[j] = v->second.ped;
        corr[j] = raw[j] - 31 * ped[j];
      }
      if (complete)
        events.Fill();
    }
    events.Write();
    TParameter<Long64_t>("Selected", selected).Write();
    std::cout << "Bare Run" << run << " selected=" << selected
              << " complete=" << events.GetEntries() << std::endl;
  }
  target.Close();
}
} // namespace inputs2026
void PrepareEvents(const char *dataDirectory, const char *outputDirectory = "results/Events",
                   const char *sfilCalibration = "results/SFIL",
                   const char *referenceDirectory = "reference") {
  using namespace bic;
  try {
    gROOT->SetBatch(true);
    fs::path data = fs::absolute(dataDirectory), out = fs::absolute(outputDirectory),
             sf = fs::absolute(sfilCalibration), ref = fs::absolute(referenceDirectory),
             package = fs::absolute(fs::path(__FILE__)).parent_path();
    fs::create_directories(out);
    auto cuts = inputs2026::cuts(ref);
    {
      TFile calibration((sf / "Calibration.root").c_str(), "READ");
      require(std::string(get<TNamed>(calibration, "SFILIntegration")->GetTitle()) ==
                  "20..50;31*p10",
              "SFIL constants must be produced by the20..50 calibration");
    }
    inputs2026::bareBulk(data, out, package, cuts);
    require(gROOT->LoadMacro((package / "engines/CombinedExtract.C").c_str()) == 0,
            "Load combined extractor");
    std::string vector = "std::vector<double>{";
    for (int run : {778, 779, 781, 782, 786, 815})
      for (int channel : {1, 2})
        vector += number(cuts.at({run, channel})) + ",";
    vector += "}";
    std::string command = "ped10resolution::Run(" + cppquote(data.string()) + "," +
                          cppquote(out.string()) + "," +
                          cppquote((ref / "ControlBulk.dat").string()) + "," +
                          cppquote((sf / "SFILElectron.dat").string()) + "," +
                          cppquote((sf / "SFILMuon.dat").string()) + ",true," + vector + ")";
    Int_t error = 0;
    gROOT->ProcessLine(command.c_str(), &error);
    require(error == 0, "Combined extraction failed");
    require(gROOT->LoadMacro((package / "engines/MatchedExtract.C").c_str()) == 0,
            "Load matched extractor");
    command =
        "matchedBulkPed10::Run(" + cppquote(out.string()) + "," + cppquote(data.string()) + ")";
    gROOT->ProcessLine(command.c_str(), &error);
    require(error == 0, "Matched extraction failed");
    TFile cache((out / "BulkPedestal10_MatchedADC.root").c_str(), "UPDATE");
    for (std::string name : {"SFILElectron.dat", "SFILMuon.dat"}) {
      std::unique_ptr<TMD5> hash(TMD5::FileChecksum((sf / name).c_str()));
      require(bool(hash), "Constant checksum");
      TNamed((name + "_MD5").c_str(), hash->AsString()).Write();
    }
    TNamed("SFILIntegration", "20..50;31*p10").Write();
    cache.Close();
    std::cout << "PASS raw event caches; no new selection" << std::endl;
  } catch (const std::exception &e) {
    std::cerr << "Input ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
