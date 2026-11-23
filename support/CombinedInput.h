#pragma once
#include "../FitEnergy.h"
#include "../maps/caloMap_260827_SFIL.h"
#include <TMD5.h>

namespace combinedInput {
using namespace bic;
std::array<double, 30> bulkWeights(const fs::path &bulk, const fs::path &sf,
                                   const fs::path &cache,
                                   const fs::path &mapping) {
  TFile calibration((sf / "Calibration.root").c_str(), "READ");
  require(
      std::string(get<TNamed>(calibration, "SFILIntegration")->GetTitle()) ==
          "20..50;31*p10",
      "SFIL calibration integration mismatch");
  TFile prepared(cache.c_str(), "READ");
  require(std::string(get<TNamed>(prepared, "SFILIntegration")->GetTitle()) ==
              "20..50;31*p10",
          "Combined cache integration mismatch");
  for (std::string name : {"SFILElectron.dat", "SFILMuon.dat"}) {
    std::unique_ptr<TMD5> hash(TMD5::FileChecksum((sf / name).c_str()));
    require(hash &&
                std::string(get<TNamed>(prepared, name + "_MD5")->GetTitle()) ==
                    hash->AsString(),
            "SFIL constants changed since event preparation");
  }
  auto cb = constants(bulk / "BulkElectron.dat");
  std::array<double, 30> weights{};
  auto saved = table(mapping);
  size_t row = 0, channel = 0;
  for (const auto &[hardware, location] : GetCaloChMap()) {
    const auto [mid, cid] = hardware;
    int detector = location[0], side = location[1], z = location[3],
        y = location[4];
    bool bulk = detector == 1 && z < 5;
    bool sfil = detector == 0 && (z == 3 || z == 4);
    if (!bulk && !sfil)
      continue;
    const auto &prepared = saved.at(row++);
    require(std::stoi(prepared.at("MID")) == mid &&
                std::stoi(prepared.at("CID")) == cid &&
                std::stoi(prepared.at("detectorType")) == detector &&
                std::stoi(prepared.at("zIndex")) == z &&
                std::stoi(prepared.at("yIndex")) == y &&
                std::stoi(prepared.at("xSide")) == side,
            "Prepared channel order differs from map header");
    if (bulk)
      weights.at(channel++) = cb.at({detector, z, y, side});
  }
  require(row == saved.size() && channel == weights.size(),
          "Combined mapping coverage");
  return weights;
}
double electronScale(const fs::path &path) {
  for (const auto &row : table(path))
    if (row.at("name") == "BulkElectron")
      return std::stod(row.at("value"));
  throw std::runtime_error("Missing Bulk electron scale: " + path.string());
}

Row fitSummary(int run, double beamGeV, const std::string &name, TH1D &hist,
               const Fit &f) {
  auto *h = &hist;
  Row r = fitrow(f);
  r["run"] = std::to_string(run);
  r["energyGeV"] = number(beamGeV);
  r["role"] = run == 815 ? "check" : "main";
  r["method"] = name;
  r["events"] = number(h->GetEntries());
  r["inRangeEntries"] = number(h->Integral());
  r["underflow"] = number(h->GetBinContent(0));
  r["overflow"] = number(h->GetBinContent(801));
  r["rawMean"] = number(h->GetMean());
  r["rawRMS"] = number(h->GetRMS());
  r["fitLow"] = r["low"];
  r["fitHigh"] = r["high"];
  r["fitStatus"] = r["status"];
  if (!f.valid)
    for (std::string field : {"mean", "meanError", "sigma", "sigmaError",
                              "resolution", "resolutionError", "chi2NDF"})
      r[field] = "";
  return r;
}

void writeFits(const fs::path &path, const std::vector<Row> &rows) {
  writeTable(path, rows,
             {"run",     "energyGeV",      "role",       "method",
              "events",  "inRangeEntries", "underflow",  "overflow",
              "rawMean", "rawRMS",         "fitStatus",  "fitLow",
              "fitHigh", "valid",          "mean",       "meanError",
              "sigma",   "sigmaError",     "resolution", "resolutionError",
              "chi2NDF"});
}
} // namespace combinedInput
