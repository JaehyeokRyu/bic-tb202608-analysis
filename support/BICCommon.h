#pragma once
#include <TROOT.h>
#include <TSystem.h>
#include <TEnv.h>
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TKey.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace bic {
namespace fs = std::filesystem;
using Row = std::map<std::string, std::string>;
using Key = std::tuple<int, int, int, int>;
inline void require(bool yes, const std::string &why) {
  if (!yes)
    throw std::runtime_error(why);
}
inline std::vector<std::string> split(const std::string &s, char delim = '\t') {
  std::vector<std::string> v;
  std::istringstream f(s);
  std::string x;
  while (std::getline(f, x, delim))
    v.push_back(x);
  if (!s.empty() && s.back() == delim)
    v.push_back("");
  return v;
}
inline std::string number(double x) {
  std::ostringstream s;
  s << std::setprecision(17) << x;
  return s.str();
}
inline std::vector<Row> table(const fs::path &p) {
  std::ifstream f(p);
  require(bool(f), "Cannot read " + p.string());
  std::string line;
  std::getline(f, line);
  auto h = split(line);
  std::vector<Row> rows;
  while (std::getline(f, line)) {
    if (line.empty())
      continue;
    auto v = split(line);
    require(v.size() == h.size(), "Wrong TSV fields: " + p.string());
    Row r;
    for (size_t i = 0; i < h.size(); ++i)
      r[h[i]] = v[i];
    rows.push_back(r);
  }
  return rows;
}
inline void writeTable(const fs::path &p, const std::vector<Row> &rows,
                       const std::vector<std::string> &fields) {
  require(!rows.empty(), "Empty table " + p.string());
  fs::create_directories(p.parent_path());
  std::ofstream f(p);
  require(bool(f), "Cannot write " + p.string());
  for (size_t i = 0; i < fields.size(); ++i)
    f << (i ? "\t" : "") << fields[i];
  f << '\n';
  for (auto &r : rows) {
    for (size_t i = 0; i < fields.size(); ++i) {
      auto it = r.find(fields[i]);
      f << (i ? "\t" : "") << (it == r.end() ? "" : it->second);
    }
    f << '\n';
  }
}
inline std::map<Key, double> constants(const fs::path &p) {
  std::ifstream f(p);
  require(bool(f), "Missing constants " + p.string());
  std::string l;
  std::map<Key, double> m;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] == '#')
      continue;
    std::istringstream s(l);
    int d, z, y, x;
    double c;
    require(bool(s >> d >> z >> y >> x >> c), "Bad constant");
    require(m.emplace(Key{d, z, y, x}, c).second, "Duplicate constant");
  }
  return m;
}
inline std::string cppquote(const std::string &s) {
  std::string t = "\"";
  for (char c : s) {
    if (c == '\\' || c == '\"')
      t += '\\';
    t += c;
  }
  return t + '"';
}
inline std::string shellquote(const std::string &s) {
  std::string t = "'";
  for (char c : s)
    t += (c == '\'' ? "'\\''" : std::string(1, c));
  return t + "'";
}
inline void runMacro(const fs::path &file, const std::string &arguments) {
  auto executable = fs::path(TROOT::GetBinDir().Data()) / "root";
  std::string call = fs::absolute(file).string() + "(" + arguments + ")";
  require(gSystem->Exec(
              (shellquote(executable.string()) + " -l -b -q " + shellquote(call)).c_str()) == 0,
          "ROOT macro failed: " + file.string());
}
template <class T> T *get(TDirectory &f, const std::string &name) {
  auto p = dynamic_cast<T *>(f.Get(name.c_str()));
  require(p, "Missing ROOT object " + name);
  return p;
}
inline std::unique_ptr<TH1D> histogram(const std::string &name, const std::vector<double> &v,
                                       int bins, double lo, double hi) {
  auto h =
      std::make_unique<TH1D>(name.c_str(), (name + ";Energy (MeV);Events").c_str(), bins, lo, hi);
  h->SetDirectory(nullptr);
  for (double x : v)
    h->Fill(x);
  return h;
}
template <typename Fit> Row fitrow(const Fit &f) {
  return {{"status", std::to_string(f.status)},
          {"valid", f.valid ? "True" : "False"},
          {"low", number(f.low)},
          {"high", number(f.high)},
          {"mean", number(f.mean)},
          {"meanError", number(f.meanError)},
          {"sigma", number(f.sigma)},
          {"sigmaError", number(f.sigmaError)},
          {"resolution", number(f.resolution)},
          {"resolutionError", number(f.resolutionError)},
          {"chi2NDF", number(f.chi2)}};
}
inline void save(TCanvas &c, const fs::path &dir, const std::string &name, TFile *root = nullptr) {
  fs::create_directories(dir);
  c.SaveAs((dir / (name + ".pdf")).c_str());
  c.SaveAs((dir / (name + ".png")).c_str());
  if (root) {
    root->cd();
    c.Write(name.c_str());
  }
}
// NumPy's fixed-width pairwise reduction, preserved for the 30-readout bare
// Bulk sum. This is arithmetic ordering only, not an estimator or selection.
inline double sum30(const double *x) {
  double r[8];
  std::copy(x, x + 8, r);
  int i = 8;
  for (; i < 24; i += 8)
    for (int j = 0; j < 8; ++j)
      r[j] += x[i + j];
  double a = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
  for (; i < 30; ++i)
    a += x[i];
  return a;
}
} // namespace bic
