#pragma once
#include "BICCommon.h"

namespace bic {
inline const char *bulkMapName(int run) {
  if (run == 631)
    return "caloMap_260826.h";
  if (run == 734)
    return "caloMap_260827_SFIL.h";
  return "caloMap_260827.h";
}

using Geometry = std::array<int, 5>; // z,y,side,MID,CID
inline std::vector<Geometry> readBulkGeometry(const fs::path &path) {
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
} // namespace bic
