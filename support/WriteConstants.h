#pragma once
#include "BICCommon.h"

inline void WriteConstants(const bic::fs::path &path,
                           const std::vector<bic::Row> &rows,
                           const std::string &particle) {
  std::map<bic::Key, std::string> ordered;
  for (const auto &row : rows) {
    if (row.at("particle") != particle)
      continue;
    bic::Key key{std::stoi(row.at("detectorType")), std::stoi(row.at("zIndex")),
                 std::stoi(row.at("yIndex")), std::stoi(row.at("xSide"))};
    bic::require(ordered.emplace(key, row.at("constant")).second,
                 "Duplicate channel constant");
  }
  std::ofstream out(path);
  bic::require(bool(out), "Cannot write " + path.string());
  out << "# detector z y side C(MeV/ADC)\n";
  for (const auto &[key, value] : ordered) {
    const auto [detector, z, y, side] = key;
    out << detector << ' ' << z << ' ' << y << ' ' << side << ' ' << value
        << '\n';
  }
  bic::require(bool(out), "Failed writing " + path.string());
}
