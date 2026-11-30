#ifndef DWC_CONSTANTS_H
#define DWC_CONSTANTS_H

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>

struct DWCAxisCalibration {
  double slope;
  double offset;
  double alignment;
};

struct DWCConstants {
  DWCAxisCalibration dwc1x{1.0, 0.0, 0.0};
  DWCAxisCalibration dwc1y{1.0, 0.0, 0.0};
  DWCAxisCalibration dwc2x{1.0, 0.0, 0.0};
  DWCAxisCalibration dwc2y{1.0, 0.0, 0.0};
};

// Convention used everywhere in these macros:
// position_mm = slope_mm_per_ns * delta_t_ns + offset_mm + alignment_mm
inline bool LoadDWCConstants(const char* fileName, DWCConstants& c,
                             bool requireComplete = false) {
  c = DWCConstants();  // safe defaults: slope=1, offset=0
  if (!fileName || !fileName[0]) return false;

  std::ifstream in(fileName);
  if (!in.is_open()) {
    std::cout << "DWC constants file not found: " << fileName << std::endl;
    return false;
  }

  const std::map<std::string, double *> fields = {
      {"DWC1_X_SLOPE", &c.dwc1x.slope}, {"DWC1_X_OFFSET", &c.dwc1x.offset},
      {"DWC1_X_ALIGNMENT", &c.dwc1x.alignment},
      {"DWC1_Y_SLOPE", &c.dwc1y.slope}, {"DWC1_Y_OFFSET", &c.dwc1y.offset},
      {"DWC1_Y_ALIGNMENT", &c.dwc1y.alignment},
      {"DWC2_X_SLOPE", &c.dwc2x.slope}, {"DWC2_X_OFFSET", &c.dwc2x.offset},
      {"DWC2_X_ALIGNMENT", &c.dwc2x.alignment},
      {"DWC2_Y_SLOPE", &c.dwc2y.slope}, {"DWC2_Y_OFFSET", &c.dwc2y.offset},
      {"DWC2_Y_ALIGNMENT", &c.dwc2y.alignment}};
  std::set<std::string> found;
  std::string line, key;
  double value = 0.0;
  while (std::getline(in, line)) {
    const std::size_t comment = line.find('#');
    if (comment != std::string::npos) line.erase(comment);
    std::istringstream iss(line);
    if (!(iss >> key >> value)) continue;
    const auto field = fields.find(key);
    if (field == fields.end()) continue;
    if (requireComplete && (!std::isfinite(value) || !found.insert(key).second))
      return false;
    *field->second = value;
  }
  if (requireComplete && found.size() != fields.size()) return false;
  std::cout << "Loaded DWC constants from " << fileName << std::endl;
  return true;
}

#endif
