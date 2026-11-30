#ifndef DWC_FADC_BEAM_PROFILE_H
#define DWC_FADC_BEAM_PROFILE_H

#include <TString.h>

#include <iostream>

namespace dwc_fadc {

// energy = 0 is the 0.5-energy beam setting used by the run log.
// type: 0 = muon, 1 = electron, 2 = mixed.
inline bool ValidateBeamProfile(int energy, int type)
{
  const bool validEnergy = (energy >= 0 && energy <= 8) || energy == 10;
  const bool validType = type >= 0 && type <= 2;
  if (!validEnergy) {
    std::cerr << "Invalid energy " << energy
              << ". Use 0 (for 0.5), 1, 2, 3, 4, 5, 6, 7, 8, or 10."
              << std::endl;
  }
  if (!validType) {
    std::cerr << "Invalid type " << type
              << ". Use 0 (muon), 1 (electron), or 2 (mixed)."
              << std::endl;
  }
  return validEnergy && validType;
}

inline TString EnergyName(int energy)
{
  return energy == 0 ? "0p5" : Form("%d", energy);
}

inline const char* TypeName(int type)
{
  switch (type) {
    case 0: return "muon";
    case 1: return "electron";
    case 2: return "mixed";
    default: return "unknown";
  }
}

inline TString AddBeamProfileToFileName(const char* fileName,
                                        int energy,
                                        int type)
{
  const TString path(fileName);
  const TString suffix =
      Form("_Energy_%s_Type_%s", EnergyName(energy).Data(), TypeName(type));
  const Ssiz_t slash = path.Last('/');
  const Ssiz_t dot = path.Last('.');
  if (dot == kNPOS || (slash != kNPOS && dot < slash)) {
    return path + suffix;
  }
  return path(0, dot) + suffix + path(dot, path.Length() - dot);
}

}  // namespace dwc_fadc

#endif
