// Determine beam-center alignment offsets after the three-point calibration.
// The alignment correction is defined so that the selected beam-run mean is
// reconstructed at x=y=0 for each DWC.

#include "DWCConstants.h"
#include "DWCRaw.h"
#include "DWC_FADC_BeamProfile.h"

#include <TString.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>

void DWC_FADC_Alignment(
    int beamRun,
    int energy = 0,
    int type = 0,  // 0: muon, 1: electron, 2: mixed
    const char* constantsFile =
        "results_dwc_calibration/DWC_calibration_constants.txt",
    const char* inputDirectory = "data_dwc",
    int nEvents = -1,
    double thresholdFraction = 0.20)
{
  if (!dwc_fadc::ValidateBeamProfile(energy, type)) return;

  DWCConstants constants;
  if (!LoadDWCConstants(constantsFile, constants)) {
    std::cerr << "Alignment requires the base calibration constants file."
              << std::endl;
    return;
  }

  double sumX[2] = {0.0, 0.0};
  double sumY[2] = {0.0, 0.0};
  Long64_t countX[2] = {0, 0};
  Long64_t countY[2] = {0, 0};

  std::ifstream input[2];
  for (int dwc = 0; dwc < 2; ++dwc) {
    const TString path = Form("%s/Run_%05d_FADC_%d.dat", inputDirectory,
                              beamRun, dwc + 3);
    input[dwc].open(path.Data(), std::ios::binary);
    if (!input[dwc].is_open()) {
      std::cerr << "Cannot open " << path << std::endl;
      return;
    }
  }

  Long64_t processed = 0;
  while (nEvents < 0 || processed < nEvents) {
    dwc::DWCEvent event[2];
    if (!dwc::ReadEvent(input[0], event[0], thresholdFraction) ||
        !dwc::ReadEvent(input[1], event[1], thresholdFraction)) {
      break;
    }

    for (int dwc = 0; dwc < 2; ++dwc) {
      const bool validX = std::isfinite(event[dwc].time[0]) &&
                          std::isfinite(event[dwc].time[1]);
      const bool validY = std::isfinite(event[dwc].time[2]) &&
                          std::isfinite(event[dwc].time[3]);
      const DWCAxisCalibration& xCalib = dwc == 0 ? constants.dwc1x
                                                   : constants.dwc2x;
      const DWCAxisCalibration& yCalib = dwc == 0 ? constants.dwc1y
                                                   : constants.dwc2y;
      if (validX) {
        const double deltaX = event[dwc].time[1] - event[dwc].time[0];
        sumX[dwc] += xCalib.slope * deltaX + xCalib.offset;
        ++countX[dwc];
      }
      if (validY) {
        const double deltaY = event[dwc].time[2] - event[dwc].time[3];
        sumY[dwc] += yCalib.slope * deltaY + yCalib.offset;
        ++countY[dwc];
      }
    }
    ++processed;
  }

  for (int dwc = 0; dwc < 2; ++dwc) {
    if (countX[dwc] == 0 || countY[dwc] == 0) {
      std::cerr << "No valid alignment points for DWC" << dwc + 1 << std::endl;
      return;
    }
  }

  constants.dwc1x.alignment = -sumX[0] / countX[0];
  constants.dwc1y.alignment = -sumY[0] / countY[0];
  constants.dwc2x.alignment = -sumX[1] / countX[1];
  constants.dwc2y.alignment = -sumY[1] / countY[1];

  const TString outputConstantsFile =
      dwc_fadc::AddBeamProfileToFileName(constantsFile, energy, type);
  const TString constantsDirectory = gSystem->DirName(outputConstantsFile);
  if (!constantsDirectory.IsNull()) {
    gSystem->mkdir(constantsDirectory, true);
  }
  std::ofstream output(outputConstantsFile.Data());
  if (!output.is_open()) {
    std::cerr << "Cannot write " << outputConstantsFile << std::endl;
    return;
  }
  output << "# position_mm = slope * delta_t_ns + offset + alignment\n";
  output << "DWC1_X_SLOPE " << constants.dwc1x.slope << "\n";
  output << "DWC1_X_OFFSET " << constants.dwc1x.offset << "\n";
  output << "DWC1_X_ALIGNMENT " << constants.dwc1x.alignment << "\n";
  output << "DWC1_Y_SLOPE " << constants.dwc1y.slope << "\n";
  output << "DWC1_Y_OFFSET " << constants.dwc1y.offset << "\n";
  output << "DWC1_Y_ALIGNMENT " << constants.dwc1y.alignment << "\n";
  output << "DWC2_X_SLOPE " << constants.dwc2x.slope << "\n";
  output << "DWC2_X_OFFSET " << constants.dwc2x.offset << "\n";
  output << "DWC2_X_ALIGNMENT " << constants.dwc2x.alignment << "\n";
  output << "DWC2_Y_SLOPE " << constants.dwc2y.slope << "\n";
  output << "DWC2_Y_OFFSET " << constants.dwc2y.offset << "\n";
  output << "DWC2_Y_ALIGNMENT " << constants.dwc2y.alignment << "\n";
  output << "# alignment_run " << beamRun << "\n";

  std::cout << "Processed " << processed << " events\n"
            << "DWC1 alignment: x=" << constants.dwc1x.alignment
            << " mm, y=" << constants.dwc1y.alignment << " mm\n"
            << "DWC2 alignment: x=" << constants.dwc2x.alignment
            << " mm, y=" << constants.dwc2y.alignment << " mm\n"
            << "Wrote " << outputConstantsFile << std::endl;
}
