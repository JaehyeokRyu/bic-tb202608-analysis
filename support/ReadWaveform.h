#pragma once
#include "BICCommon.h"

template <class Sample> struct Waveform {
  TBranch *lengthBranch = nullptr;
  TBranch *samplesBranch = nullptr;
  Int_t length = 0;
  Sample samples[4096]{};

  explicit Waveform(TTree *tree) {
    bic::require(
        tree->SetBranchAddress("wave_length", &length, &lengthBranch) >= 0 &&
            tree->SetBranchAddress("wave_data", samples, &samplesBranch) >= 0,
        std::string("Invalid waveform branches in ") + tree->GetName());
  }

  bool Read(Long64_t entry, int minimumLength) {
    return lengthBranch->GetEntry(entry) > 0 && length >= minimumLength &&
           length <= 4096 && samplesBranch->GetEntry(entry) > 0;
  }
};
