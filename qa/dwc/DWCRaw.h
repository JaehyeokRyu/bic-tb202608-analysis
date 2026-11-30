#pragma once

#include "DWCTiming.h"

#include <fstream>
#include <iostream>
#include <vector>

namespace dwc {

constexpr int kChannels = 4;
constexpr int kHeaderBytes = 32;
constexpr unsigned int kRecordBytes = 2048;

struct DWCEvent {
  double time[kChannels]{};
};

inline bool ReadEvent(std::ifstream& input, DWCEvent& event, double thresholdFraction)
{
  std::vector<unsigned char> record(kChannels * kRecordBytes);
  input.read(reinterpret_cast<char*>(record.data()), record.size());
  if (input.gcount() != static_cast<std::streamsize>(record.size())) {
    return false;
  }

  std::vector<unsigned char> channel(kRecordBytes);
  for (int ch = 0; ch < kChannels; ++ch) {
    for (unsigned int byte = 0; byte < kRecordBytes; ++byte) {
      channel[byte] = record[ch + kChannels * byte];
    }

    const unsigned int dataLength =
        static_cast<unsigned int>(channel[0]) |
        (static_cast<unsigned int>(channel[1]) << 8) |
        (static_cast<unsigned int>(channel[2]) << 16) |
        (static_cast<unsigned int>(channel[3]) << 24);
    // Match NKFADC_QA.C: keep reading the fixed-size record even when this
    // optional header word is zero or malformed.  The raw reader only uses
    // the record size and the ADC payload below.
    if (dataLength != 0 && dataLength != kRecordBytes) {
      std::cerr << "Warning: unexpected FADC data length in channel " << ch
                << ": " << dataLength << std::endl;
    }

    const int nSamples = (static_cast<int>(kRecordBytes) - kHeaderBytes) / 2;
    std::vector<short> waveform(nSamples);
    for (int sample = 0; sample < nSamples; ++sample) {
      const int byte = kHeaderBytes + 2 * sample;
      const int adc = static_cast<int>(channel[byte]) |
                      ((static_cast<int>(channel[byte + 1]) & 0x0f) << 8);
      waveform[sample] = static_cast<short>(adc);
    }
    event.time[ch] = FindLeadingEdgeTime(waveform, waveform.size(), thresholdFraction);
  }
  return true;
}

} // namespace dwc
