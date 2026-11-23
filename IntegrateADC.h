#pragma once

struct Charge {
  double raw;
  double pedestal;
  double corrected;
};

// The caller has checked that the waveform contains sample 50.
inline Charge IntegrateADC(const short *wave) {
  double pedestal = 0;
  for (int sample = 0; sample < 10; ++sample)
    pedestal += wave[sample];
  pedestal /= 10.0;

  double raw = 0;
  for (int sample = 20; sample <= 50; ++sample)
    raw += wave[sample];

  return {raw, pedestal, raw - 31 * pedestal};
}
