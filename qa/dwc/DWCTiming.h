#pragma once

#include <limits>

namespace dwc {

// Keep the float conversion used by the original waveform reader.
inline float SampleTimeNS(float bin) {
  return 200. * (bin / 1000.);
}

template <class Waveform>
double FindLeadingEdgeTime(const Waveform &wave, int length, double fraction) {
  const int peakBegin = 100;
  const int peakEnd = 260;
  const double invalid = std::numeric_limits<double>::quiet_NaN();
  if (length <= peakEnd)
    return invalid;

  double pedestal = 0.0;
  for (int bin = 1; bin <= 80; ++bin)
    pedestal += wave[bin];
  pedestal /= 80;

  int peakBin = peakBegin;
  double peak = pedestal - wave[peakBin];
  for (int bin = peakBegin + 1; bin <= peakEnd; ++bin) {
    const double signal = pedestal - wave[bin];
    if (signal > peak) {
      peak = signal;
      peakBin = bin;
    }
  }
  if (!(peak > 0.0))
    return invalid;

  const double threshold = fraction * peak;
  int crossing = 1;
  while (crossing <= peakBin && pedestal - wave[crossing] < threshold)
    ++crossing;
  if (crossing <= 1 || crossing > peakBin)
    return invalid;

  const double before = pedestal - wave[crossing - 1];
  const double after = pedestal - wave[crossing];
  if (after == before)
    return SampleTimeNS(crossing);
  return SampleTimeNS(crossing - 1 + (threshold - before) / (after - before));
}

} // namespace dwc
