#pragma once

struct BulkScanRun {
  int run;
  double energyGeV;
};

// Bulk-only scan. Add one line per run and beam energy.
constexpr BulkScanRun bulkScanRuns[] = {
    {676, 0.5},
    {674, 1.0},
    {670, 2.0},
    {668, 3.0}, // The current energy scale uses Run668.
    {677, 4.0},
};
