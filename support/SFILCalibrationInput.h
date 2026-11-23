#pragma once
#include "../maps/caloMap_260827_SFIL.h"
#include "ReadWaveform.h"
#include "native/CherenkovSelection.h"

inline std::pair<int, int> SFILChannel(int module, int layer, int side) {
  int z = module == 6 ? 3 : 4;
  const auto map = GetCaloChMap();
  for (const auto &channel : map) {
    const auto &position = channel.second;
    if (position[0] == 0 && position[1] == side && position[3] == z &&
        position[4] == layer - 1)
      return channel.first;
  }
  throw std::runtime_error("Missing SFIL channel in map");
}
