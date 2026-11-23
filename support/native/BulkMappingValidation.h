#ifndef TBCERN2608_TEST_CALIBRATION_BULKMAPPINGVALIDATION_H
#define TBCERN2608_TEST_CALIBRATION_BULKMAPPINGVALIDATION_H

#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace bulkmap {

// Geometry is the only stable identity across the Aug-26 calibration wiring
// and the Aug-27 analysis wiring.
struct GeometryKey {
  int detectorType = 1;
  int zIndex = 0; // display column = zIndex + 1
  int yIndex = 0; // display row    = yIndex + 1
  int xSide = 0;  // 0=-X, 1=+X

  bool operator<(const GeometryKey &other) const {
    return std::tie(detectorType, zIndex, yIndex, xSide) <
           std::tie(other.detectorType, other.zIndex, other.yIndex, other.xSide);
  }
  bool operator==(const GeometryKey &other) const {
    return detectorType == other.detectorType && zIndex == other.zIndex &&
           yIndex == other.yIndex && xSide == other.xSide;
  }
};

struct Channel {
  GeometryKey key;
  int mid = 0;
  int cid = 0;
  int smaFlat = 0;
};

using RawMap = std::map<std::pair<int, int>, std::vector<int>>;

inline std::string KeyText(const GeometryKey &key) {
  return "detectorType=" + std::to_string(key.detectorType) +
         ",zIndex=" + std::to_string(key.zIndex) +
         ",yIndex=" + std::to_string(key.yIndex) +
         ",xSide=" + std::to_string(key.xSide);
}

inline bool CheckSentinel(const std::map<GeometryKey, Channel> &byGeometry,
                          int z, int y, int side, int mid, int cid,
                          const char *version, std::ostream &log) {
  const GeometryKey key{1, z, y, side};
  const auto found = byGeometry.find(key);
  if (found == byGeometry.end() || found->second.mid != mid ||
      found->second.cid != cid) {
    log << "[BulkMapValidation][ERROR] " << version << " sentinel "
        << KeyText(key) << " expected MID/CID " << mid << '/' << cid;
    if (found == byGeometry.end())
      log << ", key is absent\n";
    else
      log << ", got " << found->second.mid << '/' << found->second.cid << '\n';
    return false;
  }
  return true;
}

inline bool Validate(const RawMap &raw, const std::string &expectedVersion,
                     std::vector<Channel> &channels, std::ostream &log) {
  channels.clear();
  std::map<GeometryKey, Channel> byGeometry;
  std::set<std::pair<int, int>> daqKeys;
  bool ok = true;

  for (const auto &entry : raw) {
    if (entry.second.size() < 5) {
      log << "[BulkMapValidation][ERROR] MID/CID " << entry.first.first << '/'
          << entry.first.second << " has fewer than five map fields\n";
      ok = false;
      continue;
    }
    if (entry.second[0] != 1) continue;
    Channel channel;
    channel.mid = entry.first.first;
    channel.cid = entry.first.second;
    channel.key = {entry.second[0], entry.second[3], entry.second[4],
                   entry.second[1]};
    channel.smaFlat = entry.second[2];
    if (channel.key.zIndex < 0 || channel.key.zIndex >= 6 ||
        channel.key.yIndex < 0 || channel.key.yIndex >= 3 ||
        (channel.key.xSide != 0 && channel.key.xSide != 1)) {
      log << "[BulkMapValidation][ERROR] out-of-range "
          << KeyText(channel.key) << " at MID/CID " << channel.mid << '/'
          << channel.cid << '\n';
      ok = false;
      continue;
    }
    if (!daqKeys.emplace(channel.mid, channel.cid).second) {
      log << "[BulkMapValidation][ERROR] duplicate MID/CID " << channel.mid
          << '/' << channel.cid << '\n';
      ok = false;
    }
    const auto inserted = byGeometry.emplace(channel.key, channel);
    if (!inserted.second) {
      log << "[BulkMapValidation][ERROR] duplicate geometry "
          << KeyText(channel.key) << " at MID/CID " << channel.mid << '/'
          << channel.cid << " and " << inserted.first->second.mid << '/'
          << inserted.first->second.cid << '\n';
      ok = false;
      continue;
    }
    channels.push_back(channel);
  }

  for (int z = 0; z < 6; ++z)
    for (int y = 0; y < 3; ++y)
      for (int side = 0; side < 2; ++side) {
        const GeometryKey key{1, z, y, side};
        if (!byGeometry.count(key)) {
          log << "[BulkMapValidation][ERROR] missing geometry "
              << KeyText(key) << '\n';
          ok = false;
        }
      }

  if (channels.size() != 36 || byGeometry.size() != 36) {
    log << "[BulkMapValidation][ERROR] expected 36 Bulk channels and geometry "
           "keys, got channels="
        << channels.size() << ", keys=" << byGeometry.size() << '\n';
    ok = false;
  }

  // Sentinels cover representative Bulk -X locations in both run periods.
  struct Sentinel { int z, y, side, mid, cid; };
  const std::array<Sentinel, 6> aug26{{
      {0, 0, 0, 42, 25}, {2, 1, 0, 42, 30},
      {4, 0, 0, 42, 31}, {5, 2, 0, 43, 29},
      {5, 1, 0, 43, 31}, {5, 0, 0, 42, 28}}};
  const std::array<Sentinel, 6> aug27{{
      {0, 0, 0, 42, 25}, {2, 1, 0, 42, 30},
      {4, 0, 0, 42, 31}, {5, 2, 0, 43, 29},
      {5, 1, 0, 43, 31}, {5, 0, 0, 42, 28}}};
  const std::array<Sentinel, 6> aug27SFIL{{
      {0, 0, 0, 42, 32}, {2, 1, 0, 42, 30},
      {4, 0, 0, 42, 31}, {5, 2, 0, 43, 29},
      {5, 1, 0, 43, 31}, {5, 0, 0, 42, 28}}};
  const std::array<Sentinel, 6> *sentinels = nullptr;
  if (expectedVersion == "260826")
    sentinels = &aug26;
  else if (expectedVersion == "260827")
    sentinels = &aug27;
  else if (expectedVersion == "260827_SFIL")
    sentinels = &aug27SFIL;
  if (!sentinels) {
    log << "[BulkMapValidation][ERROR] unsupported expected map version "
        << expectedVersion << '\n';
    ok = false;
  } else {
    for (const auto &s : *sentinels)
      ok = CheckSentinel(byGeometry, s.z, s.y, s.side, s.mid, s.cid,
                         expectedVersion.c_str(), log) && ok;
  }


  if (ok)
    log << "[BulkMapValidation] map " << expectedVersion
        << " validated: 36 unique geometry-side keys, 36 unique MID/CID keys\n";
  return ok;
}

inline std::map<GeometryKey, Channel> IndexByGeometry(
    const std::vector<Channel> &channels) {
  std::map<GeometryKey, Channel> result;
  for (const auto &channel : channels) {
    const auto inserted = result.emplace(channel.key, channel);
    if (!inserted.second)
      throw std::runtime_error("duplicate Bulk geometry while indexing: " +
                               KeyText(channel.key));
  }
  return result;
}

} // namespace bulkmap

#endif
