#ifndef CALO_MAP_260826_H
#define CALO_MAP_260826_H

#include <map>
#include <vector>
using namespace std;

// vector:
// { detectorType, xSide, smaFlat, zIndex, yIndex }
//
// detectorType : SFIL = 0, Bulk = 1
// xSide        : -x = 0, +x = 1
//
// zIndex : beam direction (+z), upstream -> downstream
// yIndex : bottom -> top
//
// SFIL : z = 0~4, y = 0~4
// Bulk : z = 0~5, y = 0~2

inline map<pair<int,int>, vector<int>> GetCaloChMap() {
    map<pair<int,int>, vector<int>> chMap;

    // ============================================================
    // MID 41 : +X SFIL
    // ============================================================

    // SFIL 4
    chMap[{41, 1}] = {0, 1,  1, 0, 4};
    chMap[{41, 2}] = {0, 1,  2, 0, 3};
    chMap[{41, 3}] = {0, 1,  3, 0, 2};
    chMap[{41, 4}] = {0, 1,  4, 0, 1};
    chMap[{41, 5}] = {0, 1,  5, 0, 0};

    // SFIL 5
    chMap[{41, 6}] = {0, 1,  6, 1, 4};
    chMap[{41, 7}] = {0, 1,  7, 1, 3};
    chMap[{41, 8}] = {0, 1,  8, 1, 2};
    chMap[{41, 9}] = {0, 1,  9, 1, 1};
    chMap[{41,10}] = {0, 1, 10, 1, 0};

    // SFIL 6
    chMap[{41,11}] = {0, 1, 11, 2, 4};
    chMap[{41,12}] = {0, 1, 12, 2, 3};
    chMap[{41,13}] = {0, 1, 13, 2, 2};
    chMap[{41,14}] = {0, 1, 14, 2, 1};
    chMap[{41,15}] = {0, 1, 15, 2, 0};

    // SFIL 7
    chMap[{41,16}] = {0, 1, 16, 3, 4};
    chMap[{41,17}] = {0, 1, 17, 3, 3};
    chMap[{41,18}] = {0, 1, 18, 3, 2};
    chMap[{41,19}] = {0, 1, 19, 3, 1};
    chMap[{41,20}] = {0, 1, 20, 3, 0};

    // SFIL 8
    chMap[{41,21}] = {0, 1, 21, 4, 4};
    chMap[{41,22}] = {0, 1, 22, 4, 3};
    chMap[{41,23}] = {0, 1, 23, 4, 2};
    chMap[{41,24}] = {0, 1, 24, 4, 1};
    chMap[{41,25}] = {0, 1, 25, 4, 0};


    // ============================================================
    // MID 42 : -X SFIL + -X Bulk (5,6)
    // ============================================================

    // -X SFIL 4
    chMap[{42, 1}] = {0, 0, 44, 0, 4};
    chMap[{42, 2}] = {0, 0, 45, 0, 3};
    chMap[{42, 3}] = {0, 0, 46, 0, 2};
    chMap[{42, 4}] = {0, 0, 47, 0, 1};
    chMap[{42, 5}] = {0, 0, 48, 0, 0};

    // -X SFIL 5
    chMap[{42, 6}] = {0, 0, 49, 1, 4};
    chMap[{42, 7}] = {0, 0, 50, 1, 3};
    chMap[{42, 8}] = {0, 0, 51, 1, 2};
    chMap[{42, 9}] = {0, 0, 52, 1, 1};
    chMap[{42,10}] = {0, 0, 53, 1, 0};

    // -X SFIL 6
    chMap[{42,11}] = {0, 0, 54, 2, 4};
    chMap[{42,12}] = {0, 0, 55, 2, 3};
    chMap[{42,13}] = {0, 0, 56, 2, 2};
    chMap[{42,14}] = {0, 0, 57, 2, 1};
    chMap[{42,15}] = {0, 0, 58, 2, 0};

    // -X SFIL 7
    chMap[{42,16}] = {0, 0, 59, 3, 4};
    chMap[{42,17}] = {0, 0, 60, 3, 3};
    chMap[{42,18}] = {0, 0, 61, 3, 2};
    chMap[{42,19}] = {0, 0, 62, 3, 1};
    chMap[{42,20}] = {0, 0, 63, 3, 0};

    // -X SFIL 8
    chMap[{42,21}] = {0, 0, 64, 4, 4};
    chMap[{42,22}] = {0, 0, 65, 4, 3};
    chMap[{42,23}] = {0, 0, 66, 4, 2};
    chMap[{42,24}] = {0, 0, 67, 4, 1};
    chMap[{42,25}] = {0, 0, 68, 4, 0};

    // -X Bulk 5
    // NOTE: source table says DAQ ch 31 for Bulk 5-4.
    //       Assumed typo -> DAQ ch 26.
    chMap[{42,26}] = {1, 0, 81, 4, 2};
    chMap[{42,27}] = {1, 0, 82, 4, 1};
    chMap[{42,31}] = {1, 0, 83, 4, 0};

    // -X Bulk 6
    chMap[{43,29}] = {1, 0, 84, 5, 2};
    chMap[{43,31}] = {1, 0, 85, 5, 1};
    chMap[{42,28}] = {1, 0, 86, 5, 0};


    // ============================================================
    // MID 43 : +X Bulk + -X Bulk (1~4)
    // ============================================================

    // +X Bulk 1
    chMap[{43, 32}] = {1, 1, 26, 0, 2};
    chMap[{43, 2}] = {1, 1, 27, 0, 1};
    chMap[{43, 3}] = {1, 1, 28, 0, 0};

    // +X Bulk 2
    chMap[{43, 4}] = {1, 1, 29, 1, 2};
    chMap[{43, 5}] = {1, 1, 30, 1, 1};
    chMap[{43, 6}] = {1, 1, 31, 1, 0};

    // +X Bulk 3
    chMap[{43, 7}] = {1, 1, 32, 2, 2};
    chMap[{43, 8}] = {1, 1, 33, 2, 1};
    chMap[{43, 9}] = {1, 1, 34, 2, 0};

    // +X Bulk 4
    chMap[{43,10}] = {1, 1, 35, 3, 2};
    chMap[{43,11}] = {1, 1, 36, 3, 1};
    chMap[{43,12}] = {1, 1, 37, 3, 0};

    // +X Bulk 5
    chMap[{43,13}] = {1, 1, 38, 4, 2};
    chMap[{43,14}] = {1, 1, 39, 4, 1};
    chMap[{43,15}] = {1, 1, 40, 4, 0};

    // +X Bulk 6
    chMap[{43,16}] = {1, 1, 41, 5, 2};
    chMap[{43,17}] = {1, 1, 42, 5, 1};
    chMap[{43,18}] = {1, 1, 43, 5, 0};

    // -X Bulk 1
    chMap[{43,19}] = {1, 0, 69, 0, 2};
    chMap[{43,20}] = {1, 0, 70, 0, 1};
    chMap[{42,25}] = {1, 0, 71, 0, 0};

    // -X Bulk 2
    chMap[{43,22}] = {1, 0, 72, 1, 2};
    chMap[{43,23}] = {1, 0, 73, 1, 1};
    chMap[{43,24}] = {1, 0, 74, 1, 0};

    // -X Bulk 3
    chMap[{43,25}] = {1, 0, 75, 2, 2};
    chMap[{42,30}] = {1, 0, 76, 2, 1};
    chMap[{43,27}] = {1, 0, 77, 2, 0};

    // -X Bulk 4
    chMap[{43,28}] = {1, 0, 78, 3, 2};
    chMap[{42,29}] = {1, 0, 79, 3, 1};
    chMap[{43,30}] = {1, 0, 80, 3, 0};

    return chMap;
}

// Simulation geometry indexed by the flattened geometry ID.  The input map
// remains keyed by the source MID/channel pair so the supplied table is kept
// unchanged; simulation readers use this inverse view because they do not
// have DAQ MID/channel information.
inline map<int, vector<int>> GetSimGeometryMap() {
    map<int, vector<int>> geometryMap;
    for (const auto& entry : GetCaloChMap()) {
        const auto& geometry = entry.second;
        if (geometry.size() < 5) {
            continue;
        }
        geometryMap[geometry[2]] = geometry;
    }
    return geometryMap;
}

#endif // CALO_MAP_2608CERN_H
