#pragma once
#include <TFile.h>
#include <string>
#include <vector>
#include "MECandidates.h"

// Reads the DMesonInfoCand table from every DF_* directory of an AO2D-like file.
//
// legacy = true reads the OLD Cand1 table (columns fPtD, fEtaD, fPhiD, fMD, fDType, fPoolBinD,
// fGIndexColD, fTimestampD: one row per selected hypothesis, no rapidity, no second mass).
// Temporary fallback to keep using data produced with the previous task version.
class METreeReader {
public:
    METreeReader(TFile* file, const std::string& treeName, bool legacy = false);
    std::vector<MECandidates> getAllEntries();

private:
    std::vector<MECandidates> readLegacy();
    std::vector<MECandidates> readCurrent();

    TFile* _file;
    std::string _treeName;
    bool _legacy;
};
