// TreeReader.h
#pragma once
#include "TTree.h"
#include <vector>
#include "CandidatePair.h"

class TreeReader {
public:
    TreeReader(TTree* tree, const MLCutConfig* ml = nullptr);
    std::vector<CandidatePair> getAllEntries();
    void countPairEntries();

private:
    TTree* _tree;

    // Branch variables
    float ptCand1, ptCand2, yCand1, yCand2, phiCand1, phiCand2, etaCand1, etaCand2;
    float mDCand1, mDCand2, mDbarCand1, mDbarCand2;
    UChar_t typeCand1, typeCand2, typePair;
    bool _readML = false;
    // ML score vectors: [0]=D0 cand1, [1]=D0bar cand1, [2]=D0 cand2, [3]=D0bar cand2
    // AO2D stores std::vector<float> columns as variable-length Float_t arrays with a size counter
    static constexpr int kMaxML = 32;
    float mlArr[4][kMaxML];
    Int_t  mlNI[4] = {0, 0, 0, 0};   // counter if its type is Int_t
    UInt_t mlNU[4] = {0, 0, 0, 0};   // counter if its type is UInt_t
    bool   mlCounterIsU[4] = {false, false, false, false};
    int    mlFixedLen[4] = {0, 0, 0, 0};  // used when the array has fixed length (no counter)
    bool   mlHasCounter[4] = {false, false, false, false};
};