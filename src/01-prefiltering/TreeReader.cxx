// TreeReader.cpp
#include "TreeReader.h"
#include <iostream>
#include <stdexcept>
#include <limits>
#include <cmath>
#include "TLeaf.h"

TreeReader::TreeReader(TTree* tree, const MLCutConfig* ml) : _tree(tree) {
    if (!_tree) {
        std::cerr << "ERROR: tree not found!" << std::endl;
        return;
    }

    _tree->Print();

    _tree->SetBranchAddress("fPtCand1", &ptCand1);
    _tree->SetBranchAddress("fPtCand2", &ptCand2);
    _tree->SetBranchAddress("fYCand1", &yCand1);
    _tree->SetBranchAddress("fYCand2", &yCand2);
    _tree->SetBranchAddress("fPhiCand1", &phiCand1);
    _tree->SetBranchAddress("fPhiCand2", &phiCand2);
    _tree->SetBranchAddress("fEtaCand1", &etaCand1);
    _tree->SetBranchAddress("fEtaCand2", &etaCand2);
    _tree->SetBranchAddress("fMDCand1", &mDCand1);
    _tree->SetBranchAddress("fMDCand2", &mDCand2);
    _tree->SetBranchAddress("fMDbarCand1", &mDbarCand1);
    _tree->SetBranchAddress("fMDbarCand2", &mDbarCand2);
    _tree->SetBranchAddress("fCandidateType1", &typeCand1);
    _tree->SetBranchAddress("fCandidateType2", &typeCand2);
    _tree->SetBranchAddress("fPairType", &typePair);

    // Optional ML score branches (tree O2d0pairml, attached as friend; std::vector<float>)
    if (ml && ml->enabled) {
        const char* names[4] = {"fMlProbD0Cand1", "fMlProbD0barCand1", "fMlProbD0Cand2", "fMlProbD0barCand2"};
        for (int i = 0; i < 4; i++) {
            TLeaf* leaf = _tree->GetLeaf(names[i]);
            if (!leaf) {
                std::cerr << "ERROR: ML branch '" << names[i] << "' not found. Available branches:" << std::endl;
                _tree->Print();
                throw std::runtime_error(std::string("Missing ML branch ") + names[i]);
            }
            if (std::string(leaf->GetTypeName()) != "Float_t")
                throw std::runtime_error(std::string("ML branch ") + names[i] + " has type " + leaf->GetTypeName() + ", expected Float_t");
            TLeaf* counter = leaf->GetLeafCount();
            if (counter) {
                mlHasCounter[i] = true;
                if (counter->GetMaximum() > kMaxML)
                    throw std::runtime_error(std::string("ML array ") + names[i] + " longer than " + std::to_string(kMaxML));
                mlCounterIsU[i] = (std::string(counter->GetTypeName()) == "UInt_t");
                std::cout << "   ML branch " << names[i] << ": variable-length array, counter '" << counter->GetName()
                          << "' (" << counter->GetTypeName() << ")" << std::endl;
                if (mlCounterIsU[i]) _tree->SetBranchAddress(counter->GetName(), &mlNU[i]);
                else                 _tree->SetBranchAddress(counter->GetName(), &mlNI[i]);
            } else {
                mlFixedLen[i] = leaf->GetLen();
                if (mlFixedLen[i] > kMaxML) throw std::runtime_error(std::string("ML array too long: ") + names[i]);
                std::cout << "   ML branch " << names[i] << ": fixed-length array of " << mlFixedLen[i] << std::endl;
            }
            _tree->SetBranchAddress(names[i], mlArr[i]);
        }
        _readML = true;
    }
}

std::vector<CandidatePair> TreeReader::getAllEntries() {
    std::vector<CandidatePair> entries;

    if (!_tree) return entries;

    Long64_t n = _tree->GetEntries();
    for (Long64_t i = 0; i < n; i++) {
        _tree->GetEntry(i);
        CandidatePair pair;
        pair.pt1 = ptCand1;  pair.pt2 = ptCand2;
        pair.y1 = yCand1;    pair.y2 = yCand2;
        pair.phi1 = phiCand1; pair.phi2 = phiCand2;
        pair.eta1 = etaCand1; pair.eta2 = etaCand2;
        pair.m1 = mDCand1;   pair.m2 = mDCand2;
        pair.mbar1 = mDbarCand1;   pair.mbar2 = mDbarCand2;
        pair.type1 = typeCand1; pair.type2 = typeCand2;
        pair.pairType = typePair;
        if (_readML) {
            // The vector is empty when the candidate was not selected under that hypothesis
            auto fill = [&](float* dst, int i) {
                int n = mlHasCounter[i] ? (mlCounterIsU[i] ? (int)mlNU[i] : (int)mlNI[i]) : mlFixedLen[i];
                for (int c = 0; c < NMLClasses; c++)
                    dst[c] = (c < n && c < kMaxML) ? mlArr[i][c] : std::numeric_limits<float>::quiet_NaN();
            };
            fill(pair.mlD1, 0);  fill(pair.mlDbar1, 1);
            fill(pair.mlD2, 2);  fill(pair.mlDbar2, 3);
        }
        entries.push_back(pair);
    }

    return entries;
}

void TreeReader::countPairEntries() {
    int nDD = 0, nDbarDbar = 0, nDDbar = 0, nDbarD = 0, nDDbarAll = 0;
    for (Long64_t i = 0; i < _tree->GetEntries(); i++) {
        _tree->GetEntry(i);

        if (TESTBIT(typePair, DD))
            nDD++;
        if (TESTBIT(typePair, DbarDbar))
            nDbarDbar++;
        if (TESTBIT(typePair, DDbar))
            nDDbar++;
        if (TESTBIT(typePair, DbarD))
            nDbarD++;
        if (TESTBIT(typePair, DDbar) | TESTBIT(typePair, DbarD))
            nDDbarAll++;
    }
    cout << " A total of " << _tree->GetEntries() << " pairs analyzed " << endl;
    cout << "   nDD: " << nDD << ", nDbarDbar: " << nDbarDbar << "\n   nDDbar: " << nDDbar 
         << ", nDbarD: " << nDbarD << ", nDDbarAll: " << nDDbarAll << endl;
}