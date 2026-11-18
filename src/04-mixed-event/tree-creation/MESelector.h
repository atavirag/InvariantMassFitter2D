#pragma once
#include <string>
#include <vector>
#include "MECandidates.h"
#include "MEPair.h"

class MESelector {
public:
    explicit MESelector(const std::vector<MECandidates>& rawEntries);
    void applyCuts(double ptMin, double ptMax, double etaMin, double etaMax, double massMin, double massMax, bool removeAmbiguous = true);
    // Pairs candidates of different events in the same pool bin; each unordered event pair is used once
    void buildMixedPairs(int mixDepth);
    void saveOutputTrees(const std::string& outputname);

private:
    // Canonical ordering (same as the same-event task): D0 first; higher pT first for equal flavours
    static bool reverseOrder(const MECandidates& a, const MECandidates& b);
    void fillPairs(const std::vector<const MECandidates*>& event1, const std::vector<const MECandidates*>& event2, int poolBin);

    const std::vector<MECandidates>& _rawEntries;
    std::vector<MECandidates> _selectedEntries;
    std::vector<MEPair> _pairs;
};
