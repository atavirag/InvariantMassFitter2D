// CandidatePair.h
#pragma once
#include <vector>
#include <string>
#include <limits>

struct CandidatePair {
    float pt1, pt2;
    float y1, y2;
    float phi1, phi2;
    float eta1, eta2;
    float m1, m2;
    float mbar1, mbar2;
    UChar_t type1, type2, pairType;
    // ML scores [bkg, non-prompt, prompt] of each candidate under each mass hypothesis
    // (as stored in the O2d0pairml tree). NaN if the table has no scores for that hypothesis.
    float mlD1[3], mlDbar1[3], mlD2[3], mlDbar2[3];
    // Scores of the hypothesis that matches the pair type (filled by TreeSelector::applyMLCuts)
    float ml1[3] = {0., 0., 0.};
    float ml2[3] = {0., 0., 0.};
    float weight1 = 1.;
    float weight2 = 1.;
};

enum PairTypeSel
{
  DD = 0,   // D0-D0
  DbarDbar, // D0bar-D0bar
  DDbar,
  DbarD
};

enum CandidateType
{
  SelectedD = 0, // This particle is selected as a D
  SelectedDbar,  // This particle is selected as a Dbar
  TrueD,         // This particle is a true D
  TrueDbar       // This particle is a true Dbar
};

enum MLClass
{
  MLBkg = 0,    // order follows the table: background, non-prompt, prompt
  MLNonPrompt,
  MLPrompt,
  NMLClasses
};

// pT-dependent ML selection. For each class, minCut/maxCut hold one value per
// candidate-pT bin (ptBins has nBins+1 edges). An empty vector means no cut.
struct MLCutConfig {
    bool enabled = false;
    std::vector<double> ptBins;
    std::vector<double> minCut[NMLClasses];
    std::vector<double> maxCut[NMLClasses];
};