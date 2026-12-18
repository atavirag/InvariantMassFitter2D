// TreeSelector.cpp
#include "TreeSelector.h"
#include "Math/Vector4D.h"
#include <bitset>
#include <cmath>
#include <iostream>

TreeSelector::TreeSelector(const std::vector<CandidatePair>& rawEntries) : _rawEntries(rawEntries) {}

void TreeSelector::applyCuts(double ptMin, double ptMax, double yMin, double yMax, bool removeAmbiguous) {
    _selectedEntries.clear();
    int counterBeforeAmbiguous = 0, counterAfterAmbiguous = 0;

    for (auto &pair : _rawEntries) {
        if (pair.pt1 < ptMin || pair.pt1 > ptMax) continue;
        if (pair.pt2 < ptMin || pair.pt2 > ptMax) continue;
        if (pair.y1 < yMin || pair.y1 > yMax) continue;
        if (pair.y2 < yMin || pair.y2 > yMax) continue;

        counterBeforeAmbiguous++;
        // Add cuts to avoid ambiguous candidates
        if (removeAmbiguous && (TESTBIT(pair.type1, SelectedD) && TESTBIT(pair.type1, SelectedDbar))) {
            continue;
        }
        if (removeAmbiguous && (TESTBIT(pair.type2, SelectedD) && TESTBIT(pair.type2, SelectedDbar))) {
            continue;
        }
        counterAfterAmbiguous++;

        _selectedEntries.push_back(pair);
    }

    std::cout << "Selected " << _selectedEntries.size() << " entries out of " << _rawEntries.size() << std::endl;
    std::cout << "Counter before ambiguous: " << counterBeforeAmbiguous
              << "; Counter after ambiguous: " << counterAfterAmbiguous << std::endl;
}

// pT-dependent cuts on the ML scores (bkg / non-prompt / prompt) of each candidate.
// Must run AFTER applyMassCutsAndDuplicate: each entry then has a single pair type, which
// fixes the mass hypothesis (D0 or D0bar) of each candidate and hence which scores to use.
// Candidates whose pT falls outside the configured bins are rejected, as are candidates
// without scores for the required hypothesis.
void TreeSelector::applyMLCuts(const MLCutConfig& cfg) {
    if (!cfg.enabled) return;

    long nFail[NMLClasses] = {0, 0, 0};
    long nNoScore = 0, nOutOfBins = 0;
    auto passes = [&](double pt, const float* score) {
        int bin = -1;
        for (size_t b = 0; b + 1 < cfg.ptBins.size(); b++) {
            if (pt >= cfg.ptBins[b] && pt < cfg.ptBins[b + 1]) { bin = (int)b; break; }
        }
        if (bin < 0) { nOutOfBins++; return false; }
        bool ok = true;
        for (int c = 0; c < NMLClasses; c++) {
            if (std::isnan(score[c])) { nNoScore++; return false; }
            if ((!cfg.minCut[c].empty() && score[c] < cfg.minCut[c][bin]) ||
                (!cfg.maxCut[c].empty() && score[c] > cfg.maxCut[c][bin])) { nFail[c]++; ok = false; }
        }
        return ok;
    };

    std::vector<CandidatePair> filtered;
    for (auto pair : _selectedEntries) {
        const float *s1 = nullptr, *s2 = nullptr;
        if (TESTBIT(pair.pairType, DD))             { s1 = pair.mlD1;    s2 = pair.mlD2;    }
        else if (TESTBIT(pair.pairType, DbarDbar))  { s1 = pair.mlDbar1; s2 = pair.mlDbar2; }
        else if (TESTBIT(pair.pairType, DDbar))     { s1 = pair.mlD1;    s2 = pair.mlDbar2; }
        else if (TESTBIT(pair.pairType, DbarD))     { s1 = pair.mlDbar1; s2 = pair.mlD2;    }
        if (!s1 || !s2) continue;
        if (!passes(pair.pt1, s1) || !passes(pair.pt2, s2)) continue;
        for (int c = 0; c < NMLClasses; c++) { pair.ml1[c] = s1[c]; pair.ml2[c] = s2[c]; }
        filtered.push_back(pair);
    }
    std::cout << "ML cuts: candidates failing bkg / nonprompt / prompt: " << nFail[MLBkg] << " / "
              << nFail[MLNonPrompt] << " / " << nFail[MLPrompt] << " (no scores: " << nNoScore
              << ", pT outside bins: " << nOutOfBins << ")" << std::endl;
    std::cout << "ML cuts: kept " << filtered.size() << " of " << _selectedEntries.size() << " pairs" << std::endl;
    _selectedEntries = std::move(filtered);
}

void TreeSelector::applyMassCutsAndDuplicate(double massMin, double massMax) {
    // Treat candidates which fall into several pair types as separate events
    std::vector<CandidatePair> expandedEntries;
    int nRejected = 0;

    for (const auto& pair : _selectedEntries) {
        bool added = false;

        // DD
        if (TESTBIT(pair.pairType, DD)) {
            if ((pair.m1 >= massMin && pair.m1 <= massMax) &&
                (pair.m2 >= massMin && pair.m2 <= massMax)) {
                CandidatePair newPair = pair;
                newPair.pairType = 0; 
                expandedEntries.push_back(newPair);
                SETBIT(expandedEntries.back().pairType, DD);
                added = true;
            }
        }

        // DbarDbar
        if (TESTBIT(pair.pairType, DbarDbar)) {
            if ((pair.mbar1 >= massMin && pair.mbar1 <= massMax) &&
                (pair.mbar2 >= massMin && pair.mbar2 <= massMax)) {
                CandidatePair newPair = pair;
                newPair.pairType = 0; 
                expandedEntries.push_back(newPair);
                SETBIT(expandedEntries.back().pairType, DbarDbar);
                added = true;
            }
        }

        // DDbar
        if (TESTBIT(pair.pairType, DDbar)) {
            if ((pair.m1 >= massMin && pair.m1 <= massMax) &&
                (pair.mbar2 >= massMin && pair.mbar2 <= massMax)) {
                CandidatePair newPair = pair;
                newPair.pairType = 0; 
                expandedEntries.push_back(newPair);
                SETBIT(expandedEntries.back().pairType, DDbar);
                added = true;
            }
        }

        // DbarD
        if (TESTBIT(pair.pairType, DbarD)) {
            if ((pair.mbar1 >= massMin && pair.mbar1 <= massMax) &&
                (pair.m2 >= massMin && pair.m2 <= massMax)) {
                CandidatePair newPair = pair;
                newPair.pairType = 0; 
                expandedEntries.push_back(newPair);
                SETBIT(expandedEntries.back().pairType, DbarD);
                added = true;
            }
        }

        if (!added) {
            nRejected++;
        }
    }

    _selectedEntries = std::move(expandedEntries);
    std::cout << "Number of rejected events: " << nRejected 
              << "; Number of accepted events: " << _selectedEntries.size() << std::endl;
}

void TreeSelector::applyPairPtCut(double pairPtMin, double pairPtMax) {
    std::vector<CandidatePair> filtered;
    double pairPt = 0.0;
    
    for (const auto& entry : _selectedEntries) {
        ROOT::Math::PxPyPzMVector lv1, lv2;
        if (TESTBIT(entry.pairType, DD)) {
            lv1 = createLorentzVector(entry.phi1, entry.y1, entry.pt1, entry.m1);
            lv2 = createLorentzVector(entry.phi2, entry.y2, entry.pt2, entry.m2);
        }
        else if (TESTBIT(entry.pairType, DbarDbar)) {
            lv1 = createLorentzVector(entry.phi1, entry.y1, entry.pt1, entry.mbar1);
            lv2 = createLorentzVector(entry.phi2, entry.y2, entry.pt2, entry.mbar2);
        }
        else if (TESTBIT(entry.pairType, DDbar)) {
            lv1 = createLorentzVector(entry.phi1, entry.y1, entry.pt1, entry.m1);
            lv2 = createLorentzVector(entry.phi2, entry.y2, entry.pt2, entry.mbar2);
        }
        else if (TESTBIT(entry.pairType, DbarD)) {
            lv1 = createLorentzVector(entry.phi1, entry.y1, entry.pt1, entry.mbar1);
            lv2 = createLorentzVector(entry.phi2, entry.y2, entry.pt2, entry.m2);
        }

        pairPt = (lv1 + lv2).Pt();
        if (pairPt >= pairPtMin && pairPt <= pairPtMax) {
            filtered.push_back(entry);
        }
    }
    _selectedEntries = std::move(filtered);
}

// Create Lorentz vector to calculate the pt of the pair
ROOT::Math::PxPyPzMVector TreeSelector::createLorentzVector(double const &phi, double const &y, double const &pt, double const &m)
{
  // Calculate momentum components
  double const px = pt * cos(phi);
  double const py = pt * sin(phi);
  double const mT = std::sqrt(m * m + pt * pt);
  double const pz = mT * std::sinh(y);

  // Create the Lorentz vector
  ROOT::Math::PxPyPzMVector lorentzVector(px, py, pz, m);

  return lorentzVector;
}

void TreeSelector::saveTreesOSvsLS(const std::string& osFilename, const std::string& lsFilename) {
    // Open files
    TFile osFile(osFilename.c_str(), "RECREATE");
    TFile lsFile(lsFilename.c_str(), "RECREATE");

    // Create trees
    osFile.cd();
    TTree osTree("pairs", "OS candidate pairs");

    lsFile.cd();
    TTree lsTree("pairs", "LS candidate pairs");


    // Define a temporary CandidatePair object for branches
    CandidatePair osEntry, lsEntry;
    double pairPt = 0, pairM = 0;

    // Common branches
    auto createBranches = [&](TTree& tree, CandidatePair& entry) {
        tree.Branch("pt1", &entry.pt1);
        tree.Branch("pt2", &entry.pt2);
        tree.Branch("y1", &entry.y1);
        tree.Branch("y2", &entry.y2);
        tree.Branch("phi1", &entry.phi1);
        tree.Branch("phi2", &entry.phi2);
        tree.Branch("eta1", &entry.eta1);
        tree.Branch("eta2", &entry.eta2);
        tree.Branch("m1", &entry.m1);
        tree.Branch("m2", &entry.m2);
        tree.Branch("mbar1", &entry.mbar1);
        tree.Branch("mbar2", &entry.mbar2);
        tree.Branch("type1", &entry.type1);
        tree.Branch("type2", &entry.type2);
        tree.Branch("pairType", &entry.pairType);
        tree.Branch("mlBkg1", &entry.ml1[MLBkg]);
        tree.Branch("mlPrompt1", &entry.ml1[MLPrompt]);
        tree.Branch("mlNonPrompt1", &entry.ml1[MLNonPrompt]);
        tree.Branch("mlBkg2", &entry.ml2[MLBkg]);
        tree.Branch("mlPrompt2", &entry.ml2[MLPrompt]);
        tree.Branch("mlNonPrompt2", &entry.ml2[MLNonPrompt]);
        tree.Branch("pairPt", &pairPt); // new branch for the pair transverse momentum
        tree.Branch("pairMass", &pairM); // new branch for the pair invariant mass
    };

    createBranches(osTree, osEntry);
    createBranches(lsTree, lsEntry);

    // Loop over selected entries
    for (const auto& pair : _selectedEntries) {

        // Compute pairPt
        ROOT::Math::PxPyPzMVector lv1, lv2;
        if (TESTBIT(pair.pairType, DD)) {
            lv1 = createLorentzVector(pair.phi1, pair.y1, pair.pt1, pair.m1);
            lv2 = createLorentzVector(pair.phi2, pair.y2, pair.pt2, pair.m2);
        }
        else if (TESTBIT(pair.pairType, DbarDbar)) {
            lv1 = createLorentzVector(pair.phi1, pair.y1, pair.pt1, pair.mbar1);
            lv2 = createLorentzVector(pair.phi2, pair.y2, pair.pt2, pair.mbar2);
        }
        else if (TESTBIT(pair.pairType, DDbar)) {
            lv1 = createLorentzVector(pair.phi1, pair.y1, pair.pt1, pair.m1);
            lv2 = createLorentzVector(pair.phi2, pair.y2, pair.pt2, pair.mbar2);
        }
        else if (TESTBIT(pair.pairType, DbarD)) {
            lv1 = createLorentzVector(pair.phi1, pair.y1, pair.pt1, pair.mbar1);
            lv2 = createLorentzVector(pair.phi2, pair.y2, pair.pt2, pair.m2);
        }

        pairPt = (lv1 + lv2).Pt();
        pairM = (lv1 + lv2).M();

        bool isDD = TESTBIT(pair.pairType, DD);
        bool isDbarDbar = TESTBIT(pair.pairType, DbarDbar);
        bool isDDbar = TESTBIT(pair.pairType, DDbar);
        bool isDbarD = TESTBIT(pair.pairType, DbarD);

        //std::cout << "pairType=" << (int)pair.pairType 
        //  << " DD=" << isDD << " DbarDbar=" << isDbarDbar 
        //  << " DDbar=" << isDDbar << " DbarD=" << isDbarD << std::endl;

        // Determine OS or LS
        if (isDDbar || isDbarD) {
            osEntry = pair;

            //std::cout << "Filling OS: pt1=" << osEntry.pt1 << " pt2=" << osEntry.pt2 
            //            << " pairPt=" << pairPt << " pairType=" << (int)pair.pairType << std::endl;
            osTree.Fill();
        }
        if (isDD || isDbarDbar) {
            lsEntry = pair;
            //std::cout << "Filling LS: phi1=" << lsEntry.phi1 << " pt2=" << lsEntry.pt2 
            //            << " pairPt=" << pairPt << " pairType=" << (int)pair.pairType << std::endl;
            lsTree.Fill();
        }
    }

    std::cout << "OS tree entries: " << osTree.GetEntries() 
          << " LS tree entries: " << lsTree.GetEntries() 
          << " Total selected: " << _selectedEntries.size() << std::endl;

    //osTree.Print();

    lsFile.cd();
    lsTree.Write();
    lsFile.Close();

    osFile.cd();
    osTree.Write();
    osFile.Close();


    std::cout << "Saved OS pairs to " << osFilename << ", LS pairs to " << lsFilename << std::endl;
}