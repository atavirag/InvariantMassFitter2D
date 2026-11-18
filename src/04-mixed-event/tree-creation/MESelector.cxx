// MESelector.cxx
#include "MESelector.h"
#include "Math/Vector4D.h"
#include <TFile.h>
#include <TObject.h>
#include <TTree.h>
#include <Rtypes.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <utility>

MESelector::MESelector(const std::vector<MECandidates>& rawEntries) : _rawEntries(rawEntries) {}

void MESelector::applyCuts(double ptMin, double ptMax, double etaMin, double etaMax,
                           double massMin, double massMax, bool removeAmbiguous) {
    _selectedEntries.clear();
    for (const auto& c : _rawEntries) {
        if (c.pt < ptMin || c.pt > ptMax) continue;
        if (c.eta < etaMin || c.eta > etaMax) continue;
        if (c.m < massMin || c.m > massMax) continue;   // mass under this entry's own hypothesis
        if (removeAmbiguous && TESTBIT(c.type, SelectedD) && TESTBIT(c.type, SelectedDbar)) continue;
        _selectedEntries.push_back(c);
    }
    std::cout << "Selected " << _selectedEntries.size() << " / " << _rawEntries.size() << " candidate hypotheses\n";
}

bool MESelector::reverseOrder(const MECandidates& a, const MECandidates& b) {
    if (a.flavour != b.flavour) return a.flavour < b.flavour;   // Dbar first, D0 second -> swap
    return a.pt < b.pt;
}

void MESelector::fillPairs(const std::vector<const MECandidates*>& event1,
                           const std::vector<const MECandidates*>& event2, int poolBin) {
    auto wrapPhi = [](double dphi) {
        while (dphi < -M_PI / 2) dphi += 2 * M_PI;
        while (dphi >= 3 * M_PI / 2) dphi -= 2 * M_PI;
        return dphi;
    };

    for (const auto* a : event1) {
        for (const auto* b : event2) {
            // Same physical candidate reconstructed in two collisions: not a valid mixed pair
            if (a->pt == b->pt && a->eta == b->eta && a->phi == b->phi) continue;

            const MECandidates* first = a;
            const MECandidates* second = b;

            if (reverseOrder(*a, *b)) std::swap(first, second);

            MEPair p{};
            p.pt1 = first->pt;   p.eta1 = first->eta;   p.phi1 = first->phi;   p.m1 = first->m;   p.y1 = first->y;
            p.pt2 = second->pt;  p.eta2 = second->eta;  p.phi2 = second->phi;  p.m2 = second->m;  p.y2 = second->y;
            p.type1 = first->type;
            p.type2 = second->type;
            p.poolBin = poolBin;
            p.deltaEta = first->eta - second->eta;
            p.deltaPhi = wrapPhi(first->phi - second->phi);
            p.deltaY = first->y - second->y;

            // Entries carry a single flavour each, so exactly one pair-type bit is set
            // (D0 always comes first, so DbarD cannot occur)
            if (first->flavour > 0 && second->flavour > 0) SETBIT(p.pairType, DD);
            else if (first->flavour < 0 && second->flavour < 0) SETBIT(p.pairType, DbarDbar);
            else SETBIT(p.pairType, DDbar);

            _pairs.push_back(p);
        }
    }
}

void MESelector::buildMixedPairs(int mixDepth) {
    _pairs.clear();

    // poolBin -> event -> candidates. An event is identified by (DF, timestamp, collision index).
    using EventKey = std::tuple<int, Long64_t, int>;
    std::map<int, std::map<EventKey, std::vector<const MECandidates*>>> byPool;
    for (const auto& c : _selectedEntries) {
        byPool[c.poolBin][{c.dfIndex, c.timestamp, c.gIndexCol}].push_back(&c);
    }

    for (const auto& [pool, events] : byPool) {
        std::vector<const std::vector<const MECandidates*>*> evs;
        evs.reserve(events.size());
        for (const auto& [k, v] : events) evs.push_back(&v);

        const size_t n = evs.size();
        if (n < 2) continue;
        const size_t depth = std::min<size_t>(mixDepth, n - 1);

        // Event i is mixed with the `depth` events that follow it (cyclically). For n > 2*depth every
        // unordered event pair then occurs exactly once; for small pools we remove repeats explicitly.
        const bool needDedup = n <= 2 * depth;
        std::set<std::pair<size_t, size_t>> done;

        for (size_t i = 0; i < n; ++i) {
            for (size_t off = 1; off <= depth; ++off) {
                const size_t j = (i + off) % n;
                if (needDedup && !done.insert({std::min(i, j), std::max(i, j)}).second) continue;
                fillPairs(*evs[i], *evs[j], pool);
            }
        }
    }
    std::cout << "Built " << _pairs.size() << " mixed pairs\n";
}

void MESelector::saveOutputTrees(const std::string& outputname) {
    TFile out(outputname.c_str(), "RECREATE");

    if (out.IsZombie()) {
        std::cerr << "Could not open " << outputname << std::endl;
        return;
    }

    TTree tree("pairs", "Mixed-event candidate pairs");

    MEPair p{};

    // Candidate 1
    tree.Branch("pt1",   &p.pt1,   "pt1/F");
    tree.Branch("eta1",  &p.eta1,  "eta1/F");
    tree.Branch("phi1",  &p.phi1,  "phi1/F");
    tree.Branch("m1",    &p.m1,    "m1/F");
    tree.Branch("y1",    &p.y1,    "y1/F");
    tree.Branch("type1", &p.type1, "type1/b");

    // Candidate 2
    tree.Branch("pt2",   &p.pt2,   "pt2/F");
    tree.Branch("eta2",  &p.eta2,  "eta2/F");
    tree.Branch("phi2",  &p.phi2,  "phi2/F");
    tree.Branch("m2",    &p.m2,    "m2/F");
    tree.Branch("y2",    &p.y2,    "y2/F");
    tree.Branch("type2", &p.type2, "type2/b");

    tree.Branch("pairType", &p.pairType, "pairType/b");
    tree.Branch("poolBin",  &p.poolBin,  "poolBin/I");

    // Pair-level quantities (nominal D0 mass for the two four-vectors)
    double pairMass = 0.0;
    double pairPt = 0.0;
    tree.Branch("pairMass", &pairMass, "pairMass/D");
    tree.Branch("pairPt",   &pairPt,   "pairPt/D");

    // Angular correlations (float, matching MEPair)
    tree.Branch("deltaEta", &p.deltaEta, "deltaEta/F");
    tree.Branch("deltaPhi", &p.deltaPhi, "deltaPhi/F");
    tree.Branch("deltaY",   &p.deltaY,   "deltaY/F");

    for (const auto& pair : _pairs) {
        p = pair;

        ROOT::Math::PtEtaPhiMVector v1(p.pt1, p.eta1, p.phi1, kPdgMassD0);
        ROOT::Math::PtEtaPhiMVector v2(p.pt2, p.eta2, p.phi2, kPdgMassD0);
        const auto vPair = v1 + v2;
        pairMass = vPair.M();
        pairPt   = vPair.Pt();

        tree.Fill();
    }

    out.cd();
    tree.Write("", TObject::kOverwrite);
    out.Close();

    std::cout << "Saved " << tree.GetEntries()
              << " mixed-event pairs to " << outputname << std::endl;
}
