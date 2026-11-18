// METreeReader.cxx
#include "METreeReader.h"
#include "Math/Vector4D.h"
#include <TDirectory.h>
#include <TKey.h>
#include <TString.h>
#include <TTree.h>
#include <functional>
#include <iostream>
#include <tuple>

namespace {
// Calls `fn(tree, dfIndex)` for every DF_* directory containing the tree. Returns the number of DFs read.
int forEachTree(TFile* file, const std::string& treeName, const std::function<bool(TTree*, int)>& fn) {
    int dfIndex = 0;
    int nDfWithTree = 0;
    TIter next(file->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (!TString(key->GetName()).BeginsWith("DF_")) continue;
        auto* dir = dynamic_cast<TDirectory*>(key->ReadObj());
        if (!dir) continue;
        auto* tree = dynamic_cast<TTree*>(dir->Get(treeName.c_str()));
        if (tree) {
            const bool ok = fn(tree, dfIndex);
            ++nDfWithTree;
            if (!ok) {
                delete dir;
                return -1;
            }
        }
        ++dfIndex; // gIndexCol is only unique within a DF
        delete dir;
    }
    return nDfWithTree;
}
} // namespace

METreeReader::METreeReader(TFile* file, const std::string& treeName, bool legacy)
    : _file(file), _treeName(treeName), _legacy(legacy) {
    if (!_file || _file->IsZombie()) {
        std::cerr << "ERROR: input file not available!" << std::endl;
        _file = nullptr;
    }
}

std::vector<MECandidates> METreeReader::getAllEntries() {
    if (!_file) return {};
    return _legacy ? readLegacy() : readCurrent();
}

// ---------------------------------------------------------------------------
// Current table: one row per candidate, both masses, rapidity stored.
// ---------------------------------------------------------------------------
std::vector<MECandidates> METreeReader::readCurrent() {
    std::vector<MECandidates> entries;

    const int nDf = forEachTree(_file, _treeName, [&](TTree* tree, int dfIndex) {
        float pt, y, eta, phi, mD, mDbar;
        UChar_t type;
        int poolBin, gIndexCol;
        Long64_t timestamp;

        bool ok = true;
        auto bind = [&](const char* name, void* addr) {
            if (tree->SetBranchAddress(name, addr) < 0) {
                std::cerr << "ERROR: branch " << name << " not found in " << _treeName << std::endl;
                ok = false;
            }
        };
        bind("fPtD", &pt);
        bind("fYD", &y);
        bind("fEtaD", &eta);
        bind("fPhiD", &phi);
        bind("fMD", &mD);
        bind("fMDbarD", &mDbar);
        bind("fDType", &type);
        bind("fPoolBinD", &poolBin);
        bind("fGIndexColD", &gIndexCol);
        bind("fTimestampD", &timestamp);
        if (!ok) return false;

        const Long64_t n = tree->GetEntries();
        for (Long64_t i = 0; i < n; i++) {
            tree->GetEntry(i);
            if (poolBin < 0) continue; // outside the mixing binning

            auto make = [&](int flavour, float mass) {
                MECandidates c;
                c.pt = pt; c.y = y; c.eta = eta; c.phi = phi;
                c.m = mass;
                c.flavour = flavour;
                c.timestamp = timestamp;
                c.dfIndex = dfIndex;
                c.poolBin = poolBin;
                c.gIndexCol = gIndexCol;
                c.type = type;
                return c;
            };
            // One entry per selected hypothesis; the row's type bitmap keeps both bits for ambiguous candidates
            if (TESTBIT(type, SelectedD)) entries.push_back(make(+1, mD));
            if (TESTBIT(type, SelectedDbar)) entries.push_back(make(-1, mDbar));
        }
        return true;
    });

    if (nDf < 0) return {};
    std::cout << "Read " << entries.size() << " candidate hypotheses from " << nDf << " DFs\n";
    return entries;
}

// ---------------------------------------------------------------------------
// Legacy Cand1 table: one row per selected hypothesis (mass of that hypothesis), no y, no second mass.
// ---------------------------------------------------------------------------
std::vector<MECandidates> METreeReader::readLegacy() {
    std::vector<MECandidates> entries;
    Long64_t nAmbiguous = 0, nUnresolved = 0, nOutside = 0;

    const int nDf = forEachTree(_file, _treeName, [&](TTree* tree, int dfIndex) {
        float pt, eta, phi, m;
        UChar_t type;
        int poolBin, gIndexCol;
        Long64_t timestamp;

        bool ok = true;
        auto bind = [&](const char* name, void* addr) {
            if (tree->SetBranchAddress(name, addr) < 0) {
                std::cerr << "ERROR: branch " << name << " not found in " << _treeName << std::endl;
                ok = false;
            }
        };
        bind("fPtD", &pt);
        bind("fEtaD", &eta);
        bind("fPhiD", &phi);
        bind("fMD", &m);
        bind("fDType", &type);
        bind("fPoolBinD", &poolBin);
        bind("fGIndexColD", &gIndexCol);
        bind("fTimestampD", &timestamp);
        if (!ok) return false;

        // The old producer wrote the D0 row first and the D0bar row right after it for ambiguous candidates,
        // with identical kinematics and type. We use that order to recover the flavour of these rows.
        using Key = std::tuple<Long64_t, int, float, float, float, UChar_t>;
        Key lastKey{};
        int lastFlavour = 0; // flavour given to the previous row if it was ambiguous, else 0

        const Long64_t n = tree->GetEntries();
        for (Long64_t i = 0; i < n; i++) {
            tree->GetEntry(i);

            const bool isD = TESTBIT(type, SelectedD);
            const bool isDbar = TESTBIT(type, SelectedDbar);
            int flavour = 0;
            if (isD && !isDbar) {
                flavour = +1;
                lastFlavour = 0;
            } else if (isDbar && !isD) {
                flavour = -1;
                lastFlavour = 0;
            } else if (isD && isDbar) {
                ++nAmbiguous;
                const Key key{timestamp, gIndexCol, pt, eta, phi, type};
                flavour = (lastFlavour == +1 && key == lastKey) ? -1 : +1;
                lastFlavour = flavour;
                lastKey = key;
            } else {
                ++nUnresolved; // no Selected bit at all: should not happen
                lastFlavour = 0;
                continue;
            }
            if (poolBin < 0) { // old producer did not reject these
                ++nOutside;
                continue;
            }

            // No rapidity in the old table: computed with the nominal D0 mass, as HfHelper::yD0 does
            ROOT::Math::PtEtaPhiMVector v(pt, eta, phi, kPdgMassD0);

            MECandidates c;
            c.pt = pt; c.y = v.Rapidity(); c.eta = eta; c.phi = phi;
            c.m = m;
            c.flavour = flavour;
            c.timestamp = timestamp;
            c.dfIndex = dfIndex;
            c.poolBin = poolBin;
            c.gIndexCol = gIndexCol;
            c.type = type;
            entries.push_back(c);
        }
        return true;
    });

    if (nDf < 0) return {};
    std::cout << "[legacy] Read " << entries.size() << " candidate hypotheses from " << nDf << " DFs"
              << " (" << nAmbiguous << " ambiguous rows, " << nOutside << " skipped with poolBin < 0";
    if (nUnresolved) std::cout << ", " << nUnresolved << " rows without Selected bit";
    std::cout << ")\n";
    return entries;
}
