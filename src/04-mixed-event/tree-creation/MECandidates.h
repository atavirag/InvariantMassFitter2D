#pragma once
#include <RtypesCore.h>
#include <Rtypes.h>

// Nominal D0 mass (GeV/c^2), shared by all translation units (ACLiC includes every .cxx in one dictionary)
inline constexpr double kPdgMassD0 = 1.86484;

// One candidate *hypothesis* read from DMesonInfoCand.
// A row selected as both D0 and D0bar is expanded by the reader into two entries
// (one per hypothesis); `type` keeps the full bitmap of the row (both Selected bits).
struct MECandidates {
    float pt, y, eta, phi;
    float m;            // invariant mass under the hypothesis given by `flavour`
    int flavour;        // +1: D0 hypothesis, -1: D0bar hypothesis
    Long64_t timestamp;
    int dfIndex;        // index of the DF_ directory (gIndexCol is only unique within a DF)
    int poolBin;
    int gIndexCol;
    UChar_t type;       // candidate-type bitmap written by the producer
    float weight = 1.;
};

enum CandidateType {
    SelectedD = 0, // This particle is selected as a D
    SelectedDbar,  // This particle is selected as a Dbar
    TrueD,         // This particle is a true D
    TrueDbar       // This particle is a true Dbar
};

enum PairTypeOfSelMassSel {
    DD = 0,   // D0-D0 pair
    DbarDbar, // D0bar-D0bar pair
    DDbar,    // D0-D0bar pair
    DbarD     // D0bar-D0 pair
};
