// runSPlot.cxx
// Reads splot_config.json and, for every (mass window, pair-pt bin), runs sPlot on the fit
// results written by runFitter. Raw distributions by default; with "use_efficiency": true the
// distributions are efficiency-corrected (the fit files must come from a fit using the efficiency map).
// If "pt_bins" is set, 2D histograms are also filled per (pT1 bin, pT2 bin) of the candidates.

#include "SPlotter.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "RooMsgService.h"
#include "TSystem.h"

using namespace std;
using json = nlohmann::json;

namespace {

// Same naming conventions as runFitter.cxx
string fmtMass(double v) { return to_string(v).substr(0, 4); }
string fmtPt(double v)   { ostringstream ss; ss << (int)v; return ss.str(); }
string fmtEta(double v)  { return to_string(v).substr(0, 3); }

string binLabel(double mass_min, double mass_max, double eta, double pair_pt_min, double pair_pt_max, double pt_min, double pt_max) {
    return "mass_" + fmtMass(mass_min) + "_" + fmtMass(mass_max)
         + "_eta_"    + fmtEta(eta)
         + "_pairPt_" + fmtPt(pair_pt_min) + "_" + fmtPt(pair_pt_max)
         + "_candPt_" + fmtPt(pt_min) + "_" + fmtPt(pt_max);
}

bool runOneBin(const json& cfg, double mass_min, double mass_max, double pair_pt_min, double pair_pt_max, double pt_min, double pt_max) {
    const double eta   = cfg.at("eta").get<double>();
    const string bkg   = cfg.at("background").get<string>();
    const string sfx   = cfg.value("fit_suffix", string(""));   // e.g. "" or "_corrected"
    const string label = binLabel(mass_min, mass_max, eta, pair_pt_min, pair_pt_max, pt_min, pt_max);

    const string in_file = cfg.at("fit_results_dir").get<string>()
                         + "/fit_results_" + bkg + sfx + "_" + label + ".root";
    if (gSystem->AccessPathName(in_file.c_str())) {   // returns true if NOT accessible
        cerr << "   Skipped: fit results not found: " << in_file << endl;
        return false;
    }

    // Efficiency correction: explicit key, otherwise inferred from the fit-file suffix
    const bool useEff = cfg.value("use_efficiency", sfx == "_corrected");

    const string out_dir = cfg.at("output_dir").get<string>();
    gSystem->mkdir(out_dir.c_str(), true);
    const string out_file = out_dir + "/splot_" + (useEff ? "eff_" : "raw_") + bkg + sfx + "_" + label + ".root";

    SPlotter sp(in_file);
    sp.setUseEfficiency(useEff);
    // Candidate-pT bins for the (pT1, pT2)-differential 2D histograms (same list as the ME)
    if (cfg.contains("pt_bins")) sp.setPtBins(cfg.at("pt_bins").get<vector<double>>());

    for (const auto& v : cfg.at("variables"))
        sp.addVariable(v.at("name").get<string>(), v.at("bins").get<int>(),
                       v.at("min").get<double>(),  v.at("max").get<double>());

    // Optional 2D variables (key may be absent)
    if (cfg.contains("variables2D"))
        for (const auto& v : cfg.at("variables2D"))
            sp.addVariable2D(v.at("x").at("name").get<string>(), v.at("x").at("bins").get<int>(),
                             v.at("x").at("min").get<double>(),  v.at("x").at("max").get<double>(),
                             v.at("y").at("name").get<string>(), v.at("y").at("bins").get<int>(),
                             v.at("y").at("min").get<double>(),  v.at("y").at("max").get<double>());

    const bool okOS = sp.run("os");
    const bool okLS = sp.run("ls");
    if (!okOS && !okLS) {
        cerr << "   sPlot failed for both OS and LS, nothing saved" << endl;
        return false;
    }

    sp.save(out_file);
    cout << "   Output: " << out_file << endl;
    return true;
}

} // namespace

int runSPlot(int argc, char** argv) {
    cout << "SPlotter\n" << endl;
    RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);

    string config_path = "splot_config.json";
    if (argc > 1) config_path = argv[1];

    ifstream config_file(config_path);
    if (!config_file.is_open()) {
        cerr << ">> ERROR: Could not open " << config_path << endl;
        return 1;
    }

    try {
        json cfg;
        config_file >> cfg;

        vector<double> pair_pt_bins   = cfg.at("pair_pt_bins").get<vector<double>>();
        vector<double> pt_bins        = cfg.at("pt_bins").get<vector<double>>();
        vector<double> mass_mins      = cfg.at("mass_bins").at("min").get<vector<double>>();
        vector<double> mass_maxs      = cfg.at("mass_bins").at("max").get<vector<double>>();

        int nOk = 0, nTot = 0;
        for (double mass_min : mass_mins) {
            for (double mass_max : mass_maxs) {
                for (size_t i = 0; i + 1 < pair_pt_bins.size(); i++) {
                    for (size_t j = 0; j + 1 < pt_bins.size(); j++) {
                        cout << "\n>> mass [" << mass_min << ", " << mass_max << "]"
                             << "  pairPt [" << pair_pt_bins[i] << ", " << pair_pt_bins[i + 1]
                             << "  single Pt [" << pt_bins[j] << ", " << pt_bins[j + 1] << "]" << endl;
                        nTot++;
                        if (runOneBin(cfg, mass_min, mass_max, pair_pt_bins[i], pair_pt_bins[i + 1], pt_bins[j], pt_bins[j + 1])) nOk++;
                    }
                }
            }
        }

        cout << "\n=== sPlot finished: " << nOk << " / " << nTot << " bins ===" << endl;
        return (nOk == nTot) ? 0 : 1;
    } catch (const json::exception& e) {
        cerr << ">> ERROR in " << config_path << ": " << e.what() << endl;
        return 1;
    }
}
