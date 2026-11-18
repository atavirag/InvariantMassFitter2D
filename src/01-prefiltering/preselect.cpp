#include "TreeReader.h"
#include "TreeSelector.h"
#include <TFile.h>
#include <TKey.h>
#include <TChain.h>
#include <TString.h>
#include <TDirectory.h>
#include <TChainElement.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

int preselect() {

    // --- Load config ---
    ifstream config_file("preselect_config.json");
    if (!config_file.is_open()) {
        cout << ">> ERROR: Could not open preselect_config.json" << endl;
        return 1;
    }
    json config;
    config_file >> config;

    string input_file = config["input_file"];
    string tree_name  = config["tree_name"];
    string output_dir = config["output_dir"];

    // Fixed parameters
    double eta_min   = config["fixed"]["eta_min"];
    double eta_max   = config["fixed"]["eta_max"];
    bool   remove_ambiguous = config["fixed"]["remove_ambiguous"];

    vector<double> mass_mins = config["mass_bins"]["min"].get<vector<double>>();
    vector<double> mass_maxs = config["mass_bins"]["max"].get<vector<double>>();

    // --- Open input file ---
    TFile* file = TFile::Open(input_file.c_str(), "read");
    if (!file || file->IsZombie()) {
        cout << ">> ERROR: Could not open file: " << input_file << endl;
        return 1;
    }

    // --- Chain the tree of every DF_* folder ---
    TChain chain(tree_name.c_str());
    cout << ">> Total entries: " << chain.GetEntries() << endl;   // also loads all trees
    TIter it(chain.GetListOfFiles());
    while (auto* el = static_cast<TChainElement*>(it()))
        cout << "   " << el->GetName() << ": " << el->GetEntries() << endl;
    int nDfWithTree = 0;
    TIter next(file->GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) {
        if (!TString(key->GetName()).BeginsWith("DF_")) continue;
        auto* dir = dynamic_cast<TDirectory*>(key->ReadObj());
        if (!dir) continue;
        const bool hasTree = dir->GetListOfKeys()->FindObject(tree_name.c_str()) != nullptr;
        delete dir;
        if (!hasTree) continue;   // DF without pairs
        chain.Add((input_file + "/" + key->GetName() + "/" + tree_name).c_str());
        ++nDfWithTree;
    }
    file->Close();

    if (nDfWithTree == 0) {
        cout << ">> ERROR: Tree '" << tree_name << "' not found in any DF_* folder" << endl;
        return 1;
    }
    cout << ">> Chained " << nDfWithTree << " DFs, " << chain.GetEntries() << " entries" << endl;

    TreeReader reader(&chain);
    auto rawEntries = reader.getAllEntries();
    reader.countPairEntries();

    // --- Loop over all combinations of mass min and max ---
    vector<double> binsPair = config["pair_pt_bins"].get<vector<double>>();
    vector<double> binsCand = config["cand_pt_bins"].get<vector<double>>();

    // Format labels for output filenames
    auto fmt = [](double v) {
        ostringstream ss;
        ss << (int)v;
        return ss.str();
    };

    for (double mass_min : mass_mins) {
        for (double mass_max : mass_maxs) {

            cout << "\n>> Mass window: [" << mass_min << ", " << mass_max << "]" << endl;

            // --- Loop over pt bins ---
            for (size_t i = 0; i + 1 < binsPair.size(); i++) {
                double pair_pt_min = binsPair[i];
                double pair_pt_max = binsPair[i + 1];
                for (size_t j = 0; j + 1 < binsCand.size(); j++) {
                    double pt_min = binsCand[j];
                    double pt_max = binsCand[j + 1];

                    string pair_pt_label = fmt(pair_pt_min) + "_" + fmt(pair_pt_max);
                    string pt_label      = fmt(pt_min) + "_" + fmt(pt_max);
                    string mass_label    = to_string(mass_min).substr(0, 4) + "_" + to_string(mass_max).substr(0, 4);
                    string eta_label     = to_string(eta_max).substr(0, 3);

                    string output_os = output_dir + "/OS_pairs_mass_" + mass_label + "_eta_" + eta_label + "_pairPt_" + pair_pt_label + "_candPt_" + pt_label + ".root";
                    string output_ls = output_dir + "/LS_pairs_mass_" + mass_label + "_eta_" + eta_label + "_pairPt_" + pair_pt_label + "_candPt_" + pt_label + ".root";

                    cout << "   >> pairPt [" << pair_pt_min << ", " << pair_pt_max << "]" << endl;
                    cout << "      candPt [" << pt_min << ", " << pt_max << "]" << endl;
                    cout << "      OS -> " << output_os << endl;
                    cout << "      LS -> " << output_ls << endl;

                    TreeSelector selector(rawEntries);
                    selector.applyCuts(pt_min, pt_max, eta_min, eta_max, remove_ambiguous);
                    selector.applyPairPtCut(pair_pt_min, pair_pt_max);
                    selector.applyMassCutsAndDuplicate(mass_min, mass_max);
                    selector.saveTreesOSvsLS(output_os.c_str(), output_ls.c_str());
                }  // end cand pt bin loop
            }  // end pair pt bin loop
        }  // end mass_max loop
    }  // end mass_min loop

    cout << "\n>> Done! All bins processed." << endl;
    return 0;
}
