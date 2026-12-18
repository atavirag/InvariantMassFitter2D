#include "TreeReader.h"
#include "TreeSelector.h"
#include <TFile.h>
#include <TKey.h>
#include <TChain.h>
#include <TTree.h>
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

    // --- Optional pT-dependent ML cuts ---
    MLCutConfig mlCfg;
    string ml_tree_name;   // separate ML tree (optional)
    if (config["fixed"].contains("ml_cuts") && config["fixed"]["ml_cuts"].value("enabled", false)) {
        const json& m = config["fixed"]["ml_cuts"];
        mlCfg.enabled = true;
        ml_tree_name = m.value("tree_name", "O2d0pairml");   // empty = scores live in the pair tree
        if (ml_tree_name == tree_name) ml_tree_name = "";
        mlCfg.ptBins = m["pt_bins"].get<vector<double>>();
        const char* names[NMLClasses] = {"bkg", "nonprompt", "prompt"};
        for (auto& kv : m["classes"].items()) {
            bool known = false;
            for (int c = 0; c < NMLClasses; c++) known |= (kv.key() == names[c]);
            if (!known) {
                cout << ">> ERROR: unknown ml_cuts class '" << kv.key() << "' (allowed: bkg, nonprompt, prompt)" << endl;
                return 1;
            }
        }
        for (int c = 0; c < NMLClasses; c++) {
            const json& cj = m["classes"].value(names[c], json::object());
            if (cj.contains("min")) mlCfg.minCut[c] = cj["min"].get<vector<double>>();
            if (cj.contains("max")) mlCfg.maxCut[c] = cj["max"].get<vector<double>>();
            size_t nb = mlCfg.ptBins.size() - 1;
            if ((!mlCfg.minCut[c].empty() && mlCfg.minCut[c].size() != nb) ||
                (!mlCfg.maxCut[c].empty() && mlCfg.maxCut[c].size() != nb)) {
                cout << ">> ERROR: ml_cuts." << names[c] << " min/max must have " << nb << " entries (one per pt bin)" << endl;
                return 1;
            }
        }
        for (int c = 0; c < NMLClasses; c++) {
            auto pr = [](const vector<double>& v) { ostringstream s; for (double x : v) s << x << " "; return v.empty() ? string("(no cut)") : s.str(); };
            cout << "   ML " << names[c] << ": min " << pr(mlCfg.minCut[c]) << "| max " << pr(mlCfg.maxCut[c]) << endl;
        }
        cout << ">> ML cuts enabled in " << mlCfg.ptBins.size() - 1 << " candidate-pT bins" << endl;
    }

    // --- Open input file ---
    TFile* file = TFile::Open(input_file.c_str(), "read");
    if (!file || file->IsZombie()) {
        cout << ">> ERROR: Could not open file: " << input_file << endl;
        return 1;
    }

    // --- Chain the tree of every DF_* folder ---
    TChain chain(tree_name.c_str());
    TChain mlChain(ml_tree_name.empty() ? "unused" : ml_tree_name.c_str());
    const bool separateML = mlCfg.enabled && !ml_tree_name.empty();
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
        if (hasTree && separateML) {
            // The ML tree must exist in this DF and be row-aligned with the pair tree
            auto* tPair = dynamic_cast<TTree*>(dir->Get(tree_name.c_str()));
            auto* tML   = dynamic_cast<TTree*>(dir->Get(ml_tree_name.c_str()));
            if (!tML || tML->GetEntries() != tPair->GetEntries()) {
                cout << ">> ERROR: " << key->GetName() << ": ML tree '" << ml_tree_name << "' "
                     << (tML ? "has " + to_string(tML->GetEntries()) + " entries vs " + to_string(tPair->GetEntries()) + " in '" + tree_name + "'"
                             : string("not found")) << endl;
                delete dir; file->Close();
                return 1;
            }
            mlChain.Add((input_file + "/" + key->GetName() + "/" + ml_tree_name).c_str());
        }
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
    if (separateML) {
        chain.AddFriend(&mlChain);   // ML branches become readable through the pair chain
        cout << ">> ML scores read from friend tree '" << ml_tree_name << "' (" << mlChain.GetEntries() << " entries)" << endl;
    }
    cout << ">> Chained " << nDfWithTree << " DFs, " << chain.GetEntries() << " entries" << endl;

    TreeReader reader(&chain, &mlCfg);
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
                    selector.applyMLCuts(mlCfg);   // needs the single pair type set by the duplication
                    selector.saveTreesOSvsLS(output_os.c_str(), output_ls.c_str());
                }  // end cand pt bin loop
            }  // end pair pt bin loop
        }  // end mass_max loop
    }  // end mass_min loop

    cout << "\n>> Done! All bins processed." << endl;
    return 0;
}