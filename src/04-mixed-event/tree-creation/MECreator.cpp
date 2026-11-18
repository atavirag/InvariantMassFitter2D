#include "METreeReader.h"
#include "MESelector.h"
#include <TFile.h>
#include <iostream>
#include <fstream>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

int MECreator() {

    // --- Load config ---
    ifstream config_file("tree_creator_config.json");
    if (!config_file.is_open()) {
        cout << ">> ERROR: Could not open tree_creator_config.json" << endl;
        return 1;
    }
    json config;
    config_file >> config;

    string input_file = config["input_file"];
    // "legacy_cand1": true -> read only the OLD Cand1 tree (tree_name_cand1 is accepted as tree_name)
    bool legacy = config.value("legacy_cand1", false);
    string tree_name = config.contains("tree_name") ? config["tree_name"].get<string>()
                                                    : config["tree_name_cand1"].get<string>();
    string output_dir = config["output_dir"];

    // Fixed parameters
    double pt_min    = config["fixed"]["pt_min"];
    double pt_max    = config["fixed"]["pt_max"];
    double eta_min   = config["fixed"]["eta_min"];
    double eta_max   = config["fixed"]["eta_max"];
    bool   remove_ambiguous = config["fixed"]["remove_ambiguous"];
    int    mix_depth = config["fixed"].value("mix_depth", 10);

    vector<double> mass_mins = config["mass_bins"]["min"].get<vector<double>>();
    vector<double> mass_maxs = config["mass_bins"]["max"].get<vector<double>>();

    // --- Open input file and read all DFs once ---
    TFile* file = TFile::Open(input_file.c_str(), "read");
    if (!file || file->IsZombie()) {
        cout << ">> ERROR: Could not open file: " << input_file << endl;
        return 1;
    }

    METreeReader meTreeReader(file, tree_name, legacy);
    auto rawEntries = meTreeReader.getAllEntries();
    if (rawEntries.empty()) {
        cout << ">> ERROR: no candidates read (check tree_name '" << tree_name << "')" << endl;
        return 1;
    }

    // --- Loop over all combinations of mass min and max ---
    for (double mass_min : mass_mins) {
        for (double mass_max : mass_maxs) {

            cout << "\n>> Mass window: [" << mass_min << ", " << mass_max << "]" << endl;

            string mass_label = to_string(mass_min).substr(0, 4) + "_" + to_string(mass_max).substr(0, 4);
            string eta_label  = to_string(eta_max).substr(0, 3);
            string pt_label   = to_string(int(pt_min)) + "_" + to_string(int(pt_max));

            string outputname = output_dir + "/me_tree_" + mass_label + "_eta_" + eta_label + "_" + pt_label + ".root";
            cout << "      Saved as -> " << outputname << endl;

            MESelector selector(rawEntries);
            selector.applyCuts(pt_min, pt_max, eta_min, eta_max, mass_min, mass_max, remove_ambiguous);
            selector.buildMixedPairs(mix_depth);
            selector.saveOutputTrees(outputname);

        }  // end mass_max loop
    }  // end mass_min loop

    file->Close();
    cout << "\n>> Done! All bins processed." << endl;
    return 0;
}
