// Class to extract the s-plot distributions from the fit results of the previous step
// First version: using raw distributions without reflections.
// Optional: efficiency-corrected distributions (setUseEfficiency) and (pT1, pT2)-differential 2D histograms (setPtBins).

#include "SPlotter.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <functional>
#include <map>

#include "TMath.h"
#include "TString.h"
#include "RooAddPdf.h"
#include "RooDataSet.h"
#include "RooRealVar.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooStats/SPlot.h"

namespace {
const std::vector<std::pair<std::string, std::string>> kSpecies = {
    {"nSgnSgn", "SgnSgn"}, {"nSgnBkg", "SgnBkg"},
    {"nBkgSgn", "BkgSgn"}, {"nBkgBkg", "BkgBkg"}};

double foldedDeltaPhi(double a, double b) {          // |Δφ| folded into [0, π]
    double d = std::fabs(a - b);
    while (d > TMath::TwoPi()) d -= TMath::TwoPi();
    return d > TMath::Pi() ? TMath::TwoPi() - d : d;
}

double deltaPhiCorrelations(double a, double b) {              // (a - b) wrapped into [-π/2, 3π/2)
    const double lo = -TMath::PiOver2();
    double d = std::fmod(a - b - lo, TMath::TwoPi());
    if (d < 0) d += TMath::TwoPi();
    return d + lo;
}

using Fn = std::function<double(const RooArgSet&)>;
const std::map<std::string, Fn>& derived() {
    static const std::map<std::string, Fn> m = {
        {"deltaY",               [](const RooArgSet& r) { return r.getRealValue("y1") - r.getRealValue("y2"); }},
        {"deltaEta",             [](const RooArgSet& r) { return r.getRealValue("eta1") - r.getRealValue("eta2"); }},
        {"deltaPhi",             [](const RooArgSet& r) { return foldedDeltaPhi(r.getRealValue("phi1"), r.getRealValue("phi2")); }},
        {"deltaPhiCorrelations", [](const RooArgSet& r) { return deltaPhiCorrelations(r.getRealValue("phi1"), r.getRealValue("phi2")); }},
        {"xJ",                   [](const RooArgSet& r) {
            double a = r.getRealValue("pt1"), b = r.getRealValue("pt2");
            return std::min(a, b) / std::max(a, b); }},
    };
    return m;
}
double valueOf(const std::string& name, const RooArgSet& r) {
    auto it = derived().find(name);
    return it != derived().end() ? it->second(r) : r.getRealValue(name.c_str());
}
bool isKnown(const std::string& name, const RooArgSet& r) {
    return derived().count(name) || r.find(name.c_str());
}

// Candidate-pT bin of pt; same rule as MESWeights::findBin (last bin includes its upper edge). -1 if outside.
int ptBin(const std::vector<double>& e, double pt) {
    if (pt < e.front() || pt > e.back()) return -1;
    int i = (int)(std::upper_bound(e.begin(), e.end(), pt) - e.begin()) - 1;
    return std::min(i, (int)e.size() - 2);
}
} // namespace

SPlotter::SPlotter(const std::string& f) {
    _file.reset(TFile::Open(f.c_str(), "READ"));
    if (!_file || _file->IsZombie()) { std::cerr << "Cannot open " << f << "\n"; return; }
    _ws = dynamic_cast<RooWorkspace*>(_file->Get("w"));
    if (!_ws) std::cerr << "No workspace 'w' in " << f << "\n";
}

void SPlotter::addVariable(const std::string& n, int nb, double lo, double hi) {
    _vars.push_back({n, nb, lo, hi});
}

void SPlotter::addVariable2D(const std::string& nx, int nbx, double lox, double hix,
                             const std::string& ny, int nby, double loy, double hiy) {
    _vars2D.push_back({nx, nbx, lox, hix, ny, nby, loy, hiy});
}

bool SPlotter::run(const std::string& tag) {
    if (!_ws) return false;
    auto* data = dynamic_cast<RooDataSet*>(_ws->data((tag + "Data").c_str()));
    auto* pdf  = dynamic_cast<RooAddPdf*>(_ws->pdf("model"));
    if (!data || !pdf) { std::cerr << "Missing " << tag << "Data or model\n"; return false; }
    data->get()->Print();

    const bool weighted = data->isWeighted();
    if (weighted && !_useEff) {
        std::cerr << "Dataset is weighted (efficiency map used in the fit): "
                     "call setUseEfficiency(true) or rerun the fit without the efficiency map\n";
        return false;
    }
    if (!weighted && _useEff) {
        std::cerr << "Efficiency correction requested but " << tag << "Data has no weights\n";
        return false;
    }
    if (pdf->pdfList().getSize() != (int)kSpecies.size()) {
        std::cerr << "Model has " << pdf->pdfList().getSize()
                  << " components, expected 4: rerun the fit without reflections\n";
        return false;
    }
    if (!_ws->loadSnapshot((tag + "Params").c_str())) { std::cerr << "No snapshot for " << tag << "\n"; return false; }

    RooArgList yields;
    for (const auto& s : kSpecies) yields.add(*_ws->var(s.first.c_str()));

    // Efficiency-corrected yields from the weighted fit (kept for the final comparison)
    std::vector<double> corrYield(kSpecies.size());
    for (size_t k = 0; k < kSpecies.size(); ++k) corrYield[k] = _ws->var(kSpecies[k].first.c_str())->getVal();

    // Per-pair efficiency weight (1 if not used) and an unweighted copy of the data for the sPlot
    const int nEv = data->numEntries();
    std::vector<double> effW(nEv, 1.);
    std::unique_ptr<RooDataSet> plain;
    RooDataSet* fitData = data;
    if (_useEff) {
        plain = std::make_unique<RooDataSet>("plainData", "unweighted", *data->get());
        for (int i = 0; i < nEv; ++i) {
            const RooArgSet* r = data->get(i);
            effW[i] = data->weight();
            plain->add(*r);
        }
        fitData = plain.get();
    }

    // Freeze everything except the four yields
    std::unique_ptr<RooArgSet> pars(pdf->getParameters(*fitData));
    for (RooAbsArg* a : *pars)
        if (auto* v = dynamic_cast<RooRealVar*>(a))
            if (!yields.find(v->GetName())) v->setConstant(true);

    // The sWeights need yields consistent with the unweighted events: refit only the yields
    if (_useEff) {
        const double scale = nEv / data->sumEntries();
        for (const auto& s : kSpecies) { auto* v = _ws->var(s.first.c_str()); v->setVal(v->getVal() * scale); }
        pdf->fitTo(*fitData, RooFit::Extended(true), RooFit::PrintLevel(-1));
    }

    RooStats::SPlot splot("splot", "sPlot", *fitData, pdf, yields);
    RooDataSet* sd = splot.GetSDataSet();   // same row order as fitData, hence as effW

    // Sanity checks
    std::vector<double> sumSw(kSpecies.size(), 0.), sumSwEff(kSpecies.size(), 0.);
    double maxDev = 0.;
    for (int i = 0; i < sd->numEntries(); ++i) {
        const RooArgSet* r = sd->get(i);
        double tot = 0.;
        for (size_t k = 0; k < kSpecies.size(); ++k) {
            double sw = r->getRealValue((kSpecies[k].first + "_sw").c_str());
            sumSw[k] += sw; sumSwEff[k] += sw * effW[i]; tot += sw;
        }
        maxDev = std::max(maxDev, std::fabs(tot - 1.));
    }
    std::cout << "\n[" << tag << "] sPlot checks (max |sum_species sw - 1| = " << maxDev << ")\n";
    for (size_t k = 0; k < kSpecies.size(); ++k) {
        std::cout << "  " << kSpecies[k].second << ": sum sw = " << sumSw[k]
                  << "  fitted yield = " << _ws->var(kSpecies[k].first.c_str())->getVal();
        if (_useEff)
            std::cout << "  | sum sw/eff = " << sumSwEff[k] << "  weighted-fit yield = " << corrYield[k];
        std::cout << "\n";
    }

    const std::string ytitle = _useEff ? "efficiency-corrected sWeighted entries" : "sWeighted entries";

    // Fill raw sWeighted histograms
    for (const SPlotVar& v : _vars) {
        if (!isKnown(v.name, *sd->get(0))) { std::cerr << "Variable " << v.name << " not available, skipped\n"; continue; }
        std::vector<TH1D*> hs;
        for (const auto& s : kSpecies) {
            auto h = std::make_unique<TH1D>(("h_" + tag + "_" + v.name + "_" + s.second).c_str(),
                                            (tag + " " + s.second + ";" + v.name + ";" + ytitle).c_str(),
                                            v.nBins, v.min, v.max);
            h->Sumw2();
            h->SetDirectory(nullptr);
            hs.push_back(h.get());
            _histos.push_back(std::move(h));
        }
        for (int i = 0; i < sd->numEntries(); ++i) {
            const RooArgSet* r = sd->get(i);
            double x = valueOf(v.name, *r);
            for (size_t k = 0; k < kSpecies.size(); ++k)
                hs[k]->Fill(x, effW[i] * r->getRealValue((kSpecies[k].first + "_sw").c_str()));
        }
    }

    // Fill raw sWeighted 2D histograms: integrated, plus (pT1 bin, pT2 bin)-differential if pT edges are set
    const bool diff = _ptEdges.size() > 1;
    const int nb = diff ? (int)_ptEdges.size() - 1 : 0;
    if (diff && !_vars2D.empty() && (!isKnown("pt1", *sd->get(0)) || !isKnown("pt2", *sd->get(0)))) {
        std::cerr << "pt1/pt2 not available: cannot make (pT1, pT2)-differential histograms\n";
        return false;
    }
    for (const SPlotVar2D& v : _vars2D) {
        const RooArgSet& first = *sd->get(0);
        if (!isKnown(v.nameX, first) || !isKnown(v.nameY, first)) {
            std::cerr << "Variables " << v.nameX << " / " << v.nameY << " not available, skipped\n";
            continue;
        }
        auto make = [&](const std::string& name, const std::string& title) {
            auto h = std::make_unique<TH2D>(name.c_str(), title.c_str(),
                                            v.nBinsX, v.minX, v.maxX, v.nBinsY, v.minY, v.maxY);
            h->Sumw2();
            h->SetDirectory(nullptr);
            TH2D* p = h.get();
            _histos2D.push_back(std::move(h));
            return p;
        };
        const std::string base = "h2_" + tag + "_" + v.nameX + "_" + v.nameY + "_";
        const std::string axes = ";" + v.nameX + ";" + v.nameY + ";" + ytitle;

        std::vector<TH2D*> hs;                                          // integrated, per species
        std::vector<std::vector<std::vector<TH2D*>>> hd(                // [species][pT1 bin][pT2 bin]
            kSpecies.size(), std::vector<std::vector<TH2D*>>(nb, std::vector<TH2D*>(nb, nullptr)));
        for (size_t k = 0; k < kSpecies.size(); ++k) {
            hs.push_back(make(base + kSpecies[k].second, tag + " " + kSpecies[k].second + axes));
            for (int a = 0; a < nb; ++a)
                for (int b = 0; b < nb; ++b)
                    hd[k][a][b] = make(
                        base + kSpecies[k].second + "_pt1_" + std::to_string(a) + "_pt2_" + std::to_string(b),
                        Form("%s %s, p_{T}^{1} [%g,%g), p_{T}^{2} [%g,%g)%s", tag.c_str(),
                             kSpecies[k].second.c_str(), _ptEdges[a], _ptEdges[a + 1],
                             _ptEdges[b], _ptEdges[b + 1], axes.c_str()));
        }
        for (int i = 0; i < sd->numEntries(); ++i) {
            const RooArgSet* r = sd->get(i);
            const double x = valueOf(v.nameX, *r);
            const double y = valueOf(v.nameY, *r);
            int a = -1, b = -1;
            if (diff) { a = ptBin(_ptEdges, valueOf("pt1", *r)); b = ptBin(_ptEdges, valueOf("pt2", *r)); }
            for (size_t k = 0; k < kSpecies.size(); ++k) {
                const double w = effW[i] * r->getRealValue((kSpecies[k].first + "_sw").c_str());
                hs[k]->Fill(x, y, w);
                if (a >= 0 && b >= 0) hd[k][a][b]->Fill(x, y, w);
            }
        }
    }
    return true;
}

void SPlotter::save(const std::string& outFile) {
    std::unique_ptr<TFile> out(TFile::Open(outFile.c_str(), "RECREATE"));
    for (auto& h : _histos) h->Write();
    for (auto& h : _histos2D) h->Write();
}
