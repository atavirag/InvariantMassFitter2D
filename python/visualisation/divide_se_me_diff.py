#!/usr/bin/env python3
"""
divide_se_me_diff.py - pT-differential SE/ME correlation.

SE file: splot_*.root from SPlotter     (h2_<tag>_<key>_SgnSgn_pt1_<a>_pt2_<b>)
ME file: splot_me_*.root from MESPlotter (h2_me_<key>_SgnSgn_pt1_<a>_pt2_<b>_norm)

In every (pT1 bin, pT2 bin): SE / ME_norm, after masking bins where the ME is too small or too uncertain
(border effects). The pT-integrated correlation is the SUM of the per-bin ratios (acceptance-corrected pairs).

Usage:
  python divide_se_me_diff.py --se splot_eff_....root --me splot_me_....root --tag os \
        --key deltaEta_deltaPhiCorrelations --outdir figures/se_over_me [--xrange -1.2 1.2]
"""
import argparse
import os
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

AXIS_TITLES = {
    "deltaEta": "#Delta#eta",
    "deltaY": "#Delta#it{y}",
    "deltaPhi": "#Delta#varphi (rad)",
    "deltaPhiCorrelations": "#Delta#varphi (rad)",
}
TAG_LABELS = {"os": "OS (D^{0}#bar{D}^{0})", "ls": "LS (D^{0}D^{0} + #bar{D}^{0}#bar{D}^{0})"}
TAG_COLORS = {"os": ROOT.kAzure - 3, "ls": ROOT.kRed + 1}


def clone(f, name):
    h = f.Get(name)
    if not h:
        return None
    h = h.Clone(f"{name}_clone")
    h.SetDirectory(0)
    if h.GetSumw2N() == 0:
        h.Sumw2()
    return h


def same_binning(a, b):
    return all(abs(x - y) < 1e-9 for x, y in (
        (a.GetNbinsX(), b.GetNbinsX()), (a.GetNbinsY(), b.GetNbinsY()),
        (a.GetXaxis().GetXmin(), b.GetXaxis().GetXmin()), (a.GetXaxis().GetXmax(), b.GetXaxis().GetXmax()),
        (a.GetYaxis().GetXmin(), b.GetYaxis().GetXmin()), (a.GetYaxis().GetXmax(), b.GetYaxis().GetXmax())))


def mask_low_me(hists, hme, min_frac, max_relerr):
    """Zero every histogram in `hists` where the ME is too small or too uncertain."""
    ref = hme.GetMaximum()
    nmask = 0
    for ix in range(1, hme.GetNbinsX() + 1):
        for iy in range(1, hme.GetNbinsY() + 1):
            c, e = hme.GetBinContent(ix, iy), hme.GetBinError(ix, iy)
            bad = c <= min_frac * ref
            if max_relerr > 0 and c > 0 and e / c > max_relerr:
                bad = True
            if bad:
                for h in hists:
                    h.SetBinContent(ix, iy, 0.)
                    h.SetBinError(ix, iy, 0.)
                nmask += 1
    return nmask


def axis_titles(key):
    parts = key.split("_")
    return [AXIS_TITLES.get(p, p) for p in parts[:2]] if len(parts) == 2 else ["x", "y"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--se", required=True, help="SE sPlot file (SPlotter output)")
    ap.add_argument("--me", required=True, help="ME sPlot file (MESPlotter output, splot_me_*.root)")
    ap.add_argument("--tag", default="os", choices=["os", "ls"])
    ap.add_argument("--key", default="deltaEta_deltaPhiCorrelations", help="<x>_<y> of the 2D histograms")
    ap.add_argument("--outdir", default="figures/se_over_me")
    ap.add_argument("--me-min-frac", type=float, default=0.1,
                    help="mask bins where ME content < frac * max(ME) (default 0.1)")
    ap.add_argument("--max-relerr", type=float, default=0.3,
                    help="mask bins where the ME relative error exceeds this (default 0.3; <=0 disables)")
    ap.add_argument("--xrange", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                    help="restrict the displayed/projected first-axis range (e.g. --xrange -1.2 1.2)")
    args = ap.parse_args()

    fse, fme = ROOT.TFile.Open(args.se, "READ"), ROOT.TFile.Open(args.me, "READ")
    if not fse or fse.IsZombie() or not fme or fme.IsZombie():
        print("Cannot open input files")
        return 1
    os.makedirs(args.outdir, exist_ok=True)

    tag, key = args.tag, args.key
    nb = 0
    while fme.Get(f"h2_me_{key}_SgnSgn_pt1_{nb}_pt2_0_norm"):
        nb += 1
    print(f"{nb} candidate-pT bins found in the ME file")

    fout = ROOT.TFile.Open(os.path.join(args.outdir, f"se_over_me_diff_{tag}_{key}.root"), "RECREATE")
    total, nused = None, 0
    for a in range(nb):
        for b in range(nb):
            hse = clone(fse, f"h2_{tag}_{key}_SgnSgn_pt1_{a}_pt2_{b}")
            hme = clone(fme, f"h2_me_{key}_SgnSgn_pt1_{a}_pt2_{b}_norm")
            if hse is None or hme is None:
                print(f"  bin ({a},{b}): missing SE or ME histogram, skipped")
                continue
            if not same_binning(hse, hme):
                print(f"  bin ({a},{b}): SE and ME binning differ, skipped")
                continue
            ratio = hse.Clone(f"h2_{tag}_{key}_SEoverME_pt1_{a}_pt2_{b}")
            ratio.SetDirectory(0)
            ratio.Divide(hse, hme)          # bins with ME = 0 are set to 0
            nm = mask_low_me([ratio, hse, hme], hme, args.me_min_frac, args.max_relerr)
            print(f"  bin ({a},{b}): masked {nm}/{ratio.GetNbinsX() * ratio.GetNbinsY()}")
            fout.cd()
            ratio.Write()
            if total is None:
                total = ratio.Clone(f"h2_{tag}_{key}_SEoverME_sum")
                total.SetDirectory(0)
                total.Reset()
            total.Add(ratio)
            nused += 1

    if total is None:
        print("Nothing to sum")
        return 1
    print(f"Summed {nused} (pT1, pT2) bins")
    if args.xrange:
        total.GetXaxis().SetRangeUser(*args.xrange)
    fout.cd()
    total.Write()

    # Plots: LEGO of the summed correlation, and its two projections
    xt, yt = axis_titles(key)
    total.SetTitle("")
    total.GetXaxis().SetTitle(xt)
    total.GetYaxis().SetTitle(yt)
    total.GetZaxis().SetTitle("acceptance-corrected pairs")
    for ax, off in ((total.GetXaxis(), 1.8), (total.GetYaxis(), 1.8), (total.GetZaxis(), 1.4)):
        ax.SetTitleOffset(off)
        ax.SetTitleSize(0.04)
        ax.SetLabelSize(0.035)
    total.SetFillColor(TAG_COLORS[tag])
    total.SetLineColor(ROOT.kBlack)

    c = ROOT.TCanvas("c_lego", "", 900, 750)
    c.SetLeftMargin(0.14); c.SetRightMargin(0.06); c.SetTopMargin(0.08); c.SetBottomMargin(0.14)
    c.SetTheta(25); c.SetPhi(-125)
    total.Draw("LEGO2")
    lt = ROOT.TLatex()
    lt.SetNDC()
    lt.SetTextSize(0.045)
    lt.DrawLatex(0.14, 0.94, f"{TAG_LABELS[tag]}: sig-sig SE/ME, sum over p_{{T}} bins")
    c.SaveAs(os.path.join(args.outdir, f"{key}_SEoverME_sum_{tag}.pdf"))

    cp = ROOT.TCanvas("c_proj", "", 1400, 600)
    cp.Divide(2, 1)
    keep = []
    for i, (name, axis, title) in enumerate((("px", "X", xt), ("py", "Y", yt)), start=1):
        pad = cp.cd(i)
        pad.SetLeftMargin(0.14)
        pad.SetTicks()
        pad.SetGrid()
        p = getattr(total, f"Projection{axis}")(f"{name}_{tag}_{key}")
        p.SetTitle("")
        p.GetXaxis().SetTitle(title)
        p.GetYaxis().SetTitle("acceptance-corrected pairs")
        p.GetYaxis().SetTitleOffset(1.5)
        p.SetLineColor(TAG_COLORS[tag])
        p.SetMarkerColor(TAG_COLORS[tag])
        p.SetMarkerStyle(20)
        p.SetLineWidth(2)
        p.Draw("E1")
        fout.cd()
        p.Write()
        keep.append(p)
    cp.SaveAs(os.path.join(args.outdir, f"{key}_SEoverME_sum_proj_{tag}.pdf"))
    fout.Close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
