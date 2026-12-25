// Compton kenari analizi (511 ve 1275 keV)
// Kullanim (build/ klasorunde):
//   root -l -b -q '../analyze_compton.C("SiPM_Output_f1M_1mm.root","_1M_1mm")'
// Yontem: kalibre edilmis olay-basi toplam enerji spektrumunda Compton basamagina
//   f(E) = (A + s*(E-Ec)) * 0.5*erfc((E-Ec)/(sqrt2*sigma)) + B
// uydurulur. Ec = kenar konumu. Ek olarak yumusatilmis spektrumda "yari yukseklik"
// noktasi ve fit araligi degistirilerek sistematik yayilim hesaplanir.

#include <cstdio>
#include <cmath>
#include <map>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"

static double meanRange(TH1D* h, double a, double b) {
    int b1 = h->FindBin(a), b2 = h->FindBin(b);
    double s = 0; int n = 0;
    for (int i = b1; i <= b2; i++) { s += h->GetBinContent(i); n++; }
    return n ? s / n : 0.0;
}

// Yumusatilmis spektrumda ust seviye ile alt seviyenin ortasindan gecen ilk nokta
static double halfHeight(TH1D* h, double xlo, double xhi, double yHigh, double yLow) {
    double mid = 0.5 * (yHigh + yLow);
    int b1 = h->FindBin(xlo), b2 = h->FindBin(xhi);
    for (int b = b1; b < b2; b++) {
        double y1 = h->GetBinContent(b), y2 = h->GetBinContent(b + 1);
        if (y1 >= mid && y2 < mid) {
            double x1 = h->GetBinCenter(b), x2 = h->GetBinCenter(b + 1);
            return x1 + (y1 - mid) / (y1 - y2) * (x2 - x1);
        }
    }
    return -1.0;
}

static TF1* makeEdge(const char* name, double lo, double hi, double plateau, double base,
                     double Eth, double sigGuess) {
    TF1* fe = new TF1(name,
        "([0]+[4]*(x-[1]))*0.5*TMath::Erfc((x-[1])/(TMath::Sqrt2()*[2]))+[3]", lo, hi);
    fe->SetParameters(plateau - base, Eth, sigGuess, base, 0.0);
    fe->SetParLimits(1, Eth - 80, Eth + 80);
    fe->SetParLimits(2, 5, 150);
    return fe;
}

static void fitEdge(TH1D* h, const char* name, double Eth, double lo, double hi,
                    double pl1, double pl2, double bs1, double bs2, double sigGuess, int color) {
    double plateau = meanRange(h, pl1, pl2);
    double base    = meanRange(h, bs1, bs2);

    // Ana fit (histogramda cizilir)
    TF1* fe = makeEdge(Form("fe_%s", name), lo, hi, plateau, base, Eth, sigGuess);
    fe->SetLineColor(color); fe->SetLineWidth(3);
    h->Fit(fe, "RQ+");
    double Ec = fe->GetParameter(1), dEc = fe->GetParError(1), sg = fe->GetParameter(2);
    double chi2 = fe->GetChisquare(); int ndf = fe->GetNDF();

    // Sistematik: fit araliginin uclarini +-20 keV oynat
    double mn = Ec, mx = Ec;
    double dl[2] = {-20, 20}, dh[2] = {-20, 20};
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
        TF1 ft("ft", "([0]+[4]*(x-[1]))*0.5*TMath::Erfc((x-[1])/(TMath::Sqrt2()*[2]))+[3]", lo + dl[i], hi + dh[j]);
        ft.SetParameters(plateau - base, Eth, sigGuess, base, 0.0);
        ft.SetParLimits(1, Eth - 80, Eth + 80);
        ft.SetParLimits(2, 5, 150);
        h->Fit(&ft, "RQN");
        double e = ft.GetParameter(1);
        mn = std::min(mn, e); mx = std::max(mx, e);
    }

    // Yari yukseklik (yumusatilmis kopya)
    TH1D* hs = (TH1D*)h->Clone(Form("hs_%s", name));
    hs->Smooth(2);
    double xh = halfHeight(hs, Eth - 80, Eth + 80, plateau, base);

    printf("\n=== %s Compton kenari ===\n", name);
    printf("  Teori               : %.1f keV\n", Eth);
    printf("  Erf-fit (Ec)        : %.1f +- %.1f (istatistik) keV, fit araligi kaydirilinca %.1f..%.1f\n",
           Ec, dEc, mn, mx);
    printf("  Fark (fit - teori)  : %+.1f keV (%+.1f%%)\n", Ec - Eth, 100.0 * (Ec - Eth) / Eth);
    printf("  Kenar genisligi sig : %.1f keV\n", sg);
    printf("  Yari yukseklik      : %.1f keV\n", xh);
    printf("  chi2/ndf            : %.1f/%d\n", chi2, ndf);
    printf("  Plato ~ %.1f, taban ~ %.1f (sayim/bin)\n", plateau, base);
}

void analyze_compton(const char* fname = "SiPM_Output.root", const char* tag = "") {
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) { printf("Dosya acilamadi: %s\n", fname); return; }
    TTree* t = (TTree*)f->Get("Hits");
    int ev, pix; double edep;
    t->SetBranchAddress("EventID", &ev);
    t->SetBranchAddress("PixelID", &pix);
    t->SetBranchAddress("Edep", &edep);

    // 1. Olay basina ham toplam (keV, optik)
    std::map<int, double> raw;
    Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        if (edep > 0) raw[ev] += edep * 1000.0;
    }

    // 2. Kalibrasyon: analyze_v2.C ile ayni yontem (511 piki)
    std::vector<double> vals;
    for (auto& p : raw) vals.push_back(p.second);
    std::sort(vals.begin(), vals.end());
    double q = vals[(size_t)(0.90 * (vals.size() - 1))];
    TH1D hRaw("hRaw", "", 400, 0, 1.05 * q);
    for (auto& p : raw) hRaw.Fill(p.second);
    hRaw.GetXaxis()->SetRangeUser(0.2 * q, 0.65 * q);
    double xpk = hRaw.GetBinCenter(hRaw.GetMaximumBin());
    hRaw.GetXaxis()->SetRange(0, 0);
    TF1 g("gcal", "gaus", 0.85 * xpk, 1.15 * xpk);
    hRaw.Fit(&g, "RQ0");
    double calib = 511.0 / g.GetParameter(1);
    printf("Dosya: %s  (%zu olay)\ncalib_factor = %.2f\n", fname, raw.size(), calib);

    // 3. Kalibre spektrum, 5 keV bin
    TH1D* hE = new TH1D(Form("hE%s", tag), "Kalibre toplam enerji;Enerji (keV);Sayim / 5 keV", 300, 0, 1500);
    for (auto& p : raw) hE->Fill(p.second * calib);

    TF1 gp("gp", "gaus", 450, 570);
    hE->Fit(&gp, "RQ0");
    double sig511 = fabs(gp.GetParameter(2));
    printf("511 fotopik: mu = %.1f keV, sigma = %.1f keV\n", gp.GetParameter(1), sig511);

    // 4. Teorik Compton kenarlari: Ec = 2E^2 / (mc^2 + 2E)
    const double mc2 = 510.999;
    double E1 = 511.0, E2 = 1275.0;
    double Ec1 = 2 * E1 * E1 / (mc2 + 2 * E1);
    double Ec2 = 2 * E2 * E2 / (mc2 + 2 * E2);

    // 5. Kenar fitleri
    fitEdge(hE, "511keV",  Ec1, 250, 430, 150, 300, 380, 420, 0.8 * sig511, kBlue);
    fitEdge(hE, "1275keV", Ec2, 900, 1140, 700, 950, 1120, 1150, 1.0 * sig511 * sqrt(Ec2 / 511.0), kMagenta + 1);

    // 6. Cizim
    gStyle->SetOptStat(0);
    TCanvas* c = new TCanvas(Form("cc%s", tag), "Compton kenari", 1500, 520);
    c->Divide(3, 1);

    c->cd(1); gPad->SetGrid();
    hE->SetLineColor(kRed + 1); hE->SetLineWidth(2);
    hE->Draw("HIST");
    TLine l1(Ec1, 0, Ec1, hE->GetMaximum() * 0.4); l1.SetLineStyle(2); l1.SetLineWidth(2); l1.Draw();
    TLine l2(Ec2, 0, Ec2, hE->GetMaximum() * 0.4); l2.SetLineStyle(2); l2.SetLineWidth(2); l2.Draw();

    c->cd(2); gPad->SetGrid();
    TH1D* z1 = (TH1D*)hE->Clone("z1"); z1->GetXaxis()->SetRangeUser(150, 480); z1->SetTitle("511 keV Compton kenari (kesik cizgi: teori)");
    z1->Draw("HIST");
    TLine l3(Ec1, 0, Ec1, z1->GetMaximum()); l3.SetLineStyle(2); l3.SetLineWidth(2); l3.Draw();

    c->cd(3); gPad->SetGrid();
    TH1D* z2 = (TH1D*)hE->Clone("z2"); z2->GetXaxis()->SetRangeUser(700, 1250); z2->SetTitle("1275 keV Compton kenari (kesik cizgi: teori)");
    z2->Draw("HIST");
    TLine l4(Ec2, 0, Ec2, z2->GetMaximum()); l4.SetLineStyle(2); l4.SetLineWidth(2); l4.Draw();

    gSystem->mkdir("../outputs", kTRUE);
    c->SaveAs(Form("../outputs/Compton_kenari%s.png", tag));
    printf("\nGrafik: ../outputs/Compton_kenari%s.png\n", tag);
}
