#include <iostream>
#include <map>
#include <cmath>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TSpectrum.h"
#include "TCanvas.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"

void analyze_v2(const char* fname = "SiPM_Output.root", const char* tag = "") {
    TFile *file = TFile::Open(fname, "READ");
    if (!file || file->IsZombie()) { printf("Dosya acilamadi: %s\n", fname); return; }
    printf("Analiz: %s (etiket: %s)\n", fname, tag);

    TTree *tree = (TTree*)file->Get("Hits");

    int eventID, pixelID;
    double edep;
    tree->SetBranchAddress("EventID", &eventID);
    tree->SetBranchAddress("PixelID", &pixelID);
    tree->SetBranchAddress("Edep", &edep);

    Long64_t nEntries = tree->GetEntries();

    // ------------------------------------------------------------------
    // 0. OTOMATIK KALIBRASYON: ham toplam enerjideki en yuksek pik = 511 keV
    // ------------------------------------------------------------------
    double calib_factor = 1.0;
    {
        std::map<int,double> raw;
        for (Long64_t i = 0; i < nEntries; i++) {
            tree->GetEntry(i);
            if (edep > 0) raw[eventID] += edep * 1000.0;   // keV (optik, kalibrasyonsuz)
        }
        // rmax yerine %90'luk dilim: SiPM'e dogrudan dusen nadir buyuk Edep olaylari pencereyi bozmasin
        std::vector<double> vals;
        for (auto &p : raw) vals.push_back(p.second);
        std::sort(vals.begin(), vals.end());
        double rmax = vals[(size_t)(0.90 * (vals.size() - 1))];
        printf("Ham toplam Edep: medyan=%.3f keV, %%90=%.3f keV, maks=%.3f keV (%zu olay)\n",
               vals[vals.size()/2], rmax, vals.back(), vals.size());

        TH1D hRaw("hRaw", "", 400, 0, 1.05*rmax);
        for (auto &p : raw) hRaw.Fill(p.second);
        // 511 piki, %90 dilimin (1275 piki bolgesi) altinda kalir: sadece [0.2, 0.65]*rmax icinde ara.
        // Boylece 1275 piki yanlislikla 511 sanilmaz (2 mm vakasi).
        hRaw.GetXaxis()->SetRangeUser(0.2*rmax, 0.65*rmax);
        double xpk = hRaw.GetBinCenter(hRaw.GetMaximumBin());
        hRaw.GetXaxis()->SetRange(0, 0);

        TF1 g("gcal", "gaus", 0.85*xpk, 1.15*xpk);
        hRaw.Fit(&g, "RQ0");
        calib_factor = 511.0 / g.GetParameter(1);
        printf("calib_factor = %.2f (pik: %.1f keV optik)\n", calib_factor, g.GetParameter(1));
    }

    // ------------------------------------------------------------------
    // HISTOGRAMLAR
    // ------------------------------------------------------------------
    TH1D *hTotalEdep = new TH1D("hTotalEdep", "Olay Basina Toplam Enerji;Enerji (keV);Sayim", 350, 0.0, 1400.0);
    TH1D *hPixelEdep = new TH1D("hPixelEdep", "Piksellerin Bagimsiz Enerjileri;Enerji (keV);Sayim", 200, 0.0, 200.0);
    TH2D *hHitMap    = new TH2D("hHitMap", "Ham Piksel Dagilimi (Enerji Agirlikli);X Piksel;Y Piksel", 8, -0.5, 7.5, 8, -0.5, 7.5);
    TH2D *hAngerMap  = new TH2D("hAngerMap", "Anger Konum Haritasi (511 penceresi);X Ekseni;Y Ekseni", 200, -0.5, 7.5, 200, -0.5, 7.5);
    TH2D *hAngerNorm = new TH2D("hAngerNorm", "Flood Chart, X=(X-  -  X+)/(X-  +  X+);X;Y", 200, -1.0, 1.0, 200, -1.0, 1.0);
    TH1D *hNpx       = new TH1D("hNpx", "Olay basina tetiklenen piksel;N_{piksel};Sayim", 65, -0.5, 64.5);

    std::map<int, double> eventTotalE;
    std::map<int, double> eventSumXE;
    std::map<int, double> eventSumYE;
    std::map<int, int>    eventNpix;

    // 1. HAM VERILERI KALIBRE ET
    for (Long64_t i = 0; i < nEntries; i++) {
        tree->GetEntry(i);
        double opt_edep_keV = edep * 1000.0 * calib_factor;

        if (opt_edep_keV > 0) {
            int x_idx = pixelID / 8;
            int y_idx = pixelID % 8;

            hPixelEdep->Fill(opt_edep_keV);
            hHitMap->Fill(x_idx, y_idx, opt_edep_keV);

            eventTotalE[eventID] += opt_edep_keV;
            eventSumXE[eventID]  += x_idx * opt_edep_keV;
            eventSumYE[eventID]  += y_idx * opt_edep_keV;
            eventNpix[eventID]   += 1;
        }
    }

    // 2. TOPLAM ENERJI SPEKTRUMU VE 511 PIKI FIT
    TRandom3 randGen(0);
    double smearFrac = 0.0;   // 0: fiziksel cozunurluk. Eski deger: 0.03
    for (auto const& [evID, totalEdep] : eventTotalE) {
        if (totalEdep <= 0) continue;
        double e = (smearFrac > 0) ? randGen.Gaus(totalEdep, smearFrac*totalEdep) : totalEdep;
        hTotalEdep->Fill(e);
        hNpx->Fill(eventNpix[evID]);
    }

    TF1 *gpk = new TF1("gpk", "gaus", 450, 570);
    hTotalEdep->Fit(gpk, "RQ0");
    double mu = gpk->GetParameter(1), sg = fabs(gpk->GetParameter(2));
    if (mu < 400 || mu > 600 || sg < 1 || sg > 100) {   // fit tutmadiysa yedek deger
        printf("UYARI: 511 fiti guvenilir degil, yedek pencere kullaniliyor.\n");
        mu = 511.0; sg = 25.0;
    }
    printf("511 piki: mu=%.1f keV, sigma=%.1f keV, FWHM=%.1f%%\n", mu, sg, 235.5*sg/mu);

    // 3. ANGER: sadece 511 +- 2 sigma olaylari
    for (auto const& [evID, totalEdep] : eventTotalE) {
        if (fabs(totalEdep - mu) > 2*sg) continue;
        double cx = eventSumXE[evID] / totalEdep;
        double cy = eventSumYE[evID] / totalEdep;
        hAngerMap->Fill(cx, cy);
        hAngerNorm->Fill(1.0 - 2.0*cx/7.0, 1.0 - 2.0*cy/7.0);
    }

    // 3b. FLOOD AYRISMA OLCUTU: X projeksiyonunda pik/vadi orani (8 pik beklenir)
    {
        TH1D *px = hAngerNorm->ProjectionX("px_flood");
        px->Smooth(2);
        TSpectrum sp(16);
        int np = sp.Search(px, 3, "nodraw", 0.15);
        std::vector<double> xs;
        for (int k = 0; k < np; k++) xs.push_back(sp.GetPositionX()[k]);
        std::sort(xs.begin(), xs.end());
        double sumPV = 0; int nPV = 0;
        for (size_t k = 0; k + 1 < xs.size(); k++) {
            int b1 = px->FindBin(xs[k]), b2 = px->FindBin(xs[k+1]);
            double h1 = px->GetBinContent(b1), h2 = px->GetBinContent(b2);
            double v = 1e30;
            for (int b = b1; b <= b2; b++) v = std::min(v, px->GetBinContent(b));
            if (v < 1) v = 1;
            sumPV += std::min(h1, h2) / v;
            nPV++;
        }
        printf("Flood olcutu: %d pik bulundu (beklenen 8), ort. pik/vadi = %.2f, ort. piksel = %.1f\n",
               np, nPV ? sumPV/nPV : 0.0, hNpx->GetMean());
    }

    // 4. CIZIM: ana kanvas (2x2)
    TCanvas *c1 = new TCanvas("c1", "Kapsamli PET Analizi", 1600, 1000);
    c1->Divide(2,2);

    c1->cd(1);
    gPad->SetGrid();
    hTotalEdep->SetLineColor(kRed+1);
    hTotalEdep->SetLineWidth(2);
    hTotalEdep->SetFillColor(kRed-9);
    gStyle->SetOptFit(1111);
    hTotalEdep->Fit("gaus", "", "", 450, 570);
    hTotalEdep->Draw();

    c1->cd(2);
    gPad->SetGrid();
    hPixelEdep->SetLineColor(kBlue+1);
    hPixelEdep->SetLineWidth(2);
    hPixelEdep->SetFillColor(kBlue-9);
    hPixelEdep->Draw();

    c1->cd(3);
    gPad->SetGrid();
    hHitMap->SetStats(0);
    hHitMap->Draw("COLZ");

    c1->cd(4);
    gPad->SetGrid();
    hAngerMap->SetStats(0);
    hAngerMap->Draw("COLZ");

    // ikinci kanvas: hocanin formulu ile flood chart + tetiklenen piksel sayisi
    TCanvas *c2 = new TCanvas("c2", "Flood Chart ve Piksel Sayisi", 1400, 600);
    c2->Divide(2,1);
    c2->cd(1);
    gPad->SetGrid();
    hAngerNorm->SetStats(0);
    hAngerNorm->Draw("COLZ");
    c2->cd(2);
    gPad->SetGrid();
    hNpx->SetLineWidth(2);
    hNpx->Draw();

    gSystem->mkdir("../outputs", kTRUE);
    c1->SaveAs(Form("../outputs/Kapsamli_PET_Analizi_v2%s.png", tag));
    c1->SaveAs(Form("../outputs/Kapsamli_PET_Analizi_v2%s.pdf", tag));
    c2->SaveAs(Form("../outputs/FloodChart_v2%s.png", tag));
}
