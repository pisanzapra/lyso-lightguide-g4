#include <map>
#include <set>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"

// Kalibrasyonsuz tani makrosu: ham optik Edep toplami ve tetiklenen piksel sayisi
void analyze_control_v2(const char* fname = "SiPM_Output.root") {
    TFile *f = TFile::Open(fname);
    if (!f || f->IsZombie()) return;
    TTree *t = (TTree*)f->Get("Hits");
    int ev, pix; double edep;
    t->SetBranchAddress("EventID", &ev);
    t->SetBranchAddress("PixelID", &pix);
    t->SetBranchAddress("Edep", &edep);

    std::map<int,double> sumE;            // MeV
    std::map<int,std::set<int>> pixSet;
    double minE = 1e9;

    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (edep <= 0) continue;
        sumE[ev] += edep;
        pixSet[ev].insert(pix);
        if (edep < minE) minE = edep;
    }
    printf("En kucuk Edep = %g MeV\n", minE);
    printf("Olay sayisi (Edep>0) = %zu\n", sumE.size());

    std::vector<double> vals;
    for (auto &p : sumE) vals.push_back(p.second);
    std::sort(vals.begin(), vals.end());
    double smax = vals[(size_t)(0.90 * (vals.size() - 1))];   // %90 dilimi
    printf("Ham toplam Edep: medyan=%.3f keV, %%90=%.3f keV, maks=%.3f keV\n",
           vals[vals.size()/2]*1000.0, smax*1000.0, vals.back()*1000.0);

    TH1D *hE   = new TH1D("hE",   "Olay basina ham toplam Edep;Edep (keV, kalibrasyonsuz);Sayim", 400, 0, 1.05*smax*1000.0);
    TH1D *hNpx = new TH1D("hNpx", "Olay basina tetiklenen piksel;N_{piksel};Sayim", 65, -0.5, 64.5);
    for (auto &p : sumE)   hE->Fill(p.second*1000.0);
    for (auto &p : pixSet) hNpx->Fill(p.second.size());

    TCanvas *c = new TCanvas("c", "diag", 1200, 500);
    c->Divide(2,1);
    c->cd(1); hE->Draw();
    c->cd(2); hNpx->Draw();
}
