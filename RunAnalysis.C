// K*(892) -> K pi in simulated events: mixed-event background and yields in
// four multiplicity classes. Run: root -l -b -q RunAnalysis.C
#include <TCanvas.h>
#include <TGenPhaseSpace.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLorentzVector.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TSystem.h>
#include <deque>
#include <fstream>
#include <iostream>
#include <vector>

const double M_PION = 0.13957, M_KAON = 0.49368, M_KSTAR = 0.892, WIDTH = 0.050; // GeV
const double WIN_LO = 0.80, WIN_HI = 0.98;                                       // signal window

struct Event
{
    std::vector<TLorentzVector> pions, kaons;
};

void RunAnalysis()
{
    gSystem->mkdir("plots", kTRUE);
    gSystem->mkdir("results", kTRUE);
    gStyle->SetOptStat(0);

    const int nEvents = 100000, nBins = 4;
    const size_t poolSize = 5;
    const double kstarPerEvent = 0.5;
    TRandom3 rng(42);
    gRandom = &rng;

    TH1D *hSame[nBins], *hMix[nBins], *hSig[nBins];
    for (int b = 0; b < nBins; ++b)
    {
        TString title = Form("multiplicity class %d;M(K#pi) (GeV/c^{2});pairs", b);
        hSame[b] = new TH1D(Form("hSame%d", b), title, 100, 0.7, 1.1);
        hMix[b] = new TH1D(Form("hMix%d", b), title, 100, 0.7, 1.1);
        hSame[b]->Sumw2();
        hMix[b]->Sumw2();
    }
    std::deque<Event> pool[nBins];
    double truth[nBins] = {0};

    auto track = [&](double mass)
    {
        TLorentzVector p;
        p.SetPtEtaPhiM(0.15 + rng.Exp(0.5), rng.Uniform(-0.8, 0.8), rng.Uniform(-TMath::Pi(), TMath::Pi()), mass);
        return p;
    };
    auto fillPairs = [](const Event &a, const Event &b, TH1D *h)
    {
        for (auto &k : a.kaons)
            for (auto &pi : b.pions)
                h->Fill((k + pi).M());
    };

    double daughters[2] = {M_KAON, M_PION};
    TGenPhaseSpace decay;
    for (int ev = 0; ev < nEvents; ++ev)
    {
        double mult = rng.Uniform(0, 100);
        int b = int(mult / 25);

        Event event;
        for (int i = rng.Poisson(8 + 0.24 * mult); i > 0; --i) event.pions.push_back(track(M_PION));
        for (int i = rng.Poisson(2 + 0.06 * mult); i > 0; --i) event.kaons.push_back(track(M_KAON));

        // add a K* decay in some of the events
        if (rng.Uniform() < kstarPerEvent)
        {
            double m = 0;
            while (m < 0.70 || m > 1.10) m = rng.BreitWigner(M_KSTAR, WIDTH);
            TLorentzVector p;
            p.SetPtEtaPhiM(rng.Exp(1.0), rng.Uniform(-0.8, 0.8), rng.Uniform(-TMath::Pi(), TMath::Pi()), m);
            decay.SetDecay(p, 2, daughters);
            decay.Generate();
            event.kaons.push_back(*decay.GetDecay(0));
            event.pions.push_back(*decay.GetDecay(1));
            if (m > WIN_LO && m < WIN_HI) ++truth[b];
        }

        fillPairs(event, event, hSame[b]);
        // mix only with earlier events of the same class, never with itself
        for (auto &old : pool[b])
        {
            fillPairs(event, old, hMix[b]);
            fillPairs(old, event, hMix[b]);
        }
        pool[b].push_back(event);
        if (pool[b].size() > poolSize) pool[b].pop_front();
    }

    std::ofstream out("results/yield_vs_mult.txt");
    out << "class\ttrue\tyield\terror\tS/B\n";
    std::cout << "class  true   yield   error   S/B\n";
    TCanvas *c = new TCanvas("c", "", 1200, 800);
    c->Divide(2, 2);
    for (int b = 0; b < nBins; ++b)
    {
        // scale the mixed events in the sidebands only, away from the peak
        auto side = [](TH1D *h)
        { return h->Integral(h->FindBin(0.701), h->FindBin(0.759)) + h->Integral(h->FindBin(1.021), h->FindBin(1.099)); };
        double nSide = side(hSame[b]);
        hMix[b]->Scale(nSide / side(hMix[b]));
        hSig[b] = (TH1D *)hSame[b]->Clone(Form("hSig%d", b));
        hSig[b]->Add(hMix[b], -1);

        int lo = hSig[b]->FindBin(WIN_LO + 1e-4), hi = hSig[b]->FindBin(WIN_HI - 1e-4);
        double error, y = hSig[b]->IntegralAndError(lo, hi, error);
        double background = hMix[b]->Integral(lo, hi);
        error = sqrt(error * error + background * background / nSide); // scale factor error
        out << b << "\t" << truth[b] << "\t" << y << "\t" << error << "\t" << y / background << "\n";
        std::cout << Form("%d   %6.0f  %6.0f  %6.0f   %.4f\n", b, truth[b], y, error, y / background);

        c->cd(b + 1);
        hSig[b]->SetLineColor(kBlue + 1);
        hSig[b]->Draw("E");
        TLegend *leg = new TLegend(0.55, 0.78, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->AddEntry(hSig[b], "same - mixed", "l");
        leg->Draw();
    }
    c->SaveAs("plots/Kstar_signal.png");
    TCanvas *c2 = new TCanvas("c2", "", 1200, 800);
    c2->Divide(2, 2);
    for (int b = 0; b < nBins; ++b)
    {
        c2->cd(b + 1);
        hSame[b]->SetMinimum(0);
        hSame[b]->SetLineColor(kBlack);
        hSame[b]->Draw("E");
        hMix[b]->SetLineColor(kRed + 1);
        hMix[b]->Draw("HIST SAME");
    }
    c2->SaveAs("plots/Kstar_background.png");
    gRandom = nullptr;
}
