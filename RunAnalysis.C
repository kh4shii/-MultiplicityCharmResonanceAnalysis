#include "TH1D.h"
#include "TLorentzVector.h"
#include "TRandom3.h"
#include "TCanvas.h"
#include "TSystem.h"
#include "TFile.h"
#include "TTree.h"
#include "TVector3.h"
#include "TMath.h"
#include "TLegend.h"
#include <iostream>
#include <vector>
#include <utility>
#include <fstream>

void RunAnalysis()
{
    std::cout << "========================================" << std::endl;
    std::cout << "  ALICE Analysis Demo: K* Reconstruction  " << std::endl;
    std::cout << "========================================" << std::endl;

    // 1. Auto-create directories
    gSystem->mkdir("plots", kTRUE);
    gSystem->mkdir("results", kTRUE);

    // 2. Create Histograms (4 multiplicity bins)
    TH1D *hSame[4];
    TH1D *hMix[4];
    TH1D *hCorr[4];

    for (int i = 0; i < 4; ++i)
    {
        hSame[i] = new TH1D(Form("hSame_bin%d", i), Form("Same Event Bin %d;M (GeV/c^{2});Counts", i), 100, 0.7, 1.1);
        hMix[i] = new TH1D(Form("hMix_bin%d", i), Form("Mixed Event Bin %d;M (GeV/c^{2});Counts", i), 100, 0.7, 1.1);
        hCorr[i] = new TH1D(Form("hCorr_bin%d", i), Form("Correlated Signal Bin %d;M (GeV/c^{2});Counts", i), 100, 0.7, 1.1);
    }

    // 3. Mixing Pools (store recent events as vectors of TVector3)
    std::vector<std::vector<TVector3>> pool0, pool1, pool2, pool3;
    std::vector<std::vector<TVector3>> *pools[4] = {&pool0, &pool1, &pool2, &pool3};
    const int poolSize = 5;

    TRandom3 rng(42);
    int nEvents = 20000; // Reduced slightly for speed/stability, increase if needed

    std::cout << "Processing " << nEvents << " events..." << std::endl;

    // 4. Event Loop
    for (int ev = 0; ev < nEvents; ++ev)
    {
        if (ev % 5000 == 0)
            std::cout << "  -> Processed " << ev << " events" << std::endl;

        double mult = rng.Uniform(0, 100);
        int bin = (mult < 25) ? 0 : (mult < 50) ? 1
                                : (mult < 75)   ? 2
                                                : 3;

        // Generate Tracks
        int nTracks = rng.Poisson(10 + mult * 0.3);
        std::vector<TVector3> tracks;
        tracks.reserve(nTracks);
        for (int t = 0; t < nTracks; ++t)
        {
            double pt = rng.Exp(0.5);
            double eta = rng.Uniform(-0.8, 0.8);
            double phi = rng.Uniform(0, 2 * TMath::Pi());
            tracks.emplace_back(pt * TMath::Cos(phi), pt * TMath::Sin(phi), pt * TMath::SinH(eta));
        }

        // Add this event (vector of tracks) to the pool of recent events
        if ((int)pools[bin]->size() >= poolSize)
        {
            pools[bin]->erase(pools[bin]->begin());
        }
        pools[bin]->push_back(tracks);

        // Inject K* Signal (5% probability for clear visibility)
        if (rng.Uniform() < 0.05)
        {
            double mass = 0.892 + rng.Gaus(0, 0.008); // K* mass ~0.892 GeV
            hSame[bin]->Fill(mass);
        }

        // Event Mixing (Background)
        // Pair current tracks with tracks from the pool (each pool entry is a previous event)
        for (const auto &track_sig : tracks)
        {
            for (const auto &bgEvent : *pools[bin])
            {
                for (const auto &track_bg : bgEvent)
                {
                    TLorentzVector v1, v2, comb;
                    // Pion (0.139) + Kaon (0.493)
                    v1.SetPtEtaPhiM(track_sig.Perp(), track_sig.Eta(), track_sig.Phi(), 0.139);
                    v2.SetPtEtaPhiM(track_bg.Perp(), track_bg.Eta(), track_bg.Phi(), 0.493);
                    comb = v1 + v2;
                    hMix[bin]->Fill(comb.M());
                }
            }
        }
    }

    std::cout << "Normalizing and Subtracting..." << std::endl;

    // 5. Normalize and Subtract
    for (int i = 0; i < 4; ++i)
    {
        double intSame = hSame[i]->Integral();
        double intMix = hMix[i]->Integral();

        if (intMix > 0)
        {
            double alpha = intSame / intMix;
            hMix[i]->Scale(alpha);
            hCorr[i]->Add(hSame[i], hMix[i], 1.0, -1.0);
        }
    }

    // 6. PLOTTING (Do this BEFORE closing file!)
    std::cout << "Creating Plots..." << std::endl;
    TCanvas *c = new TCanvas("c", "K* Reconstruction", 1200, 800);
    c->Divide(2, 2);

    for (int i = 0; i < 4; ++i)
    {
        c->cd(i + 1);
        gPad->SetLogy(); // Log scale to see the peak clearly

        // Styling
        hSame[i]->SetLineColor(kBlack);
        hMix[i]->SetLineColor(kRed);
        hCorr[i]->SetLineColor(kBlue);
        hCorr[i]->SetLineWidth(2);

        // Draw
        hSame[i]->Draw("E");
        hMix[i]->Draw("E SAME");
        hCorr[i]->Draw("E SAME");

        // Legend
        TLegend *leg = new TLegend(0.6, 0.6, 0.88, 0.88);
        leg->SetFillColor(0);
        leg->AddEntry(hSame[i], "Same Event", "l");
        leg->AddEntry(hMix[i], "Mixed Event", "l");
        leg->AddEntry(hCorr[i], "Correlated", "l");
        leg->Draw();
    }
    c->SaveAs("plots/Kstar_reconstruction.png");
    std::cout << "✅ Plot saved to: plots/Kstar_reconstruction.png" << std::endl;

    // 7. SAVING TO FILE (Do this LAST)
    std::cout << "Saving Results..." << std::endl;
    TFile *outFile = new TFile("results/analysis_output.root", "RECREATE");

    // Write histograms
    for (int i = 0; i < 4; ++i)
    {
        hSame[i]->Write();
        hMix[i]->Write();
        hCorr[i]->Write();
    }

    // Write Summary Tree
    TTree *summary = new TTree("summary", "Analysis Summary");
    int bin_idx;
    double yield_val, significance;
    summary->Branch("bin", &bin_idx);
    summary->Branch("yield", &yield_val);
    summary->Branch("significance", &significance);

    std::cout << "\n=== Final Results ===" << std::endl;
    for (int i = 0; i < 4; ++i)
    {
        yield_val = hCorr[i]->Integral();
        double bg = hMix[i]->Integral();
        significance = (bg > 0) ? yield_val / TMath::Sqrt(bg) : 0;

        std::cout << "Bin " << i << ": Yield = " << yield_val
                  << ", Significance = " << significance << " sigma" << std::endl;

        bin_idx = i;
        summary->Fill();
    }
    summary->Write();
    outFile->Close();
    std::cout << "✅ Data saved to: results/analysis_output.root" << std::endl;
    std::cout << "========================================" << std::endl;
    std::ofstream out("results/yield_vs_mult.txt");
    out << "Bin\tYield\tSignificance\n";
    for (int i = 0; i < 4; ++i)
    {
        double y = hCorr[i]->Integral();
        double b = hMix[i]->Integral();
        double s = (b > 0) ? y / TMath::Sqrt(b) : 0;
        out << i << "\t" << y << "\t" << s << "\n";
    }
    out.close();
    std::cout << "📄 Summary saved to: results/yield_vs_mult.txt" << std::endl;
}