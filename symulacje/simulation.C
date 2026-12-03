    #include "TFile.h"
    #include "TTree.h"
    #include "TF1.h"
    #include "TCanvas.h"
    #include "TFitResultPtr.h"
    #include "TMath.h"
    #include "TH1D.h"
    #include "TEfficiency.h"

    #include <algorithm>
    #include <random>
    #include <vector>
    #include <iostream>
    #include <cmath>

    using namespace std;

    void simulation()
    {
        TFile *starlight = new TFile("/home/piotrek/inzynierka/pliki_root/mc23_5p36TeV.860181.StarlightEG_gammaA2JpsiallCoherent_CTFilter.merge.AOD.e8587_e8586_s4357_s4258_r15716_r15516_500k.root");
        TTree *t = (TTree*)starlight->Get("G2TauTree");

         //__Zapisywanie__
        const string& out_file = "simulation_output.root";
        TFile* output = new TFile(out_file.data(), "recreate");

        //__Zmienne truth__
        vector<float>* pion_pt = nullptr;
        vector<float>* pion_eta = nullptr;
        vector<float>* pion_phi = nullptr;
        vector<float>* pion_pdg = nullptr;
        t->SetBranchAddress("truth_pion_pt", &pion_pt);
        t->SetBranchAddress("truth_pion_eta", &pion_eta);
        t->SetBranchAddress("truth_pion_phi", &pion_phi);
        t->SetBranchAddress("truth_pion_pdg", &pion_pdg);

        //__Zmienne track__
        vector<float>* pt = nullptr;
        vector<float>* eta = nullptr;
        vector<float>* phi = nullptr;
        vector<float>* d0 = nullptr;
        vector<float>* charge = nullptr;
        Bool_t passed;
        vector<bool>* islooseprimary = nullptr;

        t->SetBranchAddress("track_eta", &eta);
        t->SetBranchAddress("track_pt", &pt);
        t->SetBranchAddress("track_phi", &phi);
        t->SetBranchAddress("track_d0", &d0);
        t->SetBranchAddress("passed_HLT_mb_excl_1trk5_pt1_hi_FgapAC5_L1TRT_VTE20", &passed);
        t->SetBranchAddress("track_is_LoosePrimary", &islooseprimary);
        t->SetBranchAddress("track_charge", &charge);

        //__Zmienne topo__
        vector<float>* topo_pt = nullptr;
        vector<float>* topo_eta = nullptr;
        vector<float>* topo_phi = nullptr;
        t->SetBranchAddress("topo_cluster_eta", &topo_eta);
        t->SetBranchAddress("topo_cluster_pt", &topo_pt);
        t->SetBranchAddress("topo_cluster_phi", &topo_phi);

        //__Hists__
        TH1D* pt_total = new TH1D("pt_total", "Track-matched truth pions;Truth p_{T} [GeV];Pions",
                                  100, 0, 3.5);
        TH1D* pt_with_cluster = new TH1D("pt_with_cluster",
                                         "Track-matched truth pions with cluster;Truth p_{T} [GeV];Pions",
                                         100, 0, 3.5);
        TH1D* eta_total = new TH1D("eta_total", "Track-matched truth pions;Truth #eta;Pions",
                                   100, -2.5, 2.5);
        TH1D* eta_with_cluster = new TH1D("eta_with_cluster",
                                          "Track-matched truth pions with cluster;Truth #eta;Pions",
                                          100, -2.5, 2.5);

        int nentries = t->GetEntries();

        int cluster_invalid_data = 0;

        //__Pętla__
        for(int i=0;i<nentries;i++){
            //__Pobieranie danych__
            t->GetEntry(i);

            //__Podstawowe breaki__
            if (i<0) break;
            if (passed == 0) continue;
            if (!pt || !eta || !phi || !d0 || !islooseprimary || !charge) continue;
            if (eta->size() != pt->size() || phi->size() != pt->size() ||
                d0->size() != pt->size() ||
                islooseprimary->size() != pt->size() || pt->size() != charge->size()) continue;
            if (!pion_pt || !pion_eta || !pion_phi || !pion_pdg) continue;
            if (pion_eta->size() != pion_pt->size() ||
                pion_phi->size() != pion_pt->size() ||
                pion_pdg->size() != pion_pt->size()) continue;
            if (eta->size() != pt->size() || phi->size() != pt->size()) continue;

            vector<int> selected_tracks;
            for (size_t j = 0; j < pt->size(); ++j) {
                if (fabs((*d0)[j]) >= 1) continue;
                if ((*pt)[j] <= 1.0) continue;
                if (fabs((*eta)[j]) >= 2.5) continue;
                if (!(*islooseprimary)[j]) continue;
                selected_tracks.push_back(j);
            }
            if (selected_tracks.empty()) continue;

            //__Matchowanie trackow i pionow__
            vector<int> pion_for_track(selected_tracks.size(), -1);
            vector<bool> pion_has_track(pion_pt->size(), false);
            for (size_t track_position = 0; track_position < selected_tracks.size(); ++track_position){
                int track_index = selected_tracks[track_position];
                double best_dr =  numeric_limits<double>::infinity();
                int pion_idx = -1;
                for(size_t pion = 0; pion < pion_pt->size(); ++pion){
                    if ((*pion_pt)[pion] <= 1.0) continue;
                    if (fabs((*pion_eta)[pion]) >= 2.5) continue;
                    if (abs((*pion_pdg)[pion]) != 211) continue;

                    float deta = ((*eta)[track_index] - (*pion_eta)[pion]);
                    float dphi_raw = ((*phi)[track_index] - (*pion_phi)[pion]);
                    float dphi = atan2(sin(dphi_raw), cos(dphi_raw));
                    double dr = sqrt(deta*deta + dphi*dphi);

                    if (dr < best_dr){
                        best_dr = dr;
                        pion_idx = pion;
                    }
                }

                if (pion_idx < 0 || best_dr >= 0.05) continue;
                if ((*pion_pdg)[pion_idx] * (*charge)[track_index] <= 0) continue;

                pion_for_track[track_position] = pion_idx;
                pion_has_track[pion_idx] = true;
            }    

            for (size_t pion = 0; pion < pion_has_track.size(); ++pion) {
                if (!pion_has_track[pion]) continue;
                pt_total->Fill((*pion_pt)[pion]);
                eta_total->Fill((*pion_eta)[pion]);
            }

            if (!topo_pt || !topo_eta || !topo_phi ||
                topo_eta->size() != topo_pt->size() ||
                topo_phi->size() != topo_pt->size()) {
                cluster_invalid_data++;
                continue;
            }

            vector<bool> pion_has_cluster(pion_pt->size(), false);
            for (size_t track_position = 0; track_position < selected_tracks.size(); ++track_position) {
                const int pion_idx = pion_for_track[track_position];
                if (pion_idx < 0) continue;

                int track_index = selected_tracks[track_position];
                bool foundCluster = false;

                //__Cluster dla pojedynczego tracka__
                for (size_t j = 0; j < topo_pt->size(); ++j) {
                    if (fabs((*topo_eta)[j]) >= 4.9) continue;
                    if ((*topo_pt)[j] <= 0.1) continue;

                    double dphi = TMath::ACos(cos((*phi)[track_index] - (*topo_phi)[j]));
                    double deta = (*eta)[track_index] - (*topo_eta)[j];
                    double dr = sqrt(dphi * dphi + deta * deta);
                    if (dr < 1.6) {
                        foundCluster = true;
                        break;
                    }
                }

                if (foundCluster) pion_has_cluster[pion_idx] = true;
            }

            for (size_t pion = 0; pion < pion_has_cluster.size(); ++pion) {
                if (!pion_has_track[pion] || !pion_has_cluster[pion]) continue;
                pt_with_cluster->Fill((*pion_pt)[pion]);
                eta_with_cluster->Fill((*pion_eta)[pion]);
            }
        }

        output->cd();
        if (TEfficiency::CheckConsistency(*pt_with_cluster, *pt_total) &&
            TEfficiency::CheckConsistency(*eta_with_cluster, *eta_total)) {
            TEfficiency pt_efficiency(*pt_with_cluster, *pt_total);
            pt_efficiency.SetName("cluster_efficiency_vs_pt");
            pt_efficiency.SetTitle("Cluster association efficiency vs truth p_{T};Truth p_{T} [GeV];Efficiency");
            pt_efficiency.SetStatisticOption(TEfficiency::kFCP);
            pt_efficiency.Write();

            TEfficiency eta_efficiency(*eta_with_cluster, *eta_total);
            eta_efficiency.SetName("cluster_efficiency_vs_eta");
            eta_efficiency.SetTitle("Cluster association efficiency vs truth #eta;Truth #eta;Efficiency");
            eta_efficiency.SetStatisticOption(TEfficiency::kFCP);
            eta_efficiency.Write();
        } else {
            cerr << "Efficiency numerator and denominator histograms are inconsistent." << endl;
        }

        if (cluster_invalid_data > 0) {
            cerr << "Events skipped due to invalid cluster data: " << cluster_invalid_data << endl;
        }

        output->cd();
        output->Write();
        output->Close();
    }