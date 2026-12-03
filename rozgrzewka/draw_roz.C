#include "TCanvas.h"
#include "TFile.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TGraphErrors.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>

void draw_roz(const char* input_file_real = "/home/piotrek/projekt_d/rozgrzewka/rozgrzewka_output.root",
              const char* input_file_mc = "/home/piotrek/projekt_d/symulacje/testpion_output.root",
              const char* output_file = "/home/piotrek/projekt_d/rozgrzewka/ploty/")
{
    gStyle->SetOptStat(0);

    TFile file_real(input_file_real, "READ");
    TFile file_mc(input_file_mc, "READ");
    if (file_real.IsZombie() || file_mc.IsZombie()) {
        std::fprintf(stderr, "Nie mozna otworzyc pliku z danymi lub MC.\n");
        return;
    }

    struct Comparison {
        const char* title;
        const char* x_title;
        const char* output_stem;
        const char* real_1;
        const char* real_2;
        const char* real_sum;
        const char* mc;
        double ratio_min;
        double ratio_max;
    };

    const std::array<Comparison, 6> comparisons = {{
        {"p_{T} comparison", "p_{T} [GeV]", "pT",
         "track_1_pt", "track_2_pt", "track_pt", "track_pt", 0.5, 1.5},
        {"#eta comparison", "#eta", "Eta",
         "track_1_eta", "track_2_eta", "track_eta", "track_eta", 0.0, 0.0},
        {"Cluster p_{T} comparison", "p_{T} [GeV]", "Cluster_pT",
         "h_pt", "h_pt2", nullptr, "cluster_pt", 0.0, 0.0},
        {"Cluster #eta comparison", "#eta", "Cluster_Eta",
         "h_eta_1", "h_eta_2", nullptr, "cluster_eta", 0.0, 0.0},
        {"Cluster #lambda comparison", "#lambda", "Lambda",
         "h_lam", "h_lam_2", nullptr, "cluster_lam", 0.0, 0.0},
        {"Cluster #lambda_{2} comparison", "#lambda_{2}", "Lambda2",
         "h_lam2", "h_lam2_2", nullptr, "cluster_lam2", 0.0, 0.0}
    }};

    auto get_histogram = [](TFile& file, const char* name) {
        return dynamic_cast<TH1F*>(file.Get(name));
    };

    const std::array<int, 4> colors = {kRed, kBlue, kGreen + 2, kBlack};
    const std::array<const char*, 4> labels = {
        "Dane - track 1", "Dane - track 2", "Dane - suma trackow", "MC piony"
    };

    for (const Comparison& comparison : comparisons) {
        std::array<TH1F*, 4> histograms = {
            get_histogram(file_real, comparison.real_1),
            get_histogram(file_real, comparison.real_2),
            comparison.real_sum ? get_histogram(file_real, comparison.real_sum) : nullptr,
            get_histogram(file_mc, comparison.mc)
        };

        for (size_t i = 0; i < histograms.size(); ++i) {
            if (i != 2 || comparison.real_sum) {
                if (!histograms[i]) {
                    std::fprintf(stderr, "Brak histogramu '%s' potrzebnego do porownania '%s'.\n",
                                 i == 0 ? comparison.real_1 :
                                 i == 1 ? comparison.real_2 :
                                 i == 2 ? comparison.real_sum : comparison.mc,
                                 comparison.title);
                    return;
                }
            }
        }

        std::unique_ptr<TH1F> summed_histogram;
        if (!comparison.real_sum) {
            summed_histogram.reset(dynamic_cast<TH1F*>(
                histograms[0]->Clone(Form("sum_%s", comparison.output_stem))));
            if (!summed_histogram) {
                std::fprintf(stderr, "Nie mozna utworzyc sumy dla porownania '%s'.\n",
                             comparison.title);
                return;
            }
            summed_histogram->SetDirectory(nullptr);
            summed_histogram->Add(histograms[1]);
            histograms[2] = summed_histogram.get();
        }

        for (size_t i = 0; i < histograms.size(); ++i) {
            const double integral = histograms[i]->Integral("width");
            if (integral <= 0.0) {
                std::fprintf(stderr, "Histogram w porownaniu '%s' jest pusty.\n",
                             comparison.title);
                return;
            }
            histograms[i]->Scale(1.0 / integral);
            histograms[i]->SetLineColor(colors[i]);
            histograms[i]->SetLineWidth(2);
        }

        const std::array<size_t, 4> all_indices = {0, 1, 2, 3};
        const std::array<size_t, 4> sum_mc_indices = {2, 3, 0, 0};
        for (bool sum_vs_mc : {false, true}) {
            const auto& indices = sum_vs_mc ? sum_mc_indices : all_indices;
            const size_t count = sum_vs_mc ? 2 : 4;
            TH1F* frame = histograms[indices[0]];
            frame->SetTitle(comparison.title);
            frame->GetXaxis()->SetTitle(comparison.x_title);
            frame->GetYaxis()->SetTitle("Normalized entries");

            double y_max = 0.0;
            for (size_t i = 0; i < count; ++i) {
                y_max = std::max(y_max, histograms[indices[i]]->GetMaximum());
            }

            std::unique_ptr<TH1F> ratio_frame;
            TGraphErrors ratio_graph;
            if (sum_vs_mc) {
                TH1F* data = histograms[2];
                TH1F* mc = histograms[3];
                if (data->GetNbinsX() != mc->GetNbinsX()) {
                    std::fprintf(stderr, "Histogramy danych i MC maja rozne binowanie dla '%s'.\n",
                                 comparison.title);
                    return;
                }
                for (int bin = 1; bin <= data->GetNbinsX() + 1; ++bin) {
                    const double data_edge = data->GetXaxis()->GetBinLowEdge(bin);
                    const double mc_edge = mc->GetXaxis()->GetBinLowEdge(bin);
                    const double tolerance = 1e-12 *
                        std::max({1.0, std::abs(data_edge), std::abs(mc_edge)});
                    if (std::abs(data_edge - mc_edge) > tolerance) {
                        std::fprintf(stderr, "Histogramy danych i MC maja rozne binowanie dla '%s'.\n",
                                     comparison.title);
                        return;
                    }
                }

                ratio_frame.reset(dynamic_cast<TH1F*>(
                    data->Clone(Form("ratio_frame_%s", comparison.output_stem))));
                if (!ratio_frame) {
                    std::fprintf(stderr, "Nie mozna utworzyc ramki stosunku dla '%s'.\n",
                                 comparison.title);
                    return;
                }
                ratio_frame->SetDirectory(nullptr);
                ratio_frame->Reset();
                ratio_frame->SetTitle("");
                ratio_frame->GetXaxis()->SetTitle(comparison.x_title);
                ratio_frame->GetYaxis()->SetTitle("Dane / MC");
                ratio_graph.SetName(Form("ratio_%s", comparison.output_stem));
                ratio_graph.SetMarkerStyle(20);
                ratio_graph.SetMarkerSize(0.7);
                ratio_graph.SetMarkerColor(kBlack);
                ratio_graph.SetLineColor(kBlack);

                double ratio_min = 1.0;
                double ratio_max = 1.0;
                int point = 0;
                for (int bin = 1; bin <= data->GetNbinsX(); ++bin) {
                    const double data_value = data->GetBinContent(bin);
                    const double mc_value = mc->GetBinContent(bin);
                    if (data_value <= 0.0 || mc_value <= 0.0) continue;

                    const double ratio = data_value / mc_value;
                    const double error = std::hypot(
                        data->GetBinError(bin) / mc_value,
                        data_value * mc->GetBinError(bin) / (mc_value * mc_value));
                    ratio_graph.SetPoint(point, data->GetXaxis()->GetBinCenter(bin), ratio);
                    ratio_graph.SetPointError(point, 0.0, error);
                    ratio_min = std::min(ratio_min, ratio - error);
                    ratio_max = std::max(ratio_max, ratio + error);
                    ++point;
                }
                if (point == 0) {
                    std::fprintf(stderr, "Brak dodatnich binow danych i MC dla stosunku '%s'.\n",
                                 comparison.title);
                    return;
                }

                if (comparison.ratio_min < comparison.ratio_max) {
                    ratio_frame->GetYaxis()->SetRangeUser(comparison.ratio_min,
                                                           comparison.ratio_max);
                } else {
                    const double padding = std::max(0.1 * (ratio_max - ratio_min), 0.1);
                    ratio_frame->GetYaxis()->SetRangeUser(ratio_min - padding,
                                                           ratio_max + padding);
                }
            }

            const char* suffix = sum_vs_mc ? "_MC_vs_sum" : "";
            TCanvas canvas(Form("canvas_%s%s", comparison.output_stem, suffix),
                           comparison.title, 1200, 800);
            canvas.SetLeftMargin(0.12);
            canvas.SetRightMargin(0.04);
            canvas.SetTopMargin(0.08);
            canvas.SetBottomMargin(0.12);

            TPad* upper_pad = nullptr;
            TPad* lower_pad = nullptr;
            if (sum_vs_mc) {
                upper_pad = new TPad(Form("upper_%s", comparison.output_stem), "", 0, 0.30, 1, 1);
                lower_pad = new TPad(Form("lower_%s", comparison.output_stem), "", 0, 0, 1, 0.30);
                upper_pad->SetLeftMargin(0.12);
                upper_pad->SetRightMargin(0.04);
                upper_pad->SetTopMargin(0.08);
                upper_pad->SetBottomMargin(0.02);
                lower_pad->SetLeftMargin(0.12);
                lower_pad->SetRightMargin(0.04);
                lower_pad->SetTopMargin(0.02);
                lower_pad->SetBottomMargin(0.32);
                upper_pad->Draw();
                lower_pad->Draw();
                upper_pad->cd();
                frame->GetXaxis()->SetLabelSize(0);
                frame->GetXaxis()->SetTitleSize(0);
                frame->GetYaxis()->SetTitleSize(0.08);
                frame->GetYaxis()->SetLabelSize(0.07);
            } else {
                canvas.cd();
            }

            frame->GetYaxis()->SetRangeUser(0.0, y_max * 1.25);
            frame->Draw("HIST");
            for (size_t i = 1; i < count; ++i) {
                histograms[indices[i]]->Draw("HIST SAME");
            }

            TLegend legend(0.58, 0.68, 0.88, 0.88);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            if (sum_vs_mc) {
                legend.SetY1(0.74);
                legend.SetY2(0.88);
            }
            for (size_t i = 0; i < count; ++i) {
                const size_t index = indices[i];
                legend.AddEntry(histograms[index], labels[index], "l");
            }
            legend.Draw();

            if (sum_vs_mc) {
                lower_pad->cd();
                ratio_frame->GetXaxis()->SetTitleSize(0.13);
                ratio_frame->GetXaxis()->SetLabelSize(0.11);
                ratio_frame->GetYaxis()->SetTitleSize(0.10);
                ratio_frame->GetYaxis()->SetLabelSize(0.09);
                ratio_frame->GetYaxis()->SetTitleOffset(0.5);
                ratio_frame->Draw("AXIS");
                TLine unity_line(ratio_frame->GetXaxis()->GetXmin(), 1.0,
                                 ratio_frame->GetXaxis()->GetXmax(), 1.0);
                unity_line.SetLineStyle(2);
                unity_line.SetLineColor(kGray + 2);
                unity_line.Draw("SAME");
                ratio_graph.Draw("P E1 SAME");
            }

            canvas.Update();
            canvas.SaveAs(Form("%s%s%s_normalized.pdf",
                               output_file, comparison.output_stem, suffix));
        }
    }
}
