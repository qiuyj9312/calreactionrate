#include "TLegend.h"
#include "TMath.h"
#include "TSpline.h"
#include "nlohmann/json.hpp"
#include "utils.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

struct SampleInfo {
  int DetID;
  TString SampleType; // "235U" or "238U"
  int SampleNumber;
  double Mass_mg;           // 质量 (mg)
  double Radius_mm;         // 半径 (mm)
  int A;                    // 质量数
  double DetEff;            // 探测效率
  double ArealDensity;      // 面密度 (atoms/cm²) — 计算得到
  double Area_cm2;          // 样品面积 (cm²) — 计算得到
  double BeamArea_cm2;      // 束斑面积 (cm²) — 计算得到
  double EffectiveArea_cm2; // 有效面积 (cm²), min(Area_cm2, BeamArea_cm2)
};

TH1D *CreateInterpolatedFlux(const char *filename, int new_bpd = 100) {
  TFile *f = TFile::Open(filename);
  if (!f || f->IsZombie()) {
    std::cerr << "Error: Could not open file " << filename << std::endl;
    return nullptr;
  }

  TH1D *hFlux = (TH1D *)f->Get("hFlux");
  if (!hFlux) {
    std::cerr << "Error: Could not find histogram hFlux" << std::endl;
    f->Close();
    return nullptr;
  }

  double xmin = hFlux->GetXaxis()->GetXmin();
  double xmax = hFlux->GetXaxis()->GetXmax();
  double lowEdge = log10(xmin);
  double highEdge = log10(xmax);
  int nDec = std::round(highEdge - lowEdge);

  std::vector<double> vx, vy;
  for (int i = 1; i <= hFlux->GetNbinsX(); i++) {
    double x = hFlux->GetBinCenter(i);
    double y = hFlux->GetBinContent(i);
    if (y > 0) {
      vx.push_back(x);
      vy.push_back(log(y)); // 在对数空间插值更平滑
    }
  }

  if (vx.size() < 3) {
    std::cerr << "Error: Too few points for interpolation." << std::endl;
    f->Close();
    return nullptr;
  }

  TGraph *gr_log = new TGraph(vx.size(), vx.data(), vy.data());
  TSpline3 *spline = new TSpline3("s", gr_log);

  std::vector<Double_t> bins = SetLogBins(nDec, new_bpd, lowEdge);
  TH1D *hFlux_new = new TH1D(
      "hFlux_new", "Flux: 100bpd;Energy (eV);Flux (n/cm^{2}/s/dlog_{10}E)",
      bins.size() - 1, bins.data());
  hFlux_new->SetDirectory(0);

  for (int i = 1; i <= hFlux_new->GetNbinsX(); i++) {
    double x = hFlux_new->GetBinCenter(i);
    if (x >= vx.front() && x <= vx.back()) {
      double y = exp(spline->Eval(x));
      hFlux_new->SetBinContent(i, y);
    } else {
      hFlux_new->SetBinContent(i, 0);
    }
  }
  cout << hFlux_new->Integral() / new_bpd << " (n/cm^{2}/s)" << endl;
  delete spline;
  delete gr_log;
  f->Close();
  delete f;

  return hFlux_new;
}

std::map<int, SampleInfo> LoadSampleData(const char *json_file) {
  std::map<int, SampleInfo> samples;
  std::ifstream ifs(json_file);
  if (!ifs.is_open()) {
    std::cerr << "Error: Could not open " << json_file << std::endl;
    return samples;
  }

  nlohmann::json j;
  try {
    ifs >> j;
  } catch (nlohmann::json::parse_error &e) {
    std::cerr << "Error parsing JSON: " << e.what() << std::endl;
    return samples;
  }

  double BeamRadius_mm = -1.0;
  if (j.contains("BeamRadius")) {
    BeamRadius_mm = j["BeamRadius"]["value"].get<double>();
  }
  double BeamArea_cm2 = (BeamRadius_mm > 0)
                            ? TMath::Pi() * pow(BeamRadius_mm * mm_to_cm, 2)
                            : 1e9;

  if (j.contains("Channels")) {
    for (auto &element : j["Channels"].items()) {
      auto &node = element.value();
      SampleInfo info;
      info.DetID = node["DetID"].get<int>();
      info.SampleType = node["SampleType"].get<std::string>().c_str();
      info.SampleNumber = node["SampleNumber"].get<int>();
      info.Mass_mg = node["Mass"]["value"].get<double>();
      info.Radius_mm = node["Radius"]["value"].get<double>();
      info.A = node["A"]["value"].get<int>();
      info.DetEff = node["DetEff"].get<double>();

      // 计算面积和面密度
      info.Area_cm2 = TMath::Pi() * pow(info.Radius_mm * mm_to_cm, 2);
      info.ArealDensity = info.Mass_mg * mg_to_g * Na / info.A / info.Area_cm2;
      info.BeamArea_cm2 = BeamArea_cm2;
      info.EffectiveArea_cm2 = std::min(info.Area_cm2, info.BeamArea_cm2);

      samples[info.DetID] = info;
    }
  }

  return samples;
}

TH1D *CalcReactionRate(const SampleInfo &sample, TH1D *hFlux, int channel) {
  TString xs_filename =
      (sample.SampleType == "235U") ? "ENDFXS235UNF.dat" : "ENDFXS238UNF.dat";
  TGraph *g_xs = new TGraph();
  get_graph(xs_filename.Data(), g_xs,
            1e6); // utils.h uses times=1e6 for MeV to eV

  TString name = TString::Format("hRate_Ch%d", channel);
  TH1D *hRate = (TH1D *)hFlux->Clone(name);
  hRate->SetTitle(
      TString::Format("Reaction Rate Ch%d (%s);Energy (eV);Rate (s^{-1})",
                      channel, sample.SampleType.Data()));
  hRate->Reset();

  TH1D *hXS = (TH1D *)hFlux->Clone(TString::Format("hXS_Ch%d", channel));
  hXS->Reset();
  graph2hist(g_xs, hXS);

  double dlog10E = 0.01; // for 100bpd

  for (int i = 1; i <= hFlux->GetNbinsX(); i++) {
    double phi = hFlux->GetBinContent(i);
    double sigma = hXS->GetBinContent(i); // in barns
    if (phi > 0 && sigma > 0) {
      double rate = sample.DetEff * sample.ArealDensity *
                    sample.EffectiveArea_cm2 * barn_to_cm2 * sigma * phi *
                    dlog10E;
      hRate->SetBinContent(i, rate);
    }
  }

  delete g_xs;
  delete hXS;
  return hRate;
}

void calrate(double mtime = 300) {
  double time_s = mtime * 3600.0;

  TH1D *hFlux_new = CreateInterpolatedFlux(
      "FluxDataES1-dE-50bpd-Full-phi30-ErrorTot.root", 100);
  if (!hFlux_new)
    return;
  hFlux_new->Scale(8e4 / 1.6e6 * 1.85);
  // hFlux_new->Scale(0.125);

  std::map<int, SampleInfo> samples = LoadSampleData("sampledate.json");
  if (samples.empty()) {
    std::cerr << "Error: Failed to load sample data or data empty."
              << std::endl;
    delete hFlux_new;
    return;
  }

  FILE *out_file = fopen("reaction_rates_output.txt", "w");
  if (!out_file) {
    std::cerr << "Error: Could not open output file for writing." << std::endl;
    delete hFlux_new;
    return;
  }

  fprintf(out_file, "Measurement Time: %.2f hours (%.0f s)\n", mtime, time_s);
  fprintf(out_file, "----------------------------------------------------------"
                    "------------------------------------------------------\n");
  fprintf(out_file, "%-5s | %-10s | %-12s | %-15s | %-15s | %-15s | %-15s\n",
          "Ch", "Type", "Mass(mg)", "ArealDen(cm-2)", "Rate(s-1)",
          "Total Counts", "Uncert.(%%)");
  fprintf(out_file, "----------------------------------------------------------"
                    "------------------------------------------------------\n");

  std::cout << "Measurement Time: " << mtime << " hours (" << time_s << " s)"
            << std::endl;
  std::cout << "---------------------------------------------------------------"
               "-------------------------------------------------"
            << std::endl;
  std::cout << std::left << std::setw(5) << "Ch"
            << " | " << std::setw(10) << "Type"
            << " | " << std::setw(12) << "Mass(mg)"
            << " | " << std::setw(15) << "ArealDen(cm-2)"
            << " | " << std::setw(15) << "Rate(s-1)"
            << " | " << std::setw(15) << "Total Counts"
            << " | " << std::setw(15) << "Uncert.(%)" << std::endl;
  std::cout << "---------------------------------------------------------------"
               "-------------------------------------------------"
            << std::endl;

  TCanvas *c1 = new TCanvas("c1", "Reaction Rates", 1600, 800);
  c1->Divide(4, 2);

  TH1D *hTotalCounts = (TH1D *)hFlux_new->Clone("hTotalCounts");
  hTotalCounts->SetTitle(TString::Format(
      "Total Count Spectrum (Time: %.2fh);Energy (eV);Counts per bin", mtime));
  hTotalCounts->Reset();

  int pad_idx = 1;
  for (auto const &[channel, info] : samples) {
    TH1D *hRate = CalcReactionRate(info, hFlux_new, channel);

    // Sum the bin contents to get the total integrated rate
    double total_rate = hRate->Integral();

    double total_counts = total_rate * time_s;
    double uncert =
        (total_counts > 0) ? (1.0 / sqrt(total_counts) * 100.0) : 0.0;

    fprintf(out_file,
            "%-5d | %-10s | %-12.3f | %-15.3e | %-15.3e | %-15.3e | %-15.2f\n",
            channel, info.SampleType.Data(), info.Mass_mg, info.ArealDensity,
            total_rate, total_counts, uncert);

    std::cout << std::left << std::setw(5) << channel << " | " << std::setw(10)
              << info.SampleType.Data() << " | " << std::setw(12)
              << info.Mass_mg << " | " << std::setw(15) << info.ArealDensity
              << " | " << std::setw(15) << total_rate << " | " << std::setw(15)
              << total_counts << " | " << std::setw(15) << uncert << std::endl;

    TH1D *hCounts_tmp = (TH1D *)hRate->Clone("hCounts_tmp");
    hCounts_tmp->Scale(time_s);
    hTotalCounts->Add(hCounts_tmp);
    delete hCounts_tmp;

    c1->cd(pad_idx++);
    gPad->SetLogx();
    gPad->SetLogy();
    gPad->SetGrid();
    hRate->SetLineColor(kBlue);
    hRate->SetLineWidth(2);
    hRate->Draw("HIST");
  }

  fprintf(out_file, "----------------------------------------------------------"
                    "------------------------------------------------------\n");
  fclose(out_file);
  std::cout << "---------------------------------------------------------------"
               "-------------------------------------------------"
            << std::endl;
  std::cout << "Results saved to reaction_rates_output.txt" << std::endl;

  c1->SaveAs("reaction_rates.pdf");

  TH1D *hStatUncert = (TH1D *)hTotalCounts->Clone("hStatUncert");
  hStatUncert->SetTitle(
      "Statistical Uncertainty Spectrum;Energy (eV);Relative Uncertainty (%)");
  hStatUncert->Reset();

  for (int i = 1; i <= hTotalCounts->GetNbinsX(); i++) {
    double c = hTotalCounts->GetBinContent(i);
    if (c > 0) {
      hStatUncert->SetBinContent(i, 100.0 / sqrt(c));
    } else {
      hStatUncert->SetBinContent(i, 0);
    }
  }

  TCanvas *c2 = new TCanvas("c2", "Total Spectra", 1200, 600);
  c2->Divide(2, 1);

  c2->cd(1);
  gPad->SetLogx();
  gPad->SetLogy();
  gPad->SetGrid();
  hTotalCounts->SetLineColor(kBlack);
  hTotalCounts->SetLineWidth(2);
  hTotalCounts->Draw("HIST");

  c2->cd(2);
  gPad->SetLogx();
  gPad->SetLogy();
  gPad->SetGrid();
  hStatUncert->SetLineColor(kRed);
  hStatUncert->SetLineWidth(2);
  hStatUncert->Draw("HIST");

  c2->SaveAs("total_spectrum.pdf");

  delete hFlux_new;
}
