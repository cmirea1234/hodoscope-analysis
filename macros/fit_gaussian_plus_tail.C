// fit_gaussian_plus_tail.C
//
// Alternative fit for hodoscope peakADC histograms.
//
// This separates the model into:
//   - narrow Gaussian peaks for visible peak positions,
//   - one broad Landau-like tail component for the high-side tail/background.
//
// This is useful when the last Gaussian in a pure multi-Gaussian fit becomes
// very wide and starts acting like a tail model rather than a physical peak.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/fit_gaussian_plus_tail.C
//
// Output:
//   outputs/gaussian_plus_tail/*_gaus_tail.png
//   outputs/gaussian_plus_tail/gaussian_plus_tail_fits.root
//   outputs/gaussian_plus_tail/gaussian_plus_tail_summary.txt

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "hodoscope_fit_config.h"

namespace {

std::string makeFormula(int nGaussians)
{
  std::ostringstream formula;
  for (int i = 0; i < nGaussians; ++i) {
    if (i > 0) {
      formula << "+";
    }
    formula << "gaus(" << 3 * i << ")";
  }
  formula << "+landau(" << 3 * nGaussians << ")";
  return formula.str();
}

double nearestSpacing(const std::vector<double>& values, int index)
{
  double spacing = 30.0;
  if (index > 0) {
    spacing = std::min(spacing, values[index] - values[index - 1]);
  }
  if (index + 1 < static_cast<int>(values.size())) {
    spacing = std::min(spacing, values[index + 1] - values[index]);
  }
  return std::max(spacing, 6.0);
}

void configureParameters(TF1* fit, TH1* hist, const GaussianPlusTailFitConfig& cfg)
{
  const double maxHeight = hist->GetMaximum();
  const auto& means = cfg.gaussianMeans;
  const std::string branch = cfg.branch;

  for (int i = 0; i < static_cast<int>(means.size()); ++i) {
    const double mean = means[i];
    const double spacing = nearestSpacing(means, i);
    const double sigma = std::max(3.0, spacing / 4.0);
    const double amplitude = std::max(hist->GetBinContent(hist->FindBin(mean)),
                                      maxHeight * 0.05);
    const int p = 3 * i;

    fit->SetParameter(p + 0, amplitude);
    fit->SetParameter(p + 1, mean);
    fit->SetParameter(p + 2, sigma);

    fit->SetParLimits(p + 0, maxHeight * 0.02, maxHeight * 5.0);
    // In the Gaussian+tail model, Gaussian terms should stay close to the
    // resolved peak positions. Broad asymmetric structure is assigned to the
    // Landau tail instead of letting a Gaussian become a fake tail.
    double meanWindow = spacing * 0.30;
    double sigmaMax = std::max(12.0, spacing * 0.60);
    if (branch == "peakADC3") {
      meanWindow = spacing * 0.25;
      sigmaMax = 11.0;
      if (i == 0) {
        sigmaMax = (mean < 25.0) ? 7.5 : 12.0;
      } else if (i >= 3) {
        sigmaMax = 10.0;
      }
    }

    fit->SetParLimits(p + 1, mean - meanWindow, mean + meanWindow);
    fit->SetParLimits(p + 2, 1.0, sigmaMax);

    fit->SetParName(p + 0, Form("G%d_A", i + 1));
    fit->SetParName(p + 1, Form("G%d_mean", i + 1));
    fit->SetParName(p + 2, Form("G%d_sigma", i + 1));
  }

  const int tail = 3 * static_cast<int>(means.size());
  const double tailAmp = std::max(hist->GetBinContent(hist->FindBin(cfg.tailMpv)),
                                  maxHeight * 0.10);

  // Landau parameters:
  //   [tail+0] amplitude
  //   [tail+1] most probable value / location
  //   [tail+2] width
  fit->SetParameter(tail + 0, tailAmp);
  fit->SetParameter(tail + 1, cfg.tailMpv);
  fit->SetParameter(tail + 2, cfg.tailSigma);

  fit->SetParLimits(tail + 0, 0.0, maxHeight * 5.0);
  double tailMpvLow = cfg.tailMpv - 25.0;
  double tailMpvHigh = cfg.tailMpv + 25.0;
  double tailSigmaLow = 5.0;
  double tailSigmaHigh = 80.0;
  if (branch == "peakADC3") {
    tailMpvLow = cfg.tailMpv - 15.0;
    tailMpvHigh = cfg.tailMpv + 25.0;
    tailSigmaLow = 6.0;
    tailSigmaHigh = 45.0;
  }

  fit->SetParLimits(tail + 1, tailMpvLow, tailMpvHigh);
  fit->SetParLimits(tail + 2, tailSigmaLow, tailSigmaHigh);

  fit->SetParName(tail + 0, "tail_A");
  fit->SetParName(tail + 1, "tail_mpv");
  fit->SetParName(tail + 2, "tail_sigma");
}

std::vector<TF1*> makeComponents(const TF1* totalFit,
                                 int nGaussians,
                                 double xmin,
                                 double xmax)
{
  std::vector<TF1*> components;
  components.reserve(nGaussians + 1);

  for (int i = 0; i < nGaussians; ++i) {
    auto* component = new TF1(Form("gaus_component_%d", i + 1), "gaus", xmin, xmax);
    const int p = 3 * i;
    component->SetParameters(totalFit->GetParameter(p + 0),
                             totalFit->GetParameter(p + 1),
                             totalFit->GetParameter(p + 2));
    component->SetLineColor(kGreen + 2);
    component->SetLineStyle(2);
    component->SetLineWidth(2);
    components.push_back(component);
  }

  const int tail = 3 * nGaussians;
  auto* tailComponent = new TF1("landau_tail_component", "landau", xmin, xmax);
  tailComponent->SetParameters(totalFit->GetParameter(tail + 0),
                               totalFit->GetParameter(tail + 1),
                               totalFit->GetParameter(tail + 2));
  tailComponent->SetLineColor(kMagenta + 1);
  tailComponent->SetLineStyle(3);
  tailComponent->SetLineWidth(3);
  components.push_back(tailComponent);

  return components;
}

} // namespace

void fit_gaussian_plus_tail(const char* inputPath = "data/intADC_14408_14409_14410.root",
                            const char* outDir = "outputs/gaussian_plus_tail",
                            const char* runLabelOverride = "")
{
  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, true);

  TFile inputFile(inputPath, "READ");
  if (inputFile.IsZombie()) {
    std::cerr << "Cannot open input file: " << inputPath << std::endl;
    return;
  }

  auto* tree = dynamic_cast<TTree*>(inputFile.Get("peakADC"));
  if (!tree) {
    std::cerr << "Cannot find TTree named peakADC in " << inputPath << std::endl;
    return;
  }

  const std::string runLabel =
    std::string(runLabelOverride).empty()
      ? hodoscopeRunLabelFromInput(inputPath)
      : std::string(runLabelOverride);
  const auto configs = gaussianPlusTailConfigsForRun(runLabel);

  const std::string summaryPath = std::string(outDir) + "/gaussian_plus_tail_summary.txt";
  const std::string rootOutPath = std::string(outDir) + "/gaussian_plus_tail_fits.root";

  std::ofstream summary(summaryPath);
  summary << "Hodoscope Gaussian + Landau-tail fit summary\n";
  summary << "Input: " << inputPath << "\n";
  summary << "Run config: " << runLabel << "\n";
  summary << "Tree: peakADC\n";
  summary << "Entries: " << tree->GetEntries() << "\n\n";

  TFile outputFile(rootOutPath.c_str(), "RECREATE");
  if (outputFile.IsZombie()) {
    std::cerr << "Cannot create output ROOT file: " << rootOutPath << std::endl;
    return;
  }

  for (const auto& cfg : configs) {
    const std::string plotHistName = std::string("h_gaus_tail_plot_") + cfg.branch;
    const std::string fitHistName = std::string("h_gaus_tail_fit_") + cfg.branch;
    const std::string plotDrawExpr =
      Form("%s>>%s(%d,%g,%g)", cfg.branch, plotHistName.c_str(), cfg.plotBins, cfg.plotXmin, cfg.plotXmax);
    const std::string fitDrawExpr =
      Form("%s>>%s(%d,%g,%g)", cfg.branch, fitHistName.c_str(), cfg.fitBins, cfg.fitXmin, cfg.fitXmax);

    gROOT->cd();
    tree->Draw(plotDrawExpr.c_str(), "", "goff");
    auto* plotHist = dynamic_cast<TH1*>(gDirectory->Get(plotHistName.c_str()));
    tree->Draw(fitDrawExpr.c_str(), "", "goff");
    auto* fitHist = dynamic_cast<TH1*>(gDirectory->Get(fitHistName.c_str()));
    if (!plotHist || !fitHist) {
      std::cerr << "Failed to create histograms for " << cfg.branch << std::endl;
      continue;
    }

    plotHist->SetTitle(Form("%s Gaussian peaks + Landau tail", cfg.branch));
    plotHist->GetXaxis()->SetTitle("peak ADC");
    plotHist->GetYaxis()->SetTitle("entries");
    plotHist->SetLineColor(kBlue + 1);
    plotHist->SetLineWidth(2);

    fitHist->SetTitle(Form("%s Gaussian+tail fit-range histogram", cfg.branch));
    fitHist->GetXaxis()->SetTitle("peak ADC");
    fitHist->GetYaxis()->SetTitle("entries");

    const int nGaussians = static_cast<int>(cfg.gaussianMeans.size());
    const std::string formula = makeFormula(nGaussians);

    auto* fit = new TF1(Form("f_%s_gaus_tail", cfg.branch),
                        formula.c_str(),
                        cfg.fitXmin,
                        cfg.fitXmax);
    fit->SetNpx(2000);
    fit->SetLineColor(kRed + 1);
    fit->SetLineWidth(3);
    configureParameters(fit, fitHist, cfg);

    fitHist->Fit(fit, "RQ0");

    TCanvas canvas(Form("c_%s_gaus_tail", cfg.branch),
                   Form("%s Gaussian + tail fit", cfg.branch),
                   1100,
                   750);
    canvas.SetGrid();
    plotHist->Draw("hist");
    fit->Draw("same");

    auto components = makeComponents(fit, nGaussians, cfg.fitXmin, cfg.fitXmax);
    for (auto* component : components) {
      component->Draw("same");
    }

    TLegend legend(0.62, 0.67, 0.88, 0.88);
    legend.AddEntry(plotHist, cfg.branch, "l");
    legend.AddEntry(fit, "Gaussian sum + tail", "l");
    if (!components.empty()) {
      legend.AddEntry(components.front(), "Gaussian components", "l");
      legend.AddEntry(components.back(), "Landau tail", "l");
    }
    legend.Draw();

    const std::string pngPath = std::string(outDir) + "/" + cfg.branch + "_gaus_tail.png";
    canvas.SaveAs(pngPath.c_str());

    outputFile.cd();
    auto* branchDir = outputFile.mkdir(cfg.branch);
    branchDir->cd();
    plotHist->Write(Form("%s_plot_hist", cfg.branch));
    fitHist->Write(Form("%s_fit_hist", cfg.branch));
    fit->Write(Form("%s_total_fit", cfg.branch));
    canvas.Write(Form("%s_canvas", cfg.branch));
    for (int i = 0; i < static_cast<int>(components.size()); ++i) {
      const char* kind = (i < nGaussians) ? "gaus_component" : "landau_tail";
      components[i]->Write(Form("%s_%s_%d", cfg.branch, kind, i + 1));
    }

    summary << cfg.branch << "\n";
    summary << "  plot histogram: bins=" << cfg.plotBins
            << ", range=[" << cfg.plotXmin << ", " << cfg.plotXmax << "]\n";
    summary << "  fit histogram: bins=" << cfg.fitBins
            << ", range=[" << cfg.fitXmin << ", " << cfg.fitXmax << "]\n";
    summary << "  formula: " << formula << "\n";
    summary << "  chi2/ndf: " << fit->GetChisquare() << " / " << fit->GetNDF();
    if (fit->GetNDF() > 0) {
      summary << " = " << fit->GetChisquare() / fit->GetNDF();
    }
    summary << "\n";

    for (int i = 0; i < nGaussians; ++i) {
      const int p = 3 * i;
      summary << "  Gaussian " << i + 1
              << ": A=" << fit->GetParameter(p + 0)
              << " +/- " << fit->GetParError(p + 0)
              << ", mean=" << fit->GetParameter(p + 1)
              << " +/- " << fit->GetParError(p + 1)
              << ", sigma=" << fit->GetParameter(p + 2)
              << " +/- " << fit->GetParError(p + 2)
              << "\n";
    }

    const int tail = 3 * nGaussians;
    summary << "  Landau tail"
            << ": A=" << fit->GetParameter(tail + 0)
            << " +/- " << fit->GetParError(tail + 0)
            << ", mpv=" << fit->GetParameter(tail + 1)
            << " +/- " << fit->GetParError(tail + 1)
            << ", sigma=" << fit->GetParameter(tail + 2)
            << " +/- " << fit->GetParError(tail + 2)
            << "\n";
    summary << "  plot: " << pngPath << "\n";
    summary << "  root objects: " << rootOutPath << "/" << cfg.branch << "\n\n";

    std::cout << cfg.branch << " Gaussian+tail fit; chi2/ndf=";
    if (fit->GetNDF() > 0) {
      std::cout << fit->GetChisquare() / fit->GetNDF();
    } else {
      std::cout << "n/a";
    }
    std::cout << std::endl;

    for (auto* component : components) {
      delete component;
    }
    delete fit;
  }

  outputFile.Write();
  outputFile.Close();

  std::cout << "Wrote summary: " << summaryPath << std::endl;
  std::cout << "Wrote ROOT fit objects: " << rootOutPath << std::endl;
}
