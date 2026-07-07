// fit_multi_gaussian.C
//
// Step 2 for hodoscope peak analysis.
//
// This macro uses the peak candidates from Step 1 as initial mean values
// and fits each peakADC branch with a sum of Gaussian functions.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/fit_multi_gaussian.C
//
// Output:
//   outputs/multi_gaussian/peakADC1_multigaus.png
//   outputs/multi_gaussian/peakADC2_multigaus.png
//   outputs/multi_gaussian/peakADC3_multigaus.png
//   outputs/multi_gaussian/multi_gaussian_fits.root
//   outputs/multi_gaussian/multi_gaussian_summary.txt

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

std::string makeGaussianSumFormula(int nPeaks)
{
  std::ostringstream formula;
  for (int i = 0; i < nPeaks; ++i) {
    if (i > 0) {
      formula << "+";
    }
    formula << "gaus(" << 3 * i << ")";
  }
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

void configureInitialParameters(TF1* fit, TH1* hist, const std::vector<double>& means)
{
  const double maxHeight = hist->GetMaximum();

  for (int i = 0; i < static_cast<int>(means.size()); ++i) {
    const double mean = means[i];
    const double spacing = nearestSpacing(means, i);
    const double sigma = std::max(3.0, spacing / 4.0);
    const int bin = hist->FindBin(mean);
    const double amplitude = std::max(hist->GetBinContent(bin), maxHeight * 0.05);

    const int p = 3 * i;
    fit->SetParameter(p + 0, amplitude);
    fit->SetParameter(p + 1, mean);
    fit->SetParameter(p + 2, sigma);

    // Parameter limits make the fit less likely to swap nearby peaks or run
    // toward unphysical negative widths.
    fit->SetParLimits(p + 0, 0.0, maxHeight * 5.0);
    fit->SetParLimits(p + 1, mean - spacing * 0.45, mean + spacing * 0.45);
    fit->SetParLimits(p + 2, 1.0, std::max(14.0, spacing * 0.75));

    fit->SetParName(p + 0, Form("A%d", i + 1));
    fit->SetParName(p + 1, Form("mean%d", i + 1));
    fit->SetParName(p + 2, Form("sigma%d", i + 1));
  }
}

std::vector<TF1*> makeComponents(const TF1* totalFit,
                                 const std::vector<double>& means,
                                 double xmin,
                                 double xmax)
{
  std::vector<TF1*> components;
  components.reserve(means.size());

  for (int i = 0; i < static_cast<int>(means.size()); ++i) {
    auto* component = new TF1(Form("component_%d", i + 1), "gaus", xmin, xmax);
    const int p = 3 * i;
    component->SetParameters(totalFit->GetParameter(p + 0),
                             totalFit->GetParameter(p + 1),
                             totalFit->GetParameter(p + 2));
    component->SetLineColor(kGreen + 2);
    component->SetLineStyle(2);
    component->SetLineWidth(2);
    components.push_back(component);
  }

  return components;
}

} // namespace

void fit_multi_gaussian(const char* inputPath = "data/intADC_14408_14409_14410.root",
                        const char* outDir = "outputs/multi_gaussian",
                        const char* runLabelOverride = "")
{
  // Hide ROOT's automatic stats/fit boxes. They cover the right-side peaks in
  // these plots, and the numerical fit results are already written to the
  // summary text file and ROOT output file.
  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, true);

  TFile file(inputPath, "READ");
  if (file.IsZombie()) {
    std::cerr << "Cannot open input file: " << inputPath << std::endl;
    return;
  }

  auto* tree = dynamic_cast<TTree*>(file.Get("peakADC"));
  if (!tree) {
    std::cerr << "Cannot find TTree named peakADC in " << inputPath << std::endl;
    return;
  }

  const std::string runLabel =
    std::string(runLabelOverride).empty()
      ? hodoscopeRunLabelFromInput(inputPath)
      : std::string(runLabelOverride);
  const auto configs = multiGaussianConfigsForRun(runLabel);

  const std::string summaryPath = std::string(outDir) + "/multi_gaussian_summary.txt";
  const std::string rootOutPath = std::string(outDir) + "/multi_gaussian_fits.root";
  std::ofstream summary(summaryPath);
  summary << "Hodoscope multi-Gaussian fit summary\n";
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
    const std::string plotHistName = std::string("h_plot_") + cfg.branch;
    const std::string fitHistName = std::string("h_fit_") + cfg.branch;
    const std::string plotDrawExpr =
      Form("%s>>%s(%d,%g,%g)", cfg.branch, plotHistName.c_str(), cfg.plotBins, cfg.plotXmin, cfg.plotXmax);
    const std::string fitDrawExpr =
      Form("%s>>%s(%d,%g,%g)", cfg.branch, fitHistName.c_str(), cfg.fitBins, cfg.fitXmin, cfg.fitXmax);

    // Make the temporary histogram in memory, not inside the previous output
    // directory. ROOT keeps a "current directory", so this avoids accidental
    // extra objects in the output file.
    gROOT->cd();
    tree->Draw(plotDrawExpr.c_str(), "", "goff");
    auto* plotHist = dynamic_cast<TH1*>(gDirectory->Get(plotHistName.c_str()));
    tree->Draw(fitDrawExpr.c_str(), "", "goff");
    auto* fitHist = dynamic_cast<TH1*>(gDirectory->Get(fitHistName.c_str()));
    if (!plotHist || !fitHist) {
      std::cerr << "Failed to create histograms for " << cfg.branch << std::endl;
      continue;
    }

    plotHist->SetTitle(Form("%s multi-Gaussian fit", cfg.branch));
    plotHist->GetXaxis()->SetTitle("peak ADC");
    plotHist->GetYaxis()->SetTitle("entries");
    plotHist->SetLineColor(kBlue + 1);
    plotHist->SetLineWidth(2);

    fitHist->SetTitle(Form("%s fit-range histogram", cfg.branch));
    fitHist->GetXaxis()->SetTitle("peak ADC");
    fitHist->GetYaxis()->SetTitle("entries");

    const int nPeaks = static_cast<int>(cfg.initialMeans.size());
    const std::string formula = makeGaussianSumFormula(nPeaks);
    auto* fit = new TF1(Form("f_%s_multigaus", cfg.branch),
                        formula.c_str(),
                        cfg.fitXmin,
                        cfg.fitXmax);
    fit->SetNpx(2000);
    fit->SetLineColor(kRed + 1);
    fit->SetLineWidth(3);
    configureInitialParameters(fit, fitHist, cfg.initialMeans);

    // R: use TF1 range, Q: less terminal noise, 0: do not auto-draw during fit.
    fitHist->Fit(fit, "RQ0");

    TCanvas canvas(Form("c_%s_multigaus", cfg.branch),
                   Form("%s multi-Gaussian fit", cfg.branch),
                   1100,
                   750);
    canvas.SetGrid();
    plotHist->Draw("hist");
    fit->Draw("same");

    auto components = makeComponents(fit, cfg.initialMeans, cfg.fitXmin, cfg.fitXmax);
    for (auto* component : components) {
      component->Draw("same");
    }

    TLegend legend(0.64, 0.62, 0.88, 0.88);
    legend.AddEntry(plotHist, cfg.branch, "l");
    legend.AddEntry(fit, "Gaussian sum", "l");
    if (!components.empty()) {
      legend.AddEntry(components.front(), "components", "l");
    }
    legend.Draw();

    const std::string pngPath = std::string(outDir) + "/" + cfg.branch + "_multigaus.png";
    canvas.SaveAs(pngPath.c_str());

    outputFile.cd();
    TDirectory* branchDir = outputFile.mkdir(cfg.branch);
    branchDir->cd();
    plotHist->Write(Form("%s_plot_hist", cfg.branch));
    fitHist->Write(Form("%s_fit_hist", cfg.branch));
    fit->Write(Form("%s_total_fit", cfg.branch));
    canvas.Write(Form("%s_canvas", cfg.branch));
    for (int i = 0; i < static_cast<int>(components.size()); ++i) {
      components[i]->Write(Form("%s_component_%d", cfg.branch, i + 1));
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
    for (int i = 0; i < nPeaks; ++i) {
      const int p = 3 * i;
      summary << "  peak " << i + 1
              << ": A=" << fit->GetParameter(p + 0)
              << " +/- " << fit->GetParError(p + 0)
              << ", mean=" << fit->GetParameter(p + 1)
              << " +/- " << fit->GetParError(p + 1)
              << ", sigma=" << fit->GetParameter(p + 2)
              << " +/- " << fit->GetParError(p + 2)
              << "\n";
    }
    summary << "  plot: " << pngPath << "\n\n";
    summary << "  root objects: " << rootOutPath << "/" << cfg.branch << "\n\n";

    std::cout << cfg.branch << " fitted with " << nPeaks
              << " Gaussians; chi2/ndf=";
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
