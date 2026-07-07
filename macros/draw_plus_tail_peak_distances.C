// draw_plus_tail_peak_distances.C
//
// Draw Gaussian peak distances from the Gaussian + Landau-tail fit result.
// The Landau component is not treated as a peak; distances are computed only
// between fitted Gaussian mean values.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/draw_plus_tail_peak_distances.C
//
// Input:
//   outputs/gaussian_plus_tail/gaussian_plus_tail_fits.root
//
// Output:
//   outputs/gaussian_plus_tail/peak_distances/*_plus_tail_peak_distances.png
//   outputs/gaussian_plus_tail/peak_distances/plus_tail_peak_distances_summary.txt

#include <TArrow.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

namespace {

struct Peak {
  double mean;
  double sigma;
};

std::vector<Peak> readGaussianPeaks(TDirectory* dir, const char* branch)
{
  auto* fit = dynamic_cast<TF1*>(dir->Get(Form("%s_total_fit", branch)));
  if (!fit) {
    return {};
  }

  const int nGaussians = (fit->GetNpar() - 3) / 3;
  std::vector<Peak> peaks;
  peaks.reserve(nGaussians);

  for (int i = 0; i < nGaussians; ++i) {
    const int p = 3 * i;
    peaks.push_back({fit->GetParameter(p + 1), fit->GetParameter(p + 2)});
  }

  std::sort(peaks.begin(),
            peaks.end(),
            [](const Peak& a, const Peak& b) {
              return a.mean < b.mean;
            });
  return peaks;
}

std::vector<std::size_t> selectedDistanceIndices(const std::string& branch,
                                                 std::size_t nPeaks)
{
  // Distance index 0 means peak1 -> peak2, index 1 means peak2 -> peak3.
  std::vector<std::size_t> indices;
  if (branch == "peakADC1" || branch == "peakADC2") {
    indices = {1, 2, 3};
  } else if (branch == "peakADC3") {
    indices = {0, 1, 2};
  }

  indices.erase(std::remove_if(indices.begin(),
                               indices.end(),
                               [nPeaks](std::size_t i) {
                                 return i + 1 >= nPeaks;
                               }),
                indices.end());
  return indices;
}

void drawDistances(TDirectory* dir,
                   const char* branch,
                   const std::vector<Peak>& peaks,
                   const std::string& pngPath)
{
  auto* hist = dynamic_cast<TH1*>(dir->Get(Form("%s_plot_hist", branch)));
  auto* fit = dynamic_cast<TF1*>(dir->Get(Form("%s_total_fit", branch)));
  if (!hist || !fit) {
    std::cerr << "Missing histogram or fit for " << branch << std::endl;
    return;
  }

  TCanvas canvas(Form("c_%s_plus_tail_peak_distances", branch),
                 Form("%s plus-tail peak distances", branch),
                 1200,
                 780);
  canvas.SetGrid();

  hist->SetTitle(Form("%s Gaussian+tail fitted peak distances", branch));
  hist->SetLineColor(kBlue + 1);
  hist->SetLineWidth(2);
  hist->SetMaximum(hist->GetMaximum() * 1.45);
  hist->Draw("hist");

  fit->SetLineColor(kRed + 1);
  fit->SetLineWidth(3);
  fit->Draw("same");

  const double ymax = hist->GetMaximum();
  TLatex text;
  text.SetTextSize(0.038);
  text.SetTextColor(kBlack);
  text.SetTextAlign(22);

  const auto selectedDistances = selectedDistanceIndices(branch, peaks.size());
  std::set<std::size_t> visiblePeaks;
  for (const auto i : selectedDistances) {
    visiblePeaks.insert(i);
    visiblePeaks.insert(i + 1);
  }

  std::vector<TLine*> lines;
  std::vector<TArrow*> arrows;

  for (const auto i : visiblePeaks) {
    const double x = peaks[i].mean;
    auto* line = new TLine(x, 0.0, x, ymax * 0.94);
    line->SetLineColor(kRed + 1);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");
    lines.push_back(line);
  }

  for (std::size_t shown = 0; shown < selectedDistances.size(); ++shown) {
    const std::size_t i = selectedDistances[shown];
    const double x1 = peaks[i].mean;
    const double x2 = peaks[i + 1].mean;
    const double dx = x2 - x1;
    const double y = ymax * (0.78 + 0.055 * (shown % 3));

    auto* arrow = new TArrow(x1, y, x2, y, 0.015, "<|>");
    arrow->SetLineColor(kBlack);
    arrow->SetFillColor(kBlack);
    arrow->SetLineWidth(3);
    arrow->Draw("same");
    arrows.push_back(arrow);

    text.DrawLatex((x1 + x2) * 0.5, y + ymax * 0.045, Form("#Delta=%.1f", dx));
  }

  canvas.SaveAs(pngPath.c_str());

  for (auto* line : lines) {
    delete line;
  }
  for (auto* arrow : arrows) {
    delete arrow;
  }
}

} // namespace

void draw_plus_tail_peak_distances(
  const char* inputPath = "outputs/gaussian_plus_tail/gaussian_plus_tail_fits.root",
  const char* outDir = "outputs/gaussian_plus_tail/peak_distances")
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gSystem->mkdir(outDir, true);

  TFile file(inputPath, "READ");
  if (file.IsZombie()) {
    std::cerr << "Cannot open input file: " << inputPath << std::endl;
    return;
  }

  const std::vector<std::string> branches = {"peakADC1", "peakADC2", "peakADC3"};
  const std::string summaryPath = std::string(outDir) + "/plus_tail_peak_distances_summary.txt";
  std::ofstream summary(summaryPath);
  summary << "Gaussian + Landau-tail peak distance summary\n";
  summary << "Input: " << inputPath << "\n";
  summary << "Distances use Gaussian peak means only; Landau tail is excluded.\n\n";

  for (const auto& branch : branches) {
    auto* dir = dynamic_cast<TDirectory*>(file.Get(branch.c_str()));
    if (!dir) {
      std::cerr << "Missing directory: " << branch << std::endl;
      continue;
    }

    const auto peaks = readGaussianPeaks(dir, branch.c_str());
    if (peaks.empty()) {
      std::cerr << "No Gaussian peaks found for " << branch << std::endl;
      continue;
    }

    summary << branch << "\n";
    for (std::size_t i = 0; i < peaks.size(); ++i) {
      summary << "  peak " << i + 1
              << ": mean=" << peaks[i].mean
              << ", sigma=" << peaks[i].sigma << "\n";
    }

    const auto selectedDistances = selectedDistanceIndices(branch, peaks.size());
    summary << "  selected Gaussian distances shown in PNG\n";
    for (const auto i : selectedDistances) {
      summary << "  distance peak " << i + 1 << " -> " << i + 2
              << ": " << peaks[i + 1].mean - peaks[i].mean << "\n";
    }
    summary << "\n";

    const std::string pngPath =
      std::string(outDir) + "/" + branch + "_plus_tail_peak_distances.png";
    drawDistances(dir, branch.c_str(), peaks, pngPath);
    std::cout << "Wrote " << pngPath << std::endl;
  }

  std::cout << "Wrote summary: " << summaryPath << std::endl;
}
