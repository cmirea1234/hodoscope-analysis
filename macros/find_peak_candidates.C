// find_peak_candidates.C
//
// Step 1 for hodoscope peak analysis.
//
// This macro does not fit multi-Gaussian functions yet.
// It only:
//   1. opens the hodoscope ROOT file,
//   2. draws histograms for peakADC1, peakADC2, peakADC3,
//   3. finds candidate peak positions with a simple local-maximum search,
//   4. saves PNG plots and a text summary.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/find_peak_candidates.C
//
// Output:
//   outputs/peak_candidates/peakADC1_candidates.png
//   outputs/peak_candidates/peakADC2_candidates.png
//   outputs/peak_candidates/peakADC3_candidates.png
//   outputs/peak_candidates/peak_candidates_summary.txt

#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct BranchConfig {
  const char* name;
  int bins;
  double xmin;
  double xmax;
  int maxPeaks;
  int halfWindow;
  double threshold;
};

std::vector<double> findPeaks(TH1* hist, int maxPeaks, int halfWindow, double threshold)
{
  struct Candidate {
    double x;
    double y;
  };

  const int nbins = hist->GetNbinsX();
  const double minHeight = hist->GetMaximum() * threshold;
  std::vector<Candidate> candidates;

  // A bin is a candidate if it is the highest bin in a small neighborhood.
  // This is only for choosing starting values before a later multi-Gaussian fit.
  for (int bin = 1 + halfWindow; bin <= nbins - halfWindow; ++bin) {
    const double center = hist->GetBinCenter(bin);
    const double height = hist->GetBinContent(bin);
    if (height < minHeight) {
      continue;
    }

    bool isLocalMaximum = true;
    for (int j = bin - halfWindow; j <= bin + halfWindow; ++j) {
      if (j == bin) {
        continue;
      }
      if (hist->GetBinContent(j) > height) {
        isLocalMaximum = false;
        break;
      }
    }

    if (isLocalMaximum) {
      candidates.push_back({center, height});
    }
  }

  std::sort(candidates.begin(), candidates.end(),
            [](const Candidate& a, const Candidate& b) {
              return a.y > b.y;
            });

  if (static_cast<int>(candidates.size()) > maxPeaks) {
    candidates.resize(maxPeaks);
  }

  std::vector<double> peaks;
  peaks.reserve(candidates.size());
  for (const auto& candidate : candidates) {
    peaks.push_back(candidate.x);
  }

  std::sort(peaks.begin(), peaks.end());
  return peaks;
}

void drawHistogramWithPeaks(TH1* hist,
                            const std::vector<double>& peaks,
                            const std::string& pngPath)
{
  TCanvas canvas("c_peak_candidates", "Peak candidates", 1000, 700);
  canvas.SetGrid();

  hist->SetLineColor(kBlue + 1);
  hist->SetLineWidth(2);
  hist->GetXaxis()->SetTitle("peak ADC");
  hist->GetYaxis()->SetTitle("entries");
  hist->Draw("hist");

  const double ymax = hist->GetMaximum();
  TLatex label;
  label.SetTextSize(0.028);
  label.SetTextColor(kRed + 1);

  std::vector<TLine*> lines;
  lines.reserve(peaks.size());

  for (std::size_t i = 0; i < peaks.size(); ++i) {
    const double x = peaks[i];
    auto* line = new TLine(x, 0.0, x, ymax * 0.95);
    line->SetLineColor(kRed + 1);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");
    lines.push_back(line);

    label.DrawLatex(x, ymax * (0.90 - 0.05 * (i % 4)), Form("%.1f", x));
  }

  canvas.SaveAs(pngPath.c_str());

  for (auto* line : lines) {
    delete line;
  }
}

} // namespace

void find_peak_candidates(const char* inputPath = "data/intADC_14408_14409_14410.root",
                          const char* outDir = "outputs/peak_candidates")
{
  gStyle->SetOptStat(1110);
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

  // These ranges come from the quick data check:
  // peakADC1: about -60 to 395
  // peakADC2: about -42 to 296
  // peakADC3: about -56 to 209
  //
  // Slightly wider ranges make underflow/overflow less likely.
  const std::vector<BranchConfig> configs = {
    {"peakADC1", 220, -80.0, 430.0, 8, 3, 0.04},
    {"peakADC2", 220, -60.0, 330.0, 8, 3, 0.04},
    {"peakADC3", 220, -70.0, 240.0, 8, 3, 0.04},
  };

  const std::string summaryPath = std::string(outDir) + "/peak_candidates_summary.txt";
  std::ofstream summary(summaryPath);
  summary << "Hodoscope peak candidate summary\n";
  summary << "Input: " << inputPath << "\n";
  summary << "Tree: peakADC\n";
  summary << "Entries: " << tree->GetEntries() << "\n\n";

  for (const auto& cfg : configs) {
    const std::string histName = std::string("h_") + cfg.name;
    const std::string drawExpr =
      Form("%s>>%s(%d,%g,%g)", cfg.name, histName.c_str(), cfg.bins, cfg.xmin, cfg.xmax);

    tree->Draw(drawExpr.c_str(), "", "goff");
    auto* hist = dynamic_cast<TH1*>(gDirectory->Get(histName.c_str()));
    if (!hist) {
      std::cerr << "Failed to create histogram for " << cfg.name << std::endl;
      continue;
    }

    hist->SetTitle(Form("%s peak candidate search", cfg.name));
    const auto peaks = findPeaks(hist, cfg.maxPeaks, cfg.halfWindow, cfg.threshold);

    summary << cfg.name << "\n";
    summary << "  histogram: bins=" << cfg.bins
            << ", range=[" << cfg.xmin << ", " << cfg.xmax << "]\n";
    summary << "  local maximum search: maxPeaks=" << cfg.maxPeaks
            << ", halfWindow=" << cfg.halfWindow
            << ", threshold=" << cfg.threshold << "\n";
    summary << "  candidates:";
    if (peaks.empty()) {
      summary << " none";
    } else {
      for (double peak : peaks) {
        summary << " " << peak;
      }
    }
    summary << "\n\n";

    std::cout << cfg.name << " candidates:";
    for (double peak : peaks) {
      std::cout << " " << peak;
    }
    std::cout << std::endl;

    const std::string pngPath =
      std::string(outDir) + "/" + cfg.name + "_candidates.png";
    drawHistogramWithPeaks(hist, peaks, pngPath);
  }

  std::cout << "Wrote summary: " << summaryPath << std::endl;
}
