// parameter_addition_test.C
//
// Aggressive derived-parameter test for the hodoscope fits.
//
// This macro does not refit the data. It reads the saved fit ROOT files and
// extracts additional parameters that are easier to discuss physically:
//   - Gaussian FWHM and relative resolution,
//   - component area and area fraction,
//   - adjacent peak spacing,
//   - Landau-tail MPV, width, area, and tail fraction.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/parameter_addition_test.C
//
// Output:
//   outputs/parameter_addition_test/parameter_addition_test.root
//   outputs/parameter_addition_test/parameter_addition_test_summary.txt
//   outputs/parameter_addition_test/*.png

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TMath.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct Peak {
  int index;
  double amplitude;
  double mean;
  double sigma;
  double area;
};

struct ComponentRow {
  std::string model;
  std::string branch;
  std::string component;
  int index;
  double amplitude;
  double position;
  double sigma;
  double fwhm;
  double sigmaResolution;
  double fwhmResolution;
  double area;
  double areaFraction;
  double chi2Ndf;
};

struct DistanceRow {
  std::string model;
  std::string branch;
  int fromPeak;
  int toPeak;
  double fromMean;
  double toMean;
  double delta;
};

void copyString(char* target, std::size_t size, const std::string& value)
{
  std::snprintf(target, size, "%s", value.c_str());
}

TF1* makeComponent(const char* name,
                   const char* formula,
                   const TF1* fit,
                   int firstParameter,
                   double xmin,
                   double xmax)
{
  auto* component = new TF1(name, formula, xmin, xmax);
  component->SetParameters(fit->GetParameter(firstParameter + 0),
                           fit->GetParameter(firstParameter + 1),
                           fit->GetParameter(firstParameter + 2));
  return component;
}

std::vector<Peak> sortedGaussianPeaks(const TF1* fit, int nGaussians, double binWidth)
{
  std::vector<Peak> peaks;
  peaks.reserve(nGaussians);

  for (int i = 0; i < nGaussians; ++i) {
    const int p = 3 * i;
    const double amplitude = fit->GetParameter(p + 0);
    const double mean = fit->GetParameter(p + 1);
    const double sigma = fit->GetParameter(p + 2);
    const double area = amplitude * sigma * TMath::Sqrt(TMath::TwoPi()) / binWidth;
    peaks.push_back({i + 1, amplitude, mean, sigma, area});
  }

  std::sort(peaks.begin(),
            peaks.end(),
            [](const Peak& a, const Peak& b) {
              return a.mean < b.mean;
            });
  return peaks;
}

void styleHistogram(TH1D* hist, const char* yTitle)
{
  hist->SetStats(false);
  hist->GetYaxis()->SetTitle(yTitle);
  hist->GetXaxis()->SetLabelSize(0.045);
  hist->GetYaxis()->SetLabelSize(0.04);
  hist->GetYaxis()->SetTitleSize(0.045);
  hist->GetYaxis()->SetTitleOffset(1.2);
  hist->SetLineColor(kBlack);
  hist->SetLineWidth(2);
  hist->SetFillColor(kAzure - 9);
}

void saveCanvas(TCanvas& canvas, const std::string& pngPath)
{
  canvas.Write();
  canvas.SaveAs(pngPath.c_str());
}

std::vector<ComponentRow> gaussianRows(const std::vector<ComponentRow>& rows,
                                       const std::string& model,
                                       const std::string& branch)
{
  std::vector<ComponentRow> selected;
  for (const auto& row : rows) {
    if (row.model == model && row.branch == branch && row.component == "gaussian") {
      selected.push_back(row);
    }
  }
  std::sort(selected.begin(),
            selected.end(),
            [](const ComponentRow& a, const ComponentRow& b) {
              return a.position < b.position;
            });
  return selected;
}

std::vector<DistanceRow> distanceRows(const std::vector<DistanceRow>& rows,
                                      const std::string& model,
                                      const std::string& branch)
{
  std::vector<DistanceRow> selected;
  for (const auto& row : rows) {
    if (row.model == model && row.branch == branch) {
      selected.push_back(row);
    }
  }
  std::sort(selected.begin(),
            selected.end(),
            [](const DistanceRow& a, const DistanceRow& b) {
              return a.fromPeak < b.fromPeak;
            });
  return selected;
}

void drawChi2Comparison(const std::vector<ComponentRow>& rows, const std::string& outDir)
{
  const std::vector<std::string> branches = {"peakADC1", "peakADC2", "peakADC3"};
  const std::vector<std::string> models = {"multi_gaussian", "gaussian_plus_tail"};

  TH1D hist("h_parameter_test_chi2_ndf", "Fit quality comparison", 6, 0.5, 6.5);
  styleHistogram(&hist, "#chi^{2}/ndf");
  hist.SetFillColor(kTeal - 7);
  hist.SetMaximum(1.55);

  int bin = 1;
  for (const auto& branch : branches) {
    for (const auto& model : models) {
      for (const auto& row : rows) {
        if (row.branch == branch && row.model == model) {
          hist.SetBinContent(bin, row.chi2Ndf);
          hist.GetXaxis()->SetBinLabel(bin, Form("%s %s", branch.c_str(),
                                                 model == "multi_gaussian" ? "multi" : "tail"));
          ++bin;
          break;
        }
      }
    }
  }

  TCanvas canvas("c_parameter_test_chi2_ndf", "parameter test chi2/ndf", 1200, 760);
  canvas.SetGridy();
  canvas.SetBottomMargin(0.20);
  hist.Draw("bar2 text0");
  saveCanvas(canvas, outDir + "/parameter_addition_test_chi2_ndf.png");
}

void drawTailFraction(const std::vector<ComponentRow>& rows, const std::string& outDir)
{
  const std::vector<std::string> branches = {"peakADC1", "peakADC2", "peakADC3"};

  TH1D hist("h_parameter_test_tail_fraction", "Gaussian + Landau tail fraction", 3, 0.5, 3.5);
  styleHistogram(&hist, "Landau tail area fraction");
  hist.SetFillColor(kMagenta - 9);
  hist.SetMaximum(0.35);

  for (int i = 0; i < static_cast<int>(branches.size()); ++i) {
    hist.GetXaxis()->SetBinLabel(i + 1, branches[i].c_str());
    for (const auto& row : rows) {
      if (row.model == "gaussian_plus_tail" &&
          row.branch == branches[i] &&
          row.component == "landau_tail") {
        hist.SetBinContent(i + 1, row.areaFraction);
        break;
      }
    }
  }

  TCanvas canvas("c_parameter_test_tail_fraction", "parameter test tail fraction", 900, 720);
  canvas.SetGridy();
  canvas.SetBottomMargin(0.12);
  hist.Draw("bar2 text0");
  saveCanvas(canvas, outDir + "/parameter_addition_test_tail_fraction.png");
}

void drawGaussianSeries(const std::vector<ComponentRow>& rows,
                        const std::string& model,
                        const std::string& branch,
                        const std::string& quantity,
                        const std::string& yTitle,
                        const std::string& outDir)
{
  const auto selected = gaussianRows(rows, model, branch);
  if (selected.empty()) {
    return;
  }

  TH1D hist(Form("h_%s_%s_%s", model.c_str(), branch.c_str(), quantity.c_str()),
            Form("%s %s %s", branch.c_str(), model.c_str(), quantity.c_str()),
            selected.size(),
            0.5,
            selected.size() + 0.5);
  styleHistogram(&hist, yTitle.c_str());
  hist.SetFillColor(quantity == "fwhm_resolution" ? kOrange - 3 : kGreen - 7);

  double maxValue = 0.0;
  for (int i = 0; i < static_cast<int>(selected.size()); ++i) {
    double value = 0.0;
    if (quantity == "fwhm_resolution") {
      value = selected[i].fwhmResolution;
    } else if (quantity == "area_fraction") {
      value = selected[i].areaFraction;
    }
    hist.SetBinContent(i + 1, value);
    hist.GetXaxis()->SetBinLabel(i + 1, Form("G%d", i + 1));
    maxValue = std::max(maxValue, value);
  }
  hist.SetMaximum(maxValue * 1.35);

  TCanvas canvas(Form("c_%s_%s_%s", model.c_str(), branch.c_str(), quantity.c_str()),
                 Form("%s %s %s", branch.c_str(), model.c_str(), quantity.c_str()),
                 1000,
                 720);
  canvas.SetGridy();
  canvas.SetBottomMargin(0.12);
  hist.Draw("bar2 text0");
  saveCanvas(canvas, outDir + "/" + branch + "_" + model + "_" + quantity + ".png");
}

void drawDistanceSeries(const std::vector<DistanceRow>& rows,
                        const std::string& model,
                        const std::string& branch,
                        const std::string& outDir)
{
  const auto selected = distanceRows(rows, model, branch);
  if (selected.empty()) {
    return;
  }

  TH1D hist(Form("h_%s_%s_peak_delta", model.c_str(), branch.c_str()),
            Form("%s %s adjacent peak spacing", branch.c_str(), model.c_str()),
            selected.size(),
            0.5,
            selected.size() + 0.5);
  styleHistogram(&hist, "#Delta ADC");
  hist.SetFillColor(kViolet - 8);

  double maxValue = 0.0;
  for (int i = 0; i < static_cast<int>(selected.size()); ++i) {
    hist.SetBinContent(i + 1, selected[i].delta);
    hist.GetXaxis()->SetBinLabel(i + 1, Form("p%d-p%d",
                                             selected[i].toPeak,
                                             selected[i].fromPeak));
    maxValue = std::max(maxValue, selected[i].delta);
  }
  hist.SetMaximum(maxValue * 1.35);

  TCanvas canvas(Form("c_%s_%s_peak_delta", model.c_str(), branch.c_str()),
                 Form("%s %s peak spacing", branch.c_str(), model.c_str()),
                 1000,
                 720);
  canvas.SetGridy();
  canvas.SetBottomMargin(0.12);
  hist.Draw("bar2 text0");
  saveCanvas(canvas, outDir + "/" + branch + "_" + model + "_peak_delta.png");
}

void drawParameterPngs(const std::vector<ComponentRow>& components,
                       const std::vector<DistanceRow>& distances,
                       const std::string& outDir)
{
  drawChi2Comparison(components, outDir);
  drawTailFraction(components, outDir);

  const std::vector<std::string> branches = {"peakADC1", "peakADC2", "peakADC3"};
  const std::vector<std::string> models = {"multi_gaussian", "gaussian_plus_tail"};
  for (const auto& branch : branches) {
    for (const auto& model : models) {
      drawGaussianSeries(components,
                         model,
                         branch,
                         "fwhm_resolution",
                         "FWHM / mean",
                         outDir);
      drawGaussianSeries(components,
                         model,
                         branch,
                         "area_fraction",
                         "Gaussian area fraction",
                         outDir);
      drawDistanceSeries(distances, model, branch, outDir);
    }
  }
}

void collectModel(const char* model,
                  const char* inputPath,
                  bool hasLandauTail,
                  std::vector<ComponentRow>& components,
                  std::vector<DistanceRow>& distances,
                  std::ofstream& summary)
{
  TFile input(inputPath, "READ");
  if (input.IsZombie()) {
    std::cerr << "Cannot open input file: " << inputPath << std::endl;
    return;
  }

  const std::vector<std::string> branches = {"peakADC1", "peakADC2", "peakADC3"};
  summary << model << "\n";
  summary << "  input: " << inputPath << "\n\n";

  for (const auto& branch : branches) {
    auto* dir = dynamic_cast<TDirectory*>(input.Get(branch.c_str()));
    if (!dir) {
      std::cerr << "Missing directory " << branch << " in " << inputPath << std::endl;
      continue;
    }

    auto* fit = dynamic_cast<TF1*>(dir->Get(Form("%s_total_fit", branch.c_str())));
    auto* hist = dynamic_cast<TH1*>(dir->Get(Form("%s_fit_hist", branch.c_str())));
    if (!fit || !hist) {
      std::cerr << "Missing fit or fit histogram for " << branch << std::endl;
      continue;
    }

    double xmin = 0.0;
    double xmax = 0.0;
    fit->GetRange(xmin, xmax);
    const double binWidth = hist->GetXaxis()->GetBinWidth(1);
    const int nParameters = fit->GetNpar();
    const int nGaussians = hasLandauTail ? (nParameters - 3) / 3 : nParameters / 3;
    const double chi2Ndf = fit->GetNDF() > 0 ? fit->GetChisquare() / fit->GetNDF() : -1.0;

    std::vector<double> numericAreas;
    numericAreas.reserve(nGaussians + (hasLandauTail ? 1 : 0));
    double totalArea = 0.0;

    for (int i = 0; i < nGaussians; ++i) {
      const int p = 3 * i;
      auto* component = makeComponent(Form("tmp_%s_%s_gaus_%d", model, branch.c_str(), i + 1),
                                      "gaus",
                                      fit,
                                      p,
                                      xmin,
                                      xmax);
      const double area = component->Integral(xmin, xmax) / binWidth;
      numericAreas.push_back(area);
      totalArea += area;
      delete component;
    }

    double tailArea = 0.0;
    if (hasLandauTail) {
      const int tail = 3 * nGaussians;
      auto* component = makeComponent(Form("tmp_%s_%s_landau", model, branch.c_str()),
                                      "landau",
                                      fit,
                                      tail,
                                      xmin,
                                      xmax);
      tailArea = component->Integral(xmin, xmax) / binWidth;
      numericAreas.push_back(tailArea);
      totalArea += tailArea;
      delete component;
    }

    summary << "  " << branch << "\n";
    summary << "    chi2/ndf = " << chi2Ndf << "\n";

    for (int i = 0; i < nGaussians; ++i) {
      const int p = 3 * i;
      const double amplitude = fit->GetParameter(p + 0);
      const double mean = fit->GetParameter(p + 1);
      const double sigma = fit->GetParameter(p + 2);
      const double fwhm = 2.35482 * sigma;
      const double sigmaResolution = mean != 0.0 ? sigma / mean : -1.0;
      const double fwhmResolution = mean != 0.0 ? fwhm / mean : -1.0;
      const double fraction = totalArea > 0.0 ? numericAreas[i] / totalArea : -1.0;

      components.push_back({model,
                            branch,
                            "gaussian",
                            i + 1,
                            amplitude,
                            mean,
                            sigma,
                            fwhm,
                            sigmaResolution,
                            fwhmResolution,
                            numericAreas[i],
                            fraction,
                            chi2Ndf});

      summary << "    G" << i + 1
              << ": mean=" << mean
              << ", sigma=" << sigma
              << ", FWHM=" << fwhm
              << ", FWHM/mean=" << fwhmResolution
              << ", area_fraction=" << fraction << "\n";
    }

    if (hasLandauTail) {
      const int tail = 3 * nGaussians;
      const double amplitude = fit->GetParameter(tail + 0);
      const double mpv = fit->GetParameter(tail + 1);
      const double sigma = fit->GetParameter(tail + 2);
      const double fraction = totalArea > 0.0 ? tailArea / totalArea : -1.0;

      components.push_back({model,
                            branch,
                            "landau_tail",
                            nGaussians + 1,
                            amplitude,
                            mpv,
                            sigma,
                            -1.0,
                            -1.0,
                            -1.0,
                            tailArea,
                            fraction,
                            chi2Ndf});

      summary << "    Landau tail"
              << ": MPV=" << mpv
              << ", sigma=" << sigma
              << ", area_fraction=" << fraction << "\n";
    }

    const auto peaks = sortedGaussianPeaks(fit, nGaussians, binWidth);
    for (std::size_t i = 0; i + 1 < peaks.size(); ++i) {
      const double delta = peaks[i + 1].mean - peaks[i].mean;
      distances.push_back({model,
                           branch,
                           static_cast<int>(i + 1),
                           static_cast<int>(i + 2),
                           peaks[i].mean,
                           peaks[i + 1].mean,
                           delta});
      summary << "    delta peak" << i + 1 << "->peak" << i + 2
              << " = " << delta << "\n";
    }

    summary << "\n";
  }
}

} // namespace

void parameter_addition_test(
  const char* multiPath = "outputs/multi_gaussian/multi_gaussian_fits.root",
  const char* tailPath = "outputs/gaussian_plus_tail/gaussian_plus_tail_fits.root",
  const char* outDir = "outputs/parameter_addition_test")
{
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetPaintTextFormat(".3g");
  gSystem->mkdir(outDir, true);

  const std::string summaryPath = std::string(outDir) + "/parameter_addition_test_summary.txt";
  const std::string rootPath = std::string(outDir) + "/parameter_addition_test.root";

  std::vector<ComponentRow> components;
  std::vector<DistanceRow> distances;

  std::ofstream summary(summaryPath);
  summary << "Hodoscope parameter addition test\n";
  summary << "Derived parameters from saved fit results.\n\n";

  collectModel("multi_gaussian", multiPath, false, components, distances, summary);
  collectModel("gaussian_plus_tail", tailPath, true, components, distances, summary);

  TFile output(rootPath.c_str(), "RECREATE");
  if (output.IsZombie()) {
    std::cerr << "Cannot create output ROOT file: " << rootPath << std::endl;
    return;
  }

  char model[64];
  char branch[64];
  char component[64];
  int index = 0;
  double amplitude = 0.0;
  double position = 0.0;
  double sigma = 0.0;
  double fwhm = 0.0;
  double sigmaResolution = 0.0;
  double fwhmResolution = 0.0;
  double area = 0.0;
  double areaFraction = 0.0;
  double chi2Ndf = 0.0;

  TTree componentTree("component_parameters",
                      "Derived Gaussian and Landau-tail component parameters");
  componentTree.Branch("model", model, "model/C");
  componentTree.Branch("branch", branch, "branch/C");
  componentTree.Branch("component", component, "component/C");
  componentTree.Branch("index", &index, "index/I");
  componentTree.Branch("amplitude", &amplitude, "amplitude/D");
  componentTree.Branch("position", &position, "position/D");
  componentTree.Branch("sigma", &sigma, "sigma/D");
  componentTree.Branch("fwhm", &fwhm, "fwhm/D");
  componentTree.Branch("sigma_resolution", &sigmaResolution, "sigma_resolution/D");
  componentTree.Branch("fwhm_resolution", &fwhmResolution, "fwhm_resolution/D");
  componentTree.Branch("area", &area, "area/D");
  componentTree.Branch("area_fraction", &areaFraction, "area_fraction/D");
  componentTree.Branch("chi2_ndf", &chi2Ndf, "chi2_ndf/D");

  for (const auto& row : components) {
    copyString(model, sizeof(model), row.model);
    copyString(branch, sizeof(branch), row.branch);
    copyString(component, sizeof(component), row.component);
    index = row.index;
    amplitude = row.amplitude;
    position = row.position;
    sigma = row.sigma;
    fwhm = row.fwhm;
    sigmaResolution = row.sigmaResolution;
    fwhmResolution = row.fwhmResolution;
    area = row.area;
    areaFraction = row.areaFraction;
    chi2Ndf = row.chi2Ndf;
    componentTree.Fill();
  }

  int fromPeak = 0;
  int toPeak = 0;
  double fromMean = 0.0;
  double toMean = 0.0;
  double delta = 0.0;

  TTree distanceTree("peak_distances", "Adjacent Gaussian peak distances");
  distanceTree.Branch("model", model, "model/C");
  distanceTree.Branch("branch", branch, "branch/C");
  distanceTree.Branch("from_peak", &fromPeak, "from_peak/I");
  distanceTree.Branch("to_peak", &toPeak, "to_peak/I");
  distanceTree.Branch("from_mean", &fromMean, "from_mean/D");
  distanceTree.Branch("to_mean", &toMean, "to_mean/D");
  distanceTree.Branch("delta", &delta, "delta/D");

  for (const auto& row : distances) {
    copyString(model, sizeof(model), row.model);
    copyString(branch, sizeof(branch), row.branch);
    fromPeak = row.fromPeak;
    toPeak = row.toPeak;
    fromMean = row.fromMean;
    toMean = row.toMean;
    delta = row.delta;
    distanceTree.Fill();
  }

  componentTree.Write();
  distanceTree.Write();
  drawParameterPngs(components, distances, outDir);
  output.Close();

  std::cout << "Wrote " << rootPath << std::endl;
  std::cout << "Wrote " << summaryPath << std::endl;
}
