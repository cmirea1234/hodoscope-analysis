// aggregate_run_parameters.C
//
// Collect derived fit parameters from every run-specific
// parameter_addition_test.root file and draw run-wide comparison plots.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/aggregate_run_parameters.C
//
// Output:
//   outputs/run_summaries/aggregate_parameters/aggregate_run_parameters.root
//   outputs/run_summaries/aggregate_parameters/aggregate_run_parameters_summary.txt
//   outputs/run_summaries/aggregate_parameters/*.png

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <dirent.h>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace {

const std::vector<std::string> kBranches = {"peakADC1", "peakADC2", "peakADC3"};
const std::vector<std::string> kModels = {"multi_gaussian", "gaussian_plus_tail"};

struct AggregateStore {
  std::map<std::string, TH1D*> deltaHists;
  std::map<std::string, TH1D*> resolutionHists;
  std::map<std::string, std::vector<double>> chi2Values;
  std::map<std::string, std::vector<double>> tailFractions;
  std::map<std::string, std::map<int, std::vector<double>>> deltaByIndex;
};

std::string key(const std::string& model, const std::string& branch)
{
  return model + "_" + branch;
}

std::vector<std::string> listRunDirectories(const std::string& runsDir)
{
  std::vector<std::string> runs;
  DIR* dir = opendir(runsDir.c_str());
  if (!dir) {
    return runs;
  }

  while (auto* entry = readdir(dir)) {
    const std::string name = entry->d_name;
    if (name.rfind("run_", 0) == 0) {
      runs.push_back(name);
    }
  }
  closedir(dir);
  std::sort(runs.begin(), runs.end());
  return runs;
}

double mean(const std::vector<double>& values)
{
  if (values.empty()) {
    return 0.0;
  }
  return std::accumulate(values.begin(), values.end(), 0.0) / values.size();
}

double rms(const std::vector<double>& values)
{
  if (values.size() < 2) {
    return 0.0;
  }
  const double m = mean(values);
  double sum = 0.0;
  for (double value : values) {
    sum += (value - m) * (value - m);
  }
  return std::sqrt(sum / (values.size() - 1));
}

void setupHists(AggregateStore& store)
{
  for (const auto& branch : kBranches) {
    for (const auto& model : kModels) {
      const std::string name = key(model, branch);

      auto* delta = new TH1D(Form("h_delta_%s", name.c_str()),
                             Form("%s %s peak spacing", branch.c_str(), model.c_str()),
                             70,
                             0.0,
                             35.0);
      delta->GetXaxis()->SetTitle("#Delta ADC between adjacent peaks");
      delta->GetYaxis()->SetTitle("entries");
      delta->SetStats(false);
      store.deltaHists[name] = delta;

      auto* resolution = new TH1D(Form("h_fwhm_resolution_%s", name.c_str()),
                                  Form("%s %s FWHM/mean", branch.c_str(), model.c_str()),
                                  80,
                                  0.0,
                                  0.8);
      resolution->GetXaxis()->SetTitle("FWHM / mean");
      resolution->GetYaxis()->SetTitle("Gaussian peaks");
      resolution->SetStats(false);
      store.resolutionHists[name] = resolution;
    }
  }
}

void collectRun(const std::string& runName,
                const std::string& path,
                AggregateStore& store,
                std::ofstream& summary)
{
  TFile file(path.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "Cannot open " << path << std::endl;
    return;
  }

  auto* components = dynamic_cast<TTree*>(file.Get("component_parameters"));
  auto* distances = dynamic_cast<TTree*>(file.Get("peak_distances"));
  if (!components || !distances) {
    std::cerr << "Missing trees in " << path << std::endl;
    return;
  }

  char model[64];
  char branch[64];
  char component[64];
  int index = 0;
  double fwhmResolution = 0.0;
  double areaFraction = 0.0;
  double chi2Ndf = 0.0;

  components->SetBranchAddress("model", model);
  components->SetBranchAddress("branch", branch);
  components->SetBranchAddress("component", component);
  components->SetBranchAddress("index", &index);
  components->SetBranchAddress("fwhm_resolution", &fwhmResolution);
  components->SetBranchAddress("area_fraction", &areaFraction);
  components->SetBranchAddress("chi2_ndf", &chi2Ndf);

  std::map<std::string, bool> chi2Recorded;
  for (Long64_t i = 0; i < components->GetEntries(); ++i) {
    components->GetEntry(i);
    const std::string modelName = model;
    const std::string branchName = branch;
    const std::string componentName = component;
    const std::string modelBranch = key(modelName, branchName);

    if (!chi2Recorded[modelBranch]) {
      store.chi2Values[modelBranch].push_back(chi2Ndf);
      chi2Recorded[modelBranch] = true;
    }

    if (componentName == "gaussian") {
      auto found = store.resolutionHists.find(modelBranch);
      if (found != store.resolutionHists.end() && fwhmResolution > 0.0) {
        found->second->Fill(fwhmResolution);
      }
    } else if (componentName == "landau_tail") {
      store.tailFractions[branchName].push_back(areaFraction);
    }
  }

  int fromPeak = 0;
  double delta = 0.0;
  distances->SetBranchAddress("model", model);
  distances->SetBranchAddress("branch", branch);
  distances->SetBranchAddress("from_peak", &fromPeak);
  distances->SetBranchAddress("delta", &delta);

  for (Long64_t i = 0; i < distances->GetEntries(); ++i) {
    distances->GetEntry(i);
    const std::string modelName = model;
    const std::string branchName = branch;
    const std::string modelBranch = key(modelName, branchName);
    auto found = store.deltaHists.find(modelBranch);
    if (found != store.deltaHists.end() && delta > 0.0) {
      found->second->Fill(delta);
      store.deltaByIndex[modelBranch][fromPeak].push_back(delta);
    }
  }

  summary << runName << " collected from " << path << "\n";
}

void setModelStyle(TH1D* hist, const std::string& model)
{
  hist->SetLineWidth(3);
  hist->SetFillStyle(0);
  if (model == "multi_gaussian") {
    hist->SetLineColor(kBlue + 1);
  } else {
    hist->SetLineColor(kRed + 1);
  }
}

void drawModelOverlay(TH1D* multi,
                      TH1D* tail,
                      const std::string& title,
                      const std::string& pngPath)
{
  setModelStyle(multi, "multi_gaussian");
  setModelStyle(tail, "gaussian_plus_tail");

  const double ymax = std::max(multi->GetMaximum(), tail->GetMaximum()) * 1.25;
  multi->SetMaximum(ymax > 0.0 ? ymax : 1.0);
  tail->SetMaximum(ymax > 0.0 ? ymax : 1.0);
  multi->SetTitle(title.c_str());

  TCanvas canvas(("c_" + title).c_str(), title.c_str(), 1050, 760);
  canvas.SetGrid();
  multi->Draw("hist");
  tail->Draw("hist same");

  TLegend legend(0.62, 0.74, 0.88, 0.88);
  legend.AddEntry(multi, "multi-Gaussian", "l");
  legend.AddEntry(tail, "Gaussian + Landau tail", "l");
  legend.Draw();
  canvas.SaveAs(pngPath.c_str());
}

void drawChi2Mean(const AggregateStore& store, const std::string& outDir)
{
  TH1D hist("h_mean_chi2_ndf_all_runs", "Mean fit quality over all runs", 6, 0.5, 6.5);
  hist.SetStats(false);
  hist.GetYaxis()->SetTitle("mean #chi^{2}/ndf");
  hist.SetFillColor(kTeal - 7);

  int bin = 1;
  for (const auto& branch : kBranches) {
    for (const auto& model : kModels) {
      const auto values = store.chi2Values.find(key(model, branch));
      const double value = values != store.chi2Values.end() ? mean(values->second) : 0.0;
      hist.SetBinContent(bin, value);
      hist.GetXaxis()->SetBinLabel(bin, Form("%s %s",
                                             branch.c_str(),
                                             model == "multi_gaussian" ? "multi" : "tail"));
      ++bin;
    }
  }

  TCanvas canvas("c_mean_chi2_ndf_all_runs", "mean chi2/ndf", 1200, 760);
  canvas.SetGridy();
  canvas.SetBottomMargin(0.20);
  hist.Draw("bar2 text0");
  canvas.SaveAs((outDir + "/all_runs_mean_chi2_ndf.png").c_str());
}

void drawTailFractionSummary(const AggregateStore& store, const std::string& outDir)
{
  TH1D hist("h_mean_tail_fraction_all_runs",
            "Mean Landau-tail area fraction over all runs",
            3,
            0.5,
            3.5);
  hist.SetStats(false);
  hist.GetYaxis()->SetTitle("mean tail area fraction");
  hist.SetFillColor(kMagenta - 9);

  for (int i = 0; i < static_cast<int>(kBranches.size()); ++i) {
    const auto found = store.tailFractions.find(kBranches[i]);
    const double value = found != store.tailFractions.end() ? mean(found->second) : 0.0;
    hist.SetBinContent(i + 1, value);
    hist.GetXaxis()->SetBinLabel(i + 1, kBranches[i].c_str());
  }

  TCanvas canvas("c_mean_tail_fraction_all_runs", "mean tail fraction", 950, 720);
  canvas.SetGridy();
  hist.Draw("bar2 text0");
  canvas.SaveAs((outDir + "/all_runs_mean_tail_fraction.png").c_str());
}

TGraphErrors* makeDeltaGraph(const std::map<int, std::vector<double>>& valuesByIndex,
                             const std::string& name,
                             int color)
{
  auto* graph = new TGraphErrors();
  graph->SetName(name.c_str());
  graph->SetLineColor(color);
  graph->SetMarkerColor(color);
  graph->SetLineWidth(3);
  graph->SetMarkerStyle(20);

  int point = 0;
  for (const auto& item : valuesByIndex) {
    graph->SetPoint(point, item.first, mean(item.second));
    graph->SetPointError(point, 0.0, rms(item.second));
    ++point;
  }
  return graph;
}

void drawDeltaByIndex(const AggregateStore& store,
                      const std::string& branch,
                      const std::string& outDir)
{
  const auto multiIt = store.deltaByIndex.find(key("multi_gaussian", branch));
  const auto tailIt = store.deltaByIndex.find(key("gaussian_plus_tail", branch));
  if (multiIt == store.deltaByIndex.end() || tailIt == store.deltaByIndex.end()) {
    return;
  }

  auto* multi = makeDeltaGraph(multiIt->second, ("g_delta_index_multi_" + branch).c_str(), kBlue + 1);
  auto* tail = makeDeltaGraph(tailIt->second, ("g_delta_index_tail_" + branch).c_str(), kRed + 1);

  TCanvas canvas(("c_delta_index_" + branch).c_str(),
                 (branch + " peak spacing by index").c_str(),
                 1050,
                 760);
  canvas.SetGrid();

  TH1D frame(("h_delta_index_frame_" + branch).c_str(),
             (branch + " mean adjacent peak spacing over runs").c_str(),
             8,
             0.5,
             8.5);
  frame.SetStats(false);
  frame.GetXaxis()->SetTitle("adjacent peak interval index");
  frame.GetYaxis()->SetTitle("mean #Delta ADC across runs");
  frame.SetMinimum(0.0);
  frame.SetMaximum(40.0);
  frame.Draw();
  multi->Draw("P same");
  tail->Draw("P same");

  TLegend legend(0.62, 0.74, 0.88, 0.88);
  legend.AddEntry(multi, "multi-Gaussian", "lp");
  legend.AddEntry(tail, "Gaussian + Landau tail", "lp");
  legend.Draw();

  canvas.SaveAs((outDir + "/" + branch + "_peak_delta_by_index.png").c_str());
  delete multi;
  delete tail;
}

} // namespace

void aggregate_run_parameters(const char* runsDir = "outputs/runs",
                              const char* outDir = "outputs/run_summaries/aggregate_parameters")
{
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetPaintTextFormat(".3g");
  gSystem->mkdir(outDir, true);

  AggregateStore store;
  setupHists(store);

  const std::string summaryPath = std::string(outDir) + "/aggregate_run_parameters_summary.txt";
  std::ofstream summary(summaryPath);
  summary << "Aggregate hodoscope parameter summary\n";
  summary << "Input run directory: " << runsDir << "\n\n";

  const auto runs = listRunDirectories(runsDir);
  for (const auto& run : runs) {
    const std::string path = std::string(runsDir) + "/" + run +
                             "/parameter_addition_test/parameter_addition_test.root";
    collectRun(run, path, store, summary);
  }

  summary << "\nModel summaries\n";
  for (const auto& branch : kBranches) {
    for (const auto& model : kModels) {
      const std::string modelBranch = key(model, branch);
      summary << branch << " " << model
              << ": mean_chi2_ndf=" << mean(store.chi2Values[modelBranch])
              << ", rms_chi2_ndf=" << rms(store.chi2Values[modelBranch])
              << ", mean_peak_delta=" << store.deltaHists[modelBranch]->GetMean()
              << ", rms_peak_delta=" << store.deltaHists[modelBranch]->GetRMS()
              << ", mean_fwhm_resolution=" << store.resolutionHists[modelBranch]->GetMean()
              << "\n";
    }
    summary << branch
            << " gaussian_plus_tail"
            << ": mean_tail_fraction=" << mean(store.tailFractions[branch])
            << ", rms_tail_fraction=" << rms(store.tailFractions[branch])
            << "\n";
  }

  TFile output((std::string(outDir) + "/aggregate_run_parameters.root").c_str(), "RECREATE");
  for (const auto& branch : kBranches) {
    drawModelOverlay(store.deltaHists[key("multi_gaussian", branch)],
                     store.deltaHists[key("gaussian_plus_tail", branch)],
                     branch + " all-run peak spacing distribution",
                     std::string(outDir) + "/" + branch + "_all_runs_peak_delta_distribution.png");
    drawModelOverlay(store.resolutionHists[key("multi_gaussian", branch)],
                     store.resolutionHists[key("gaussian_plus_tail", branch)],
                     branch + " all-run FWHM/mean distribution",
                     std::string(outDir) + "/" + branch + "_all_runs_fwhm_resolution_distribution.png");
    drawDeltaByIndex(store, branch, outDir);
  }

  drawChi2Mean(store, outDir);
  drawTailFractionSummary(store, outDir);

  for (auto& item : store.deltaHists) {
    item.second->Write();
  }
  for (auto& item : store.resolutionHists) {
    item.second->Write();
  }
  output.Close();

  std::cout << "Wrote " << outDir << "/aggregate_run_parameters.root" << std::endl;
  std::cout << "Wrote " << summaryPath << std::endl;
}
