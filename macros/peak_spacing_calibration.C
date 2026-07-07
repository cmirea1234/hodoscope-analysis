// peak_spacing_calibration.C
//
// Convert fitted Gaussian peak positions into simple channel calibration
// parameters over all runs:
//
//   ADC_peak = pedestal + gain * peak_index
//
// The gain is the average ADC spacing per peak step. Residual RMS shows how
// linear the peak positions are after the straight-line calibration.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q macros/peak_spacing_calibration.C
//
// Output:
//   outputs/run_summaries/peak_calibration/peak_spacing_calibration.root
//   outputs/run_summaries/peak_calibration/peak_spacing_calibration_summary.txt
//   outputs/run_summaries/peak_calibration/*.png

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TGraph.h>
#include <TGraphErrors.h>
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
#include <sstream>
#include <string>
#include <vector>

namespace {

const std::vector<std::string> kBranches = {"peakADC1", "peakADC2", "peakADC3"};
const std::vector<std::string> kModels = {"multi_gaussian", "gaussian_plus_tail"};

struct PeakPoint {
  int index;
  double position;
};

struct CalibRow {
  std::string run;
  double runNumber;
  double hodoscopeChannel;
  std::string branch;
  std::string model;
  int nPeaks;
  double pedestal;
  double gain;
  double residualRms;
  double chi2Ndf;
};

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

double runNumberFromLabel(const std::string& run)
{
  const std::string prefix = "run_";
  const std::string value = run.rfind(prefix, 0) == 0 ? run.substr(prefix.size()) : run;
  const auto pos = value.find('_');
  return std::atof((pos == std::string::npos ? value : value.substr(0, pos)).c_str());
}

std::string runLabelFromTriplet(int run1, int run2, int run3)
{
  return Form("run_%d_%d_%d", run1, run2, run3);
}

std::map<std::string, double> readRunChannelMap(const std::string& path)
{
  std::map<std::string, double> channels;
  std::ifstream input(path);
  if (!input) {
    std::cerr << "Cannot open run-channel map: " << path << std::endl;
    return channels;
  }

  std::string line;
  while (std::getline(input, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream stream(line);
    int run1 = 0;
    int run2 = 0;
    int run3 = 0;
    int plane = 0;
    int channel = 0;
    if (stream >> run1 >> run2 >> run3 >> plane >> channel) {
      channels[runLabelFromTriplet(run1, run2, run3)] = channel;
    }
  }
  return channels;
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

void copyString(char* target, std::size_t size, const std::string& value)
{
  std::snprintf(target, size, "%s", value.c_str());
}

CalibRow fitCalibration(const std::string& run,
                        double hodoscopeChannel,
                        const std::string& branch,
                        const std::string& model,
                        std::vector<PeakPoint> peaks)
{
  std::sort(peaks.begin(),
            peaks.end(),
            [](const PeakPoint& a, const PeakPoint& b) {
              return a.position < b.position;
            });

  TGraph graph;
  for (int i = 0; i < static_cast<int>(peaks.size()); ++i) {
    graph.SetPoint(i, i + 1, peaks[i].position);
  }

  TF1 line("line", "[0]+[1]*x", 1.0, peaks.size());
  line.SetParameters(peaks.front().position, 20.0);
  graph.Fit(&line, "Q0");

  double residualSum = 0.0;
  for (int i = 0; i < static_cast<int>(peaks.size()); ++i) {
    const double x = i + 1;
    const double residual = peaks[i].position - line.Eval(x);
    residualSum += residual * residual;
  }
  const double residualRms = peaks.empty() ? 0.0 : std::sqrt(residualSum / peaks.size());

  return {run,
          runNumberFromLabel(run),
          hodoscopeChannel,
          branch,
          model,
          static_cast<int>(peaks.size()),
          line.GetParameter(0),
          line.GetParameter(1),
          residualRms,
          line.GetNDF() > 0 ? line.GetChisquare() / line.GetNDF() : 0.0};
}

std::vector<CalibRow> collectCalibrations(const std::string& runsDir,
                                          const std::map<std::string, double>& channelMap)
{
  std::vector<CalibRow> rows;
  const auto runs = listRunDirectories(runsDir);

  for (const auto& run : runs) {
    const auto channelFound = channelMap.find(run);
    const double hodoscopeChannel =
      channelFound != channelMap.end() ? channelFound->second : runNumberFromLabel(run);

    const std::string path = runsDir + "/" + run +
                             "/parameter_addition_test/parameter_addition_test.root";
    TFile file(path.c_str(), "READ");
    if (file.IsZombie()) {
      std::cerr << "Cannot open " << path << std::endl;
      continue;
    }

    auto* tree = dynamic_cast<TTree*>(file.Get("component_parameters"));
    if (!tree) {
      std::cerr << "Missing component_parameters in " << path << std::endl;
      continue;
    }

    char model[64];
    char branch[64];
    char component[64];
    int index = 0;
    double position = 0.0;

    tree->SetBranchAddress("model", model);
    tree->SetBranchAddress("branch", branch);
    tree->SetBranchAddress("component", component);
    tree->SetBranchAddress("index", &index);
    tree->SetBranchAddress("position", &position);

    std::map<std::string, std::vector<PeakPoint>> peakMap;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
      tree->GetEntry(i);
      if (std::strcmp(component, "gaussian") != 0) {
        continue;
      }
      const std::string mapKey = std::string(model) + "|" + std::string(branch);
      peakMap[mapKey].push_back({index, position});
    }

    for (const auto& branchName : kBranches) {
      for (const auto& modelName : kModels) {
        const std::string mapKey = modelName + "|" + branchName;
        const auto found = peakMap.find(mapKey);
        if (found == peakMap.end() || found->second.size() < 3) {
          continue;
        }
        rows.push_back(fitCalibration(run, hodoscopeChannel, branchName, modelName, found->second));
      }
    }
  }

  std::sort(rows.begin(),
            rows.end(),
            [](const CalibRow& a, const CalibRow& b) {
              if (a.branch != b.branch) {
                return a.branch < b.branch;
              }
              if (a.model != b.model) {
                return a.model < b.model;
              }
              return a.hodoscopeChannel < b.hodoscopeChannel;
            });
  return rows;
}

std::vector<CalibRow> selectRows(const std::vector<CalibRow>& rows,
                                 const std::string& branch,
                                 const std::string& model)
{
  std::vector<CalibRow> selected;
  for (const auto& row : rows) {
    if (row.branch == branch && row.model == model) {
      selected.push_back(row);
    }
  }
  std::sort(selected.begin(),
            selected.end(),
            [](const CalibRow& a, const CalibRow& b) {
              return a.hodoscopeChannel < b.hodoscopeChannel;
            });
  return selected;
}

TGraph* makeGraph(const std::vector<CalibRow>& rows,
                  const std::string& name,
                  const std::string& quantity,
                  bool useHodoscopeChannel,
                  int color)
{
  std::vector<CalibRow> ordered = rows;
  std::sort(ordered.begin(),
            ordered.end(),
            [useHodoscopeChannel](const CalibRow& a, const CalibRow& b) {
              return useHodoscopeChannel
                ? a.hodoscopeChannel < b.hodoscopeChannel
                : a.runNumber < b.runNumber;
            });

  auto* graph = new TGraph();
  graph->SetName(name.c_str());
  graph->SetLineColor(color);
  graph->SetMarkerColor(color);
  graph->SetLineWidth(2);
  graph->SetMarkerStyle(20);

  for (int i = 0; i < static_cast<int>(ordered.size()); ++i) {
    double y = 0.0;
    if (quantity == "gain") {
      y = ordered[i].gain;
    } else if (quantity == "pedestal") {
      y = ordered[i].pedestal;
    } else if (quantity == "residual") {
      y = ordered[i].residualRms;
    }
    graph->SetPoint(i, useHodoscopeChannel ? ordered[i].hodoscopeChannel : ordered[i].runNumber, y);
  }
  return graph;
}

void drawRunComparison(const std::vector<CalibRow>& rows,
                       const std::string& branch,
                       const std::string& quantity,
                       const std::string& yTitle,
                       const std::string& outDir)
{
  const auto multiRows = selectRows(rows, branch, "multi_gaussian");
  const auto tailRows = selectRows(rows, branch, "gaussian_plus_tail");
  if (multiRows.empty() || tailRows.empty()) {
    return;
  }

  auto* multi = makeGraph(multiRows, ("g_multi_" + branch + "_" + quantity).c_str(), quantity, false, kBlue + 1);
  auto* tail = makeGraph(tailRows, ("g_tail_" + branch + "_" + quantity).c_str(), quantity, false, kRed + 1);

  double xmin = rows.front().runNumber;
  double xmax = rows.front().runNumber;
  double ymin = 1.0e9;
  double ymax = -1.0e9;
  for (const auto& row : rows) {
    xmin = std::min(xmin, row.runNumber);
    xmax = std::max(xmax, row.runNumber);
    if (row.branch != branch) {
      continue;
    }
    double y = quantity == "gain" ? row.gain : (quantity == "pedestal" ? row.pedestal : row.residualRms);
    ymin = std::min(ymin, y);
    ymax = std::max(ymax, y);
  }
  const double margin = std::max((ymax - ymin) * 0.15, 1.0);

  TCanvas canvas(("c_" + branch + "_" + quantity + "_vs_run").c_str(),
                 (branch + " " + quantity + " vs run").c_str(),
                 1100,
                 760);
  canvas.SetGrid();

  TH1D frame(("h_frame_" + branch + "_" + quantity).c_str(),
             (branch + " " + quantity + " vs run").c_str(),
             100,
             xmin - 5.0,
             xmax + 5.0);
  frame.SetStats(false);
  frame.GetXaxis()->SetTitle("first run number");
  frame.GetYaxis()->SetTitle(yTitle.c_str());
  frame.SetMinimum(ymin - margin);
  frame.SetMaximum(ymax + margin);
  frame.Draw();

  multi->Draw("LP same");
  tail->Draw("LP same");

  TLegend legend(0.62, 0.74, 0.88, 0.88);
  legend.AddEntry(multi, "multi-Gaussian", "lp");
  legend.AddEntry(tail, "Gaussian + Landau tail", "lp");
  legend.Draw();

  const std::string runDir = outDir + "/by_run";
  gSystem->mkdir(runDir.c_str(), true);
  canvas.SaveAs((runDir + "/" + branch + "_" + quantity + "_vs_run.png").c_str());
  delete multi;
  delete tail;
}

void drawHodoscopeChannelComparison(const std::vector<CalibRow>& rows,
                                    const std::string& branch,
                                    const std::string& quantity,
                                    const std::string& yTitle,
                                    const std::string& outDir)
{
  const auto multiRows = selectRows(rows, branch, "multi_gaussian");
  const auto tailRows = selectRows(rows, branch, "gaussian_plus_tail");
  if (multiRows.empty() || tailRows.empty()) {
    return;
  }

  auto* multi = makeGraph(multiRows,
                          ("g_multi_" + branch + "_" + quantity + "_vs_hodoscope_channel").c_str(),
                          quantity,
                          true,
                          kBlue + 1);
  auto* tail = makeGraph(tailRows,
                         ("g_tail_" + branch + "_" + quantity + "_vs_hodoscope_channel").c_str(),
                         quantity,
                         true,
                         kRed + 1);

  double ymin = 1.0e9;
  double ymax = -1.0e9;
  for (const auto& row : rows) {
    if (row.branch != branch) {
      continue;
    }
    const double y = quantity == "gain" ? row.gain : (quantity == "pedestal" ? row.pedestal : row.residualRms);
    ymin = std::min(ymin, y);
    ymax = std::max(ymax, y);
  }
  const double margin = std::max((ymax - ymin) * 0.15, 1.0);

  TCanvas canvas(("c_" + branch + "_" + quantity + "_vs_hodoscope_channel").c_str(),
                 (branch + " " + quantity + " vs hodoscope channel").c_str(),
                 1100,
                 760);
  canvas.SetGrid();

  TH1D frame(("h_frame_" + branch + "_" + quantity + "_vs_hodoscope_channel").c_str(),
             (branch + " " + quantity + " vs hodoscope channel").c_str(),
             32,
             0.5,
             32.5);
  frame.SetStats(false);
  frame.GetXaxis()->SetTitle("hodoscope channel");
  frame.GetYaxis()->SetTitle(yTitle.c_str());
  frame.SetMinimum(ymin - margin);
  frame.SetMaximum(ymax + margin);
  frame.Draw();

  multi->Draw("LP same");
  tail->Draw("LP same");

  TLegend legend(0.62, 0.74, 0.88, 0.88);
  legend.AddEntry(multi, "multi-Gaussian", "lp");
  legend.AddEntry(tail, "Gaussian + Landau tail", "lp");
  legend.Draw();

  const std::string channelDir = outDir + "/by_hodoscope_channel";
  gSystem->mkdir(channelDir.c_str(), true);
  canvas.SaveAs((channelDir + "/" + branch + "_" + quantity + "_vs_hodoscope_channel.png").c_str());
  delete multi;
  delete tail;
}

void drawChannelSummary(const std::vector<CalibRow>& rows,
                        const std::string& quantity,
                        const std::string& yTitle,
                        const std::string& outDir)
{
  auto* multi = new TGraphErrors();
  auto* tail = new TGraphErrors();
  multi->SetName(("g_channel_summary_multi_" + quantity).c_str());
  tail->SetName(("g_channel_summary_tail_" + quantity).c_str());

  multi->SetLineColor(kBlue + 1);
  multi->SetMarkerColor(kBlue + 1);
  multi->SetLineWidth(2);
  multi->SetMarkerStyle(20);

  tail->SetLineColor(kRed + 1);
  tail->SetMarkerColor(kRed + 1);
  tail->SetLineWidth(2);
  tail->SetMarkerStyle(21);

  double ymin = 1.0e9;
  double ymax = -1.0e9;

  for (int i = 0; i < static_cast<int>(kBranches.size()); ++i) {
    const std::string& branch = kBranches[i];
    for (const auto& model : kModels) {
      const auto selected = selectRows(rows, branch, model);
      std::vector<double> values;
      for (const auto& row : selected) {
        if (quantity == "gain") {
          values.push_back(row.gain);
        } else if (quantity == "pedestal") {
          values.push_back(row.pedestal);
        } else if (quantity == "residual") {
          values.push_back(row.residualRms);
        }
      }

      const double m = mean(values);
      const double s = rms(values);
      ymin = std::min(ymin, m - s);
      ymax = std::max(ymax, m + s);

      TGraphErrors* graph = model == "multi_gaussian" ? multi : tail;
      const int point = graph->GetN();
      const double xOffset = model == "multi_gaussian" ? -0.08 : 0.08;
      graph->SetPoint(point, i + 1 + xOffset, m);
      graph->SetPointError(point, 0.0, s);
    }
  }

  const double margin = std::max((ymax - ymin) * 0.18, 1.0);

  TCanvas canvas(("c_channel_summary_" + quantity).c_str(),
                 ("channel summary " + quantity).c_str(),
                 980,
                 740);
  canvas.SetGrid();

  TH1D frame(("h_channel_summary_frame_" + quantity).c_str(),
             ("Channel comparison: " + quantity).c_str(),
             3,
             0.5,
             3.5);
  frame.SetStats(false);
  frame.GetXaxis()->SetTitle("ADC channel");
  frame.GetYaxis()->SetTitle(yTitle.c_str());
  frame.GetXaxis()->SetBinLabel(1, "ADC1");
  frame.GetXaxis()->SetBinLabel(2, "ADC2");
  frame.GetXaxis()->SetBinLabel(3, "ADC3");
  frame.SetMinimum(ymin - margin);
  frame.SetMaximum(ymax + margin);
  frame.Draw();

  multi->Draw("P same");
  tail->Draw("P same");

  TLegend legend(0.60, 0.74, 0.88, 0.88);
  legend.AddEntry(multi, "multi-Gaussian", "lp");
  legend.AddEntry(tail, "Gaussian + Landau tail", "lp");
  legend.Draw();

  const std::string summaryDir = outDir + "/channel_summary";
  gSystem->mkdir(summaryDir.c_str(), true);
  canvas.SaveAs((summaryDir + "/channel_summary_" + quantity + ".png").c_str());
  delete multi;
  delete tail;
}

void writeOutputTree(const std::vector<CalibRow>& rows, const std::string& rootPath)
{
  TFile output(rootPath.c_str(), "RECREATE");

  char run[64];
  char branch[64];
  char model[64];
  double runNumber = 0.0;
  double hodoscopeChannel = 0.0;
  int nPeaks = 0;
  double pedestal = 0.0;
  double gain = 0.0;
  double residualRms = 0.0;
  double chi2Ndf = 0.0;

  TTree tree("peak_calibration", "Linear peak spacing calibration by run");
  tree.Branch("run", run, "run/C");
  tree.Branch("run_number", &runNumber, "run_number/D");
  tree.Branch("hodoscope_channel", &hodoscopeChannel, "hodoscope_channel/D");
  tree.Branch("branch", branch, "branch/C");
  tree.Branch("model", model, "model/C");
  tree.Branch("n_peaks", &nPeaks, "n_peaks/I");
  tree.Branch("pedestal", &pedestal, "pedestal/D");
  tree.Branch("gain", &gain, "gain/D");
  tree.Branch("residual_rms", &residualRms, "residual_rms/D");
  tree.Branch("chi2_ndf", &chi2Ndf, "chi2_ndf/D");

  for (const auto& row : rows) {
    copyString(run, sizeof(run), row.run);
    copyString(branch, sizeof(branch), row.branch);
    copyString(model, sizeof(model), row.model);
    runNumber = row.runNumber;
    hodoscopeChannel = row.hodoscopeChannel;
    nPeaks = row.nPeaks;
    pedestal = row.pedestal;
    gain = row.gain;
    residualRms = row.residualRms;
    chi2Ndf = row.chi2Ndf;
    tree.Fill();
  }

  tree.Write();
  output.Close();
}

void writeSummary(const std::vector<CalibRow>& rows, const std::string& summaryPath)
{
  std::ofstream summary(summaryPath);
  summary << "Peak spacing calibration summary\n";
  summary << "ADC_peak = pedestal + gain * peak_index\n\n";

  for (const auto& branch : kBranches) {
    for (const auto& model : kModels) {
      const auto selected = selectRows(rows, branch, model);
      std::vector<double> gains;
      std::vector<double> pedestals;
      std::vector<double> residuals;
      for (const auto& row : selected) {
        gains.push_back(row.gain);
        pedestals.push_back(row.pedestal);
        residuals.push_back(row.residualRms);
      }
      summary << branch << " " << model << "\n";
      summary << "  runs: " << selected.size() << "\n";
      summary << "  gain mean/RMS: " << mean(gains) << " / " << rms(gains) << "\n";
      summary << "  pedestal mean/RMS: " << mean(pedestals) << " / " << rms(pedestals) << "\n";
      summary << "  residual RMS mean/RMS: " << mean(residuals) << " / " << rms(residuals) << "\n\n";
    }
  }
}

} // namespace

void peak_spacing_calibration(const char* runsDir = "outputs/runs",
                              const char* outDir = "outputs/run_summaries/peak_calibration",
                              const char* channelMapPath = "data/run_channel_map.txt")
{
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, true);

  const auto channelMap = readRunChannelMap(channelMapPath);
  const auto rows = collectCalibrations(runsDir, channelMap);
  const std::string rootPath = std::string(outDir) + "/peak_spacing_calibration.root";
  const std::string summaryPath = std::string(outDir) + "/peak_spacing_calibration_summary.txt";

  writeOutputTree(rows, rootPath);
  writeSummary(rows, summaryPath);

  for (const auto& branch : kBranches) {
    drawRunComparison(rows, branch, "gain", "ADC / peak step", outDir);
    drawRunComparison(rows, branch, "pedestal", "ADC pedestal intercept", outDir);
    drawRunComparison(rows, branch, "residual", "linear calibration residual RMS [ADC]", outDir);
    drawHodoscopeChannelComparison(rows, branch, "gain", "ADC / peak step", outDir);
    drawHodoscopeChannelComparison(rows, branch, "pedestal", "ADC pedestal intercept", outDir);
    drawHodoscopeChannelComparison(rows, branch, "residual", "linear calibration residual RMS [ADC]", outDir);
  }

  drawChannelSummary(rows, "gain", "ADC / peak step", outDir);
  drawChannelSummary(rows, "pedestal", "ADC pedestal intercept", outDir);
  drawChannelSummary(rows, "residual", "linear calibration residual RMS [ADC]", outDir);

  std::cout << "Wrote " << rootPath << std::endl;
  std::cout << "Wrote " << summaryPath << std::endl;
}
