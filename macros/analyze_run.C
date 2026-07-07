// analyze_run.C
//
// Run the hodoscope analysis chain for one input ROOT file and save every
// output under a run-specific directory.
//
// How to run:
//   cd /home/OvO/root_practice/examples/hodoscope_analysis
//   root -l -b -q 'macros/analyze_run.C("data/intADC_14451_14452_14453.root")'
//
// Output layout:
//   outputs/runs/run_14451_14452_14453/
//     multi_gaussian/
//     multi_gaussian/peak_distances/
//     gaussian_plus_tail/
//     gaussian_plus_tail/peak_distances/
//     parameter_addition_test/

#include <TROOT.h>
#include <TSystem.h>

#include <iostream>
#include <string>

namespace {

std::string stripDirectory(const std::string& path)
{
  const auto pos = path.find_last_of('/');
  if (pos == std::string::npos) {
    return path;
  }
  return path.substr(pos + 1);
}

std::string stripSuffix(const std::string& value, const std::string& suffix)
{
  if (value.size() >= suffix.size() &&
      value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return value.substr(0, value.size() - suffix.size());
  }
  return value;
}

std::string runLabelFromInput(const std::string& inputPath)
{
  std::string label = stripSuffix(stripDirectory(inputPath), ".root");
  const std::string prefix = "intADC_";
  if (label.rfind(prefix, 0) == 0) {
    label = label.substr(prefix.size());
  }
  return "run_" + label;
}

std::string shellQuote(const std::string& value)
{
  std::string quoted = "'";
  for (const char c : value) {
    if (c == '\'') {
      quoted += "'\\''";
    } else {
      quoted += c;
    }
  }
  quoted += "'";
  return quoted;
}

bool runShellCommand(const std::string& command)
{
  std::cout << "\n[analyze_run] " << command << std::endl;
  const int status = gSystem->Exec(command.c_str());
  if (status != 0) {
    std::cerr << "[analyze_run] Command returned status " << status << std::endl;
    return false;
  }
  return true;
}

std::string quote(const std::string& value)
{
  return "\"" + value + "\"";
}

std::string rootMacroCommand(const std::string& macroCall)
{
  return "root -l -b -q " + shellQuote(macroCall);
}

} // namespace

void analyze_run(const char* inputPath,
                 const char* outputBase = "outputs/runs")
{
  gROOT->SetBatch(true);

  const std::string input = inputPath;
  const std::string runLabel = runLabelFromInput(input);
  const std::string runDir = std::string(outputBase) + "/" + runLabel;
  const std::string multiDir = runDir + "/multi_gaussian";
  const std::string multiDistanceDir = multiDir + "/peak_distances";
  const std::string tailDir = runDir + "/gaussian_plus_tail";
  const std::string tailDistanceDir = tailDir + "/peak_distances";
  const std::string parameterDir = runDir + "/parameter_addition_test";

  gSystem->mkdir(runDir.c_str(), true);

  std::cout << "[analyze_run] input: " << input << std::endl;
  std::cout << "[analyze_run] output: " << runDir << std::endl;

  if (!runShellCommand(rootMacroCommand("macros/fit_multi_gaussian.C(" +
                                        quote(input) + "," + quote(multiDir) + "," +
                                        quote(runLabel) + ")"))) {
    return;
  }

  if (!runShellCommand(rootMacroCommand("macros/draw_peak_distances.C(" +
                                        quote(multiDir + "/multi_gaussian_fits.root") + "," +
                                        quote(multiDistanceDir) + ")"))) {
    return;
  }

  if (!runShellCommand(rootMacroCommand("macros/fit_gaussian_plus_tail.C(" +
                                        quote(input) + "," + quote(tailDir) + "," +
                                        quote(runLabel) + ")"))) {
    return;
  }

  if (!runShellCommand(rootMacroCommand("macros/draw_plus_tail_peak_distances.C(" +
                                        quote(tailDir + "/gaussian_plus_tail_fits.root") + "," +
                                        quote(tailDistanceDir) + ")"))) {
    return;
  }

  if (!runShellCommand(rootMacroCommand("macros/parameter_addition_test.C(" +
                                        quote(multiDir + "/multi_gaussian_fits.root") + "," +
                                        quote(tailDir + "/gaussian_plus_tail_fits.root") + "," +
                                        quote(parameterDir) + ")"))) {
    return;
  }

  std::cout << "\n[analyze_run] Done: " << runDir << std::endl;
}
