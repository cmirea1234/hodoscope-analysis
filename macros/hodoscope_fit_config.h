#ifndef HODOSCOPE_FIT_CONFIG_H
#define HODOSCOPE_FIT_CONFIG_H

#include <string>
#include <vector>

struct MultiGaussianFitConfig {
  const char* branch;
  int plotBins;
  double plotXmin;
  double plotXmax;
  int fitBins;
  double fitXmin;
  double fitXmax;
  std::vector<double> initialMeans;
};

struct GaussianPlusTailFitConfig {
  const char* branch;
  int plotBins;
  double plotXmin;
  double plotXmax;
  int fitBins;
  double fitXmin;
  double fitXmax;
  std::vector<double> gaussianMeans;
  double tailMpv;
  double tailSigma;
};

inline std::string hodoscopeStripDirectory(const std::string& path)
{
  const auto pos = path.find_last_of('/');
  if (pos == std::string::npos) {
    return path;
  }
  return path.substr(pos + 1);
}

inline std::string hodoscopeStripSuffix(const std::string& value,
                                        const std::string& suffix)
{
  if (value.size() >= suffix.size() &&
      value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return value.substr(0, value.size() - suffix.size());
  }
  return value;
}

inline std::string hodoscopeRunLabelFromInput(const std::string& inputPath)
{
  std::string label = hodoscopeStripSuffix(hodoscopeStripDirectory(inputPath), ".root");
  const std::string prefix = "intADC_";
  if (label.rfind(prefix, 0) == 0) {
    label = label.substr(prefix.size());
  }
  return "run_" + label;
}

inline std::vector<MultiGaussianFitConfig> defaultMultiGaussianConfigs()
{
  return {
    {"peakADC1", 510, -80.0, 430.0, 280, -20.0, 260.0,
     {11.5, 36.0, 65.0, 95.0, 124.0, 153.0, 183.0, 213.0}},
    {"peakADC2", 423, -60.0, 330.0, 260, -20.0, 220.0,
     {11.0, 31.0, 54.0, 78.0, 102.0, 126.0, 150.0, 175.0}},
    {"peakADC3", 363, -70.0, 240.0, 240, -20.0, 185.0,
     {11.0, 26.0, 44.0, 63.0, 82.0, 101.0, 120.0, 140.0}},
  };
}

inline std::vector<GaussianPlusTailFitConfig> defaultGaussianPlusTailConfigs()
{
  return {
    {"peakADC1", 476, -80.0, 430.0, 280, -20.0, 280.0,
     {11.5, 36.0, 65.0, 95.0, 124.0, 153.0, 183.0, 213.0}, 235.0, 25.0},
    {"peakADC2", 390, -60.0, 330.0, 260, -20.0, 240.0,
     {11.0, 31.0, 54.0, 78.0, 102.0, 126.0, 150.0, 175.0}, 195.0, 22.0},
    {"peakADC3", 338, -70.0, 240.0, 240, -20.0, 200.0,
     {11.0, 26.0, 44.0, 63.0, 82.0, 101.0, 120.0, 140.0}, 158.0, 20.0},
  };
}

inline std::vector<MultiGaussianFitConfig> multiGaussianConfigsForRun(const std::string& runLabel)
{
  if (runLabel == "run_14408_14409_14410") {
    return defaultMultiGaussianConfigs();
  }

  if (runLabel == "run_14451_14452_14453") {
    return {
      {"peakADC1", 474, -80.0, 430.0, 260, -20.0, 240.0,
       {11.0, 34.8, 60.3, 88.1, 115.9, 143.7, 171.5, 197.0}},
      {"peakADC2", 398, -60.0, 330.0, 230, -20.0, 205.0,
       {10.0, 29.5, 50.8, 72.1, 93.3, 114.6, 135.9, 160.7}},
      {"peakADC3", 350, -70.0, 240.0, 220, -20.0, 175.0,
       {22.3, 40.6, 57.5, 74.4, 94.2, 108.3, 123.8, 140.0}},
    };
  }

  return defaultMultiGaussianConfigs();
}

inline std::vector<GaussianPlusTailFitConfig> gaussianPlusTailConfigsForRun(const std::string& runLabel)
{
  if (runLabel == "run_14408_14409_14410") {
    return defaultGaussianPlusTailConfigs();
  }

  if (runLabel == "run_14451_14452_14453") {
    return {
      {"peakADC1", 474, -80.0, 430.0, 260, -20.0, 260.0,
       {11.0, 34.8, 60.3, 88.1, 115.9, 143.7, 171.5, 197.0}, 220.0, 22.0},
      {"peakADC2", 374, -60.0, 330.0, 230, -20.0, 220.0,
       {10.0, 29.5, 50.8, 72.1, 93.3, 114.6, 135.9, 160.7}, 182.0, 20.0},
      {"peakADC3", 341, -70.0, 240.0, 220, -20.0, 180.0,
       {22.3, 40.6, 57.5, 74.4, 94.2, 108.3, 123.8, 140.0}, 158.0, 20.0},
    };
  }

  return defaultGaussianPlusTailConfigs();
}

#endif
