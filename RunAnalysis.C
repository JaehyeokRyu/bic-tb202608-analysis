#include "FitEnergy.h"

// The calibration and preparation steps all start from the same RunNNNNN.root
// directory.
void RunAnalysis(const char *inputPath = "data",
                 const char *outputPath = "results",
                 const char *bulkRunList = "", const char *sfilRunList = "",
                 const char *fitModel = "gaussian") {
  using namespace bic;
  try {
    require(*inputPath, "Give the directory containing RunNNNNN.root");
    energyFitModel(fitModel);
    fs::path here = fs::absolute(fs::path(__FILE__)).parent_path();
    const fs::path out = fs::absolute(*outputPath ? outputPath : "results");
    fs::create_directories(out);
    std::cout << "Output folder: " << out << std::endl;
    std::ofstream(out / "Validation.txt") << "RunAnalysis has not completed.\n";
    std::string input = cppquote(fs::absolute(inputPath).string());
    std::string result = cppquote(out.string());
    std::string ref = cppquote((here / "reference").string());
    std::string bulk = cppquote((out / "Bulk").string());
    std::string sfil = cppquote((out / "SFIL").string());
    std::string events = cppquote((out / "Events").string());
    std::string bulkList =
        cppquote(*bulkRunList ? fs::absolute(bulkRunList).string() : "");
    std::string sfilList =
        cppquote(*sfilRunList ? fs::absolute(sfilRunList).string() : "");
    runMacro(here / "Calibration_Bulk.C",
             input + "," + bulk + "," + ref + "," + bulkList);
    runMacro(here / "Calibration_SFIL.C",
             input + "," + sfil + "," + ref + "," + sfilList);
    runMacro(here / "support/PrepareEvents.C",
             input + "," + events + "," + sfil + "," + ref);
    const std::string modelArguments = "," + cppquote("") + "," + cppquote(fitModel);
    runMacro(here / "BulkResolution.C", result + "," + ref + modelArguments);
    runMacro(here / "SumResCalc.C", result + modelArguments);
    runMacro(here / "support/PlotResults.C", result + "," + ref);
    std::ofstream(out / "Validation.txt")
        << "RunAnalysis completed.\n";
    std::cout << "DONE: " << out << '\n';
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    if (gROOT->IsBatch())
      gSystem->Exit(1);
  }
}
