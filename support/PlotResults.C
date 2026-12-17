// Presentation of saved constants/fits. No event selection or fit is performed.
#include "../FitEnergy.h"
namespace plots2026 {
using namespace bic;
EnergyFitModel savedFitModel(const fs::path &path) {
  TFile spectra(path.c_str(), "READ");
  require(!spectra.IsZombie(), "Cannot read " + path.string());
  const auto *model = spectra.Get<TNamed>("EnergyFitModel");
  return model ? energyFitModel(model->GetTitle()) : EnergyFitModel::Gaussian;
}

TGraphErrors *graph(const std::vector<Row> &source, const std::string &method,
                    const std::string &field, bool combined, int color, int marker,
                    bool useCrystalBall) {
  std::vector<Row> v;
  for (auto &r : source)
    if (r.at("method") == method && (!combined || r.at("role") == "main"))
      v.push_back(r);
  std::string energy = combined ? "energyGeV" : "beamEnergyGeV";
  std::sort(v.begin(), v.end(),
            [&](auto &a, auto &b) { return std::stod(a.at(energy)) < std::stod(b.at(energy)); });
  auto *g = new TGraphErrors;
  g->SetName((method + "_" + field).c_str());
  for (auto &r : v) {
    if (r.at("valid") != "True") {
      require(useCrystalBall, "Invalid fit in plot");
      continue;
    }
    double x = std::stod(r.at(energy)), y = std::stod(r.at(field)),
           error = std::stod(r.at(field + "Error"));
    if (field == "resolution") {
      y *= 100;
      error *= 100;
    } else if (field == "mean") {
      y /= 1000 * x;
      error /= 1000 * x;
    }
    int point = g->GetN();
    g->SetPoint(point, x, y);
    g->SetPointError(point, 0, error);
  }
  g->SetMarkerStyle(marker);
  g->SetMarkerSize(1.25);
  g->SetMarkerColor(color);
  g->SetLineColor(color);
  return g;
}
void margins() {
  gPad->SetLeftMargin(.15);
  gPad->SetBottomMargin(.15);
  gPad->SetRightMargin(.04);
}
TLegend *legend(double x = .40, double y = .68) {
  auto *l = new TLegend(x, y, .93, .89);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextSize(.031);
  return l;
}
void note(const char *s, double y = .20) {
  auto *t = new TLatex;
  t->SetNDC();
  t->SetTextSize(.025);
  t->DrawLatex(.17, y, s);
}
double scanXMax(const std::vector<Row> &rows, bool combined) {
  if (combined)
    return 4.25;
  double highestEnergy = 0.;
  for (const auto &row : rows)
    highestEnergy = std::max(highestEnergy, std::stod(row.at("beamEnergyGeV")));
  return highestEnergy + .25;
}
void drawScan(const std::vector<Row> &rows, bool combined, bool response, bool component,
              TFile &file, const fs::path &out, const std::string &name,
              bool useCrystalBall) {
  auto *c = new TCanvas(name.c_str(), name.c_str(), 1100, 760);
  margins();
  double top = response ? 1.3 : component ? 46 : combined ? 22 : 20;
  std::vector<std::string> methods =
      combined
          ? (component ? std::vector<std::string>{"bulkPed10Only", "bulkPed10PlusSFIL_e",
                                                  "bulkPed10PlusSFIL_mu"}
                       : std::vector<std::string>{"bulkPed10PlusSFIL_e", "bulkPed10PlusSFIL_mu"})
          : std::vector<std::string>{"channel_e", "channel_mu", "sum_e"};
  bool hasFailedFit = false;
  if (useCrystalBall)
    for (const auto &row : rows) {
      if (std::find(methods.begin(), methods.end(), row.at("method")) == methods.end() ||
          (combined && row.at("role") != "main"))
        continue;
      if (row.at("valid") != "True") {
        hasFailedFit = true;
        continue;
      }
      const char *energyField = combined ? "energyGeV" : "beamEnergyGeV";
      double scale = response ? 1. / (1000 * std::stod(row.at(energyField))) : 100.;
      std::string field = response ? "mean" : "resolution";
      top = std::max(top, 1.1 * scale * (std::stod(row.at(field)) +
                                        std::stod(row.at(field + "Error"))));
    }
  std::string modelLabel = useCrystalBall ? "Crystal Ball" : "Gaussian";
  gPad->DrawFrame(.35, 0, scanXMax(rows, combined), top,
                  ((combined ? "Bulk + SFIL6+7, pedestal10" : "Bulk, pedestal10") +
                   std::string(";Beam energy (GeV);") + modelLabel +
                   (response ? " mean / E_{beam}" : " core #sigma/#mu (%)"))
                      .c_str());
  auto *l = legend();
  for (auto &m : methods) {
    bool mu = m.find("_mu") != std::string::npos, uniform = m == "sum_e" || m == "bulkPed10Only";
    int color = uniform ? kBlack : mu ? kBlue + 1 : kRed + 1;
    int marker = uniform ? 21 : mu ? 24 : 20;
    auto *g = graph(rows, m, response ? "mean" : "resolution", combined, color,
                    marker, useCrystalBall);
    if (g->GetN() > 0)
      g->Draw("P SAME");
    file.cd();
    g->Write();
    std::string label =
        uniform ? (combined ? "Bulk component" : "Uniform calibration")
        : mu    ? (combined ? "Bulk + SFIL (muon constants)" : "Muon-derived channel constants")
                : (combined ? "Bulk + SFIL (electron constants)"
                            : "Electron-derived channel constants");
    l->AddEntry(g, label.c_str(), "p");
  }
  l->Draw();
  note(combined ? "Bulk electron calibration common; only SFIL constants differ"
                : "Same selected electron events; constants derived from different particles");
  if (hasFailedFit)
    note("Failed fit points are listed in the energy fit tables", .24);
  save(*c, out, name, &file);
}
void drawRelativeResolution(const std::vector<Row> &rows, bool combined, TFile &file,
                            const fs::path &out, const std::string &name,
                            bool useCrystalBall) {
  auto *c = new TCanvas(name.c_str(), "Relative core-width difference", 1000, 720);
  margins();
  double xmax = scanXMax(rows, combined);
  auto *g = new TGraph;
  g->SetName(name.c_str());
  std::string el = combined ? "bulkPed10PlusSFIL_e" : "channel_e",
              mu = combined ? "bulkPed10PlusSFIL_mu" : "channel_mu",
              ek = combined ? "energyGeV" : "beamEnergyGeV";
  double ymin = -1, ymax = combined ? 11 : 4;
  bool hasFailedFit = false;
  for (auto &e : rows)
    if (e.at("method") == el && (!combined || e.at("role") == "main")) {
      auto it = std::find_if(rows.begin(), rows.end(), [&](auto &m) {
        return m.at("method") == mu && m.at("run") == e.at("run");
      });
      require(it != rows.end(), "Paired point");
      if (useCrystalBall && (e.at("valid") != "True" || it->at("valid") != "True")) {
        hasFailedFit = true;
        continue;
      }
      double ratio = 100 * (std::stod(it->at("resolution")) /
                            std::stod(e.at("resolution")) - 1);
      g->SetPoint(g->GetN(), std::stod(e.at(ek)), ratio);
      if (useCrystalBall) {
        ymin = std::min(ymin, ratio - 1);
        ymax = std::max(ymax, ratio + 1);
      }
    }
  gPad->DrawFrame(
      .35, ymin, xmax, ymax,
      useCrystalBall
          ? "Crystal Ball relative resolution difference;Beam energy (GeV);(R_{#mu}/R_{e}-1) #times100 (%)"
          : "Relative resolution difference;Beam energy (GeV);(R_{#mu}/R_{e}-1) #times100 (%)");
  g->SetMarkerStyle(24);
  g->SetMarkerColor(kBlue + 1);
  if (g->GetN() > 0)
    g->Draw("P SAME");
  auto *l = new TLine(.35, 0, xmax, 0);
  l->SetLineStyle(2);
  l->Draw();
  note("Paired ratio covariance not evaluated; no ratio error bars", .84);
  if (hasFailedFit)
    note("Failed fit points are listed in the energy fit tables", .80);
  file.cd();
  g->Write();
  save(*c, out, name, &file);
}
void bulkConstants(const fs::path &cal, const fs::path &energy, TFile &file, const fs::path &out) {
  auto e = constants(cal / "BulkElectron.dat"), m = constants(cal / "BulkMuon.dat");
  std::map<std::string, double> scale;
  for (auto &r : table(energy / "Scales.tsv"))
    scale[r["name"]] = std::stod(r["value"]);
  for (bool ratios : {false, true}) {
    std::string name = ratios ? "05_Bulk_ConstantRatios" : "04_Bulk_Constants";
    auto *c = new TCanvas(name.c_str(), name.c_str(), 1450, 650);
    c->Divide(2, 1);
    for (int panel = 0; panel < 2; ++panel) {
      c->cd(panel + 1);
      margins();
      gPad->DrawFrame(.5, 0, 15.5,
                      ratios  ? 3
                      : panel ? .026
                              : .055,
                      (std::string(panel ? "Effective weights gC" : "Calibration constants C") +
                       ";Geometry channel index (row-major,3x5);" +
                       (ratios  ? "Muon / electron"
                        : panel ? "gC (MeV/ADC)"
                                : "C (MeV/ADC)"))
                          .c_str());
      auto *l = legend(.47, .67);
      for (int side = 0; side < 2; ++side)
        for (int species = 0; species < (ratios ? 1 : 2); ++species) {
          auto *g = new TGraph(15);
          int color = side ? kRed + 1 : kBlue + 1;
          g->SetMarkerColor(color);
          g->SetMarkerStyle((side ? 21 : 20) + (species ? 4 : 0));
          for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 5; ++z) {
              Key k{1, z, y, side};
              double a = e.at(k) * (panel ? scale["BulkElectron"] : 1),
                     b = m.at(k) * (panel ? scale["BulkMuon"] : 1);
              g->SetPoint(5 * y + z, 5 * y + z + 1, ratios ? b / a : species ? a : b);
            }
          g->Draw("P SAME");
          g->SetName((name + "_panel" + std::to_string(panel) + "_side" + std::to_string(side) +
                      "_species" + std::to_string(species))
                         .c_str());
          file.cd();
          g->Write();
          l->AddEntry(g,
                      (std::string(side ? "+X" : "-X") +
                       (ratios ? "" : " " + std::string(species ? "electron" : "muon")))
                          .c_str(),
                      "p");
        }
      l->Draw();
    }
    save(*c, out, name, &file);
  }
}
void sfilConstants(const fs::path &cal, TFile &file, const fs::path &out) {
  auto e = constants(cal / "SFILElectron.dat"), m = constants(cal / "SFILMuon.dat");
  for (bool ratios : {false, true}) {
    std::string name = ratios ? "08_SFIL_Ratios" : "07_SFIL_Constants";
    auto *c = new TCanvas(name.c_str(), name.c_str(), 1450, 650);
    c->Divide(2, 1);
    for (int module : {6, 7}) {
      c->cd(module - 5);
      margins();
      auto *frame =
          gPad->DrawFrame(.5, 0, 5.5,
                          ratios        ? 2.3
                          : module == 6 ? .012
                                        : .019,
                          ("SFIL" + std::to_string(module) + ";Layer;" +
                           (ratios ? std::string("C_{#mu}/C_{e}") : std::string("C (MeV/ADC)")))
                              .c_str());
      frame->GetXaxis()->SetNdivisions(505);
      auto *l = legend(.50, .66);
      for (int side = 0; side < 2; ++side)
        for (int species = 0; species < (ratios ? 1 : 2); ++species) {
          auto *g = new TGraph(5);
          for (int y = 0; y < 5; ++y) {
            Key k{0, module - 3, y, side};
            g->SetPoint(y, y + 1, ratios ? m.at(k) / e.at(k) : species ? e.at(k) : m.at(k));
          }
          g->SetMarkerStyle((side ? 21 : 20) + (species ? 4 : 0));
          g->SetMarkerColor(side ? kRed + 1 : kBlue + 1);
          g->SetName((name + "_SFIL" + std::to_string(module) + "_side" + std::to_string(side) +
                      "_species" + std::to_string(species))
                         .c_str());
          g->Draw("P SAME");
          file.cd();
          g->Write();
          l->AddEntry(g,
                      (std::string(side ? "+X" : "-X") +
                       (ratios ? "" : " " + std::string(species ? "electron" : "muon")))
                          .c_str(),
                      "p");
        }
      l->Draw();
      note("No additional global scale", .20);
    }
    save(*c, out, name, &file);
  }
}
void profile(const fs::path &ref, const fs::path &cal, const fs::path &events, TFile &file,
             const fs::path &out) {
  TFile source((events / "BulkEvents.root").c_str(), "READ"),
      mc((ref / "ProfileReference.root").c_str(), "READ");
  auto *geom = get<TTree>(source, "Run00668/geometry");
  int a[5];
  geom->SetBranchAddress("values", a);
  std::vector<std::array<int, 5>> geometry;
  for (int j = 0; j < 30; ++j) {
    geom->GetEntry(j);
    std::array<int, 5> r;
    std::copy(a, a + 5, r.begin());
    geometry.push_back(r);
  }
  geom->ResetBranchAddresses();
  auto *t = get<TTree>(source, "Run00668/events");
  double q[30];
  t->SetBranchAddress("correctedADC", q);
  auto e = constants(cal / "BulkElectron.dat"), m = constants(cal / "BulkMuon.dat");
  double se[3][5]{}, sm[3][5]{};
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    for (int j = 0; j < 30; ++j) {
      auto &v = geometry[j];
      Key k{1, v[0], v[1], v[2]};
      se[v[1]][v[0]] += q[j] * e.at(k);
      sm[v[1]][v[0]] += q[j] * m.at(k);
    }
  }
  double te = 0, tm = 0;
  for (int y = 0; y < 3; ++y)
    for (int z = 0; z < 5; ++z) {
      te += se[y][z];
      tm += sm[y][z];
    }
  double maximum = get<TH2D>(mc, "hFinalMCShare")->GetMaximum(), difference = .01;
  for (int y = 0; y < 3; ++y)
    for (int z = 0; z < 5; ++z) {
      maximum = std::max({maximum, 100 * se[y][z] / te, 100 * sm[y][z] / tm});
      difference = std::max(difference, std::abs(100 * (sm[y][z] / tm - se[y][z] / te)));
    }
  auto *c = new TCanvas("06_Bulk_Profile", "3GeV mean energy shares", 1400, 1050);
  c->Divide(2, 2);
  gStyle->SetPaintTextFormat(".2f");
  for (int panel = 0; panel < 4; ++panel) {
    c->cd(panel + 1);
    margins();
    gPad->SetRightMargin(.17);
    TH2D *h = panel == 2
                  ? dynamic_cast<TH2D *>(get<TH2D>(mc, "hFinalMCShare")->Clone("hMCReferenceShare"))
                  : new TH2D(Form("hProfile%d", panel), "", 5, .5, 5.5, 3, .5, 3.5);
    h->SetDirectory(nullptr);
    h->GetXaxis()->SetNdivisions(505);
    h->GetYaxis()->SetNdivisions(503);
    h->SetMarkerSize(1.35);
    h->SetMinimum(panel == 3 ? -difference : 0.);
    h->SetMaximum(panel == 3 ? difference : maximum);
    for (int y = 0; y < 3; ++y)
      for (int z = 0; z < 5; ++z)
        if (panel != 2)
          h->SetBinContent(z + 1, y + 1,
                           panel == 0   ? 100 * se[y][z] / te
                           : panel == 1 ? 100 * sm[y][z] / tm
                                        : 100 * (sm[y][z] / tm - se[y][z] / te));
    h->SetTitle((std::string(panel == 0   ? "Electron-derived mean share (%)"
                             : panel == 1 ? "Muon-derived mean share (%)"
                             : panel == 2 ? "Electron MC reference share (%)"
                                          : "Muon - electron (percentage points)") +
                 ";Column (z+1);Row (y+1)")
                    .c_str());
    h->Draw("COLZ TEXT");
    file.cd();
    h->Write();
  }
  save(*c, out, "06_Bulk_Profile", &file);
}
void sfilMuonFits(const fs::path &calibration, const fs::path &out, TFile &figures) {
  TFile source((calibration / "Calibration.root").c_str(), "READ");
  auto channels = table(calibration / "Constants.tsv");
  for (int module : {6, 7}) {
    std::string name = Form("SFIL%d_MuonFits", module);
    TCanvas canvas(name.c_str(), "Muon fits", 1400, 1700);
    canvas.Divide(2, 5);
    for (const auto &ch : channels) {
      if (ch.at("particle") != "mu-" || std::stoi(ch.at("physicalSFIL")) != module)
        continue;
      int side = std::stoi(ch.at("xSide"));
      auto *hist = get<TH1D>(
          source, Form("SFIL%d_Run%s_MID%s_CID%s", module, ch.at("run").c_str(),
                       ch.at("MID").c_str(), ch.at("CID").c_str()));
      canvas.cd((std::stoi(ch.at("layer")) - 1) * 2 + side + 1);
      hist->SetTitle(("Run" + ch.at("run") + " MID" + ch.at("MID") + "/" + ch.at("CID") +
                      ";Corrected integrated ADC;Events").c_str());
      hist->GetXaxis()->SetRangeUser(0, 5000);
      hist->Draw("hist");
      if (auto *fit = hist->GetListOfFunctions()->At(0))
        fit->Draw("same");
    }
    save(canvas, out, name, &figures);
  }
}
} // namespace plots2026
void PlotResults(const char *resultDirectory = "results",
                 const char *referenceDirectory = "reference", const char *eventDirectory = "") {
  using namespace bic;
  using namespace plots2026;
  try {
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    fs::path base(resultDirectory), out = base / "Figures", ref(referenceDirectory),
                                    events(eventDirectory);
    if (events.empty())
      events = base / "Events";
    auto model = savedFitModel(base / "Energy/BulkSpectra.root");
    require(model == savedFitModel(base / "Energy/CombinedSpectra.root"),
            "Bulk and combined spectra use different fit models");
    const bool useCrystalBall = model == EnergyFitModel::CrystalBall;
    fs::create_directories(out);
    TFile f((out / "Figures.root").c_str(), "RECREATE");
    auto bulk = table(base / "Energy/BulkFits.tsv"),
         combined = table(base / "Energy/CombinedFits.tsv");
    drawScan(bulk, false, false, false, f, out, "01_Bulk_Resolution", useCrystalBall);
    drawScan(bulk, false, true, false, f, out, "02_Bulk_Response", useCrystalBall);
    drawRelativeResolution(bulk, false, f, out, "03_Bulk_RelativeResolution", useCrystalBall);
    bulkConstants(base / "Bulk", base / "Energy", f, out);
    profile(ref, base / "Bulk", events, f, out);
    sfilConstants(base / "SFIL", f, out);
    drawScan(combined, true, false, false, f, out, "09_Combined_Resolution", useCrystalBall);
    drawRelativeResolution(combined, true, f, out, "09b_Combined_RelativeResolution", useCrystalBall);
    drawScan(combined, true, false, true, f, out, "10_Combined_ComponentTotal", useCrystalBall);
    drawScan(combined, true, true, true, f, out, "11_Combined_Response", useCrystalBall);
    sfilMuonFits(base / "SFIL", out, f);
    f.cd();
    TNamed("PlotScope", "Figures drawn from saved spectra, constants and fits").Write();
    f.Close();
    std::cout << "PASS fourteen current-result PDF/PNG pairs"
              << std::endl;
  } catch (const std::exception &e) {
    std::cerr << "Plot ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
