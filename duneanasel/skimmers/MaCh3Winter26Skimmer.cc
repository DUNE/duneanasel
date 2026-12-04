#include "duneanasel/skimmers/MaCh3Winter26SkimModels.h"

#include "duneanaobj/StandardRecord/SRGlobal.h"
#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/SampleSelection.h"
#include "duneanasel/common/TruthTools.h"

#include "duneanasel/fd/beam/Observables.h"
#include "duneanasel/fd/beam/Samples.h"

#include "duneanasel/nd/ndlar/numucc/Samples.h"
#include "duneanasel/nd/ndlar/numucc/nopi/TruthTools.h"

#include "duneanasel/diagnostics/SelectionDiagnostics.h"

#include "TCanvas.h"
#include "TColor.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include "ROOT/RNTupleProcessor.hxx"
#include "ROOT/RNTupleReader.hxx"
#include "ROOT/RNTupleView.hxx"
#include "ROOT/RNTupleWriter.hxx"

#include <string>
#include <vector>

struct DetSel {
  std::string name;
  ana::RecoBranch reco_stack;
  std::function<bool(caf::SRVector3D const &)> InDetTrueVtxVolume;
  std::function<std::tuple<double, double>(caf::SRInteraction const &, int)>
      obs;

  std::vector<ana::SelectionDiagnostics> seldiags;
  ana::SampleSelection sampsel;
};

DetSel NDLAr{
    "NDLAr",
    ana::RecoBranch::kSPINE,
    [](caf::SRVector3D const &xyz) -> bool {
      return geo::ndlar::PointInNDLArCroppedActiveVolume(xyz);
    },
    [](caf::SRInteraction const &ixn, int) -> std::tuple<double, double> {
      double enu = 0, elep = 0;
      for (auto const &part :
           ana::GetRecoParticles<ana::RecoBranch::kSPINE>(ixn)) {
        auto trk_shw = ana::GetTrackShower<ana::RecoBranch::kSPINE>(part);
        if (trk_shw == caf::kTrack) {
          if (part.primary && (part.pdg == 13)) {
            elep = part.E;
            enu += elep;
          } else {
            enu += part.E;
          }
        } else if (trk_shw == caf::kShower) {
          enu += part.E;
        }
      }
      return {enu, elep};
    },
    {
        ana::SelectionDiagnostics{
            sel::beam::ndlar::numucc::inc::sel_SPINE_containment,
            ana::TruthCategories,
            {0}},
        ana::SelectionDiagnostics{sel::beam::ndlar::numucc::nopi::sel,
                                  ana::numucc::nopi::TruthCategories,
                                  {0}},
    },
    sel::beam::ndlar::numucc::GetSample};

DetSel FDHD{"FDHD",
            ana::RecoBranch::kPandora,
            [](caf::SRVector3D const &xyz) -> bool {
              return sel::beam::FDHD::InFV(xyz.x, xyz.y, xyz.z);
            },
            [](caf::SRInteraction const &ixn,
               int sample) -> std::tuple<double, double> {
              return {proj::beam::FDHD::ENuReco(ixn, sample),
                      proj::beam::FDHD::ELepReco(ixn, sample)};
            },
            {
                ana::SelectionDiagnostics{
                    sel::beam::FDHD::sel_numucc, ana::TruthCategories, {0}},
                ana::SelectionDiagnostics{
                    sel::beam::FDHD::sel_nuecc, ana::TruthCategories, {2}},
            },
            sel::beam::FDHD::GetSample};

enum Detector { nd_lar = 0, fd_hd, fd_vd };
Detector GetDetector(caf::StandardRecord const &sr) {
  if (sr.meta.nd_lar.enabled || sr.meta.lar2x2.enabled) {
    return nd_lar;
  }
  if (sr.meta.fd_hd.enabled) {
    return fd_hd;
  }
  if (sr.meta.fd_vd.enabled) {
    return fd_vd;
  }
  throw std::runtime_error("No valid detector information found in sr.meta");
}

DetSel &GetDetectorSelection(Detector d) {
  switch (d) {
  case nd_lar:
    return NDLAr;
  case fd_hd:
    return FDHD;
  default: {
    throw std::runtime_error(
        "Can only currently process nd_lar and fd_hd files.");
  }
  }
}

int main(int argc, const char *argv[]) {

  mach3winter26::Meta meta;
  mach3winter26::Event event;

  bool do_syst_hists = false;
  std::string output_file = argv[1];
  std::string input_file = argv[2];
  if (output_file == "--syst-hists") {
    output_file = argv[2];
    input_file = argv[3];
    do_syst_hists = true;
  }

  std::unique_ptr<TFile> outf =
      std::make_unique<TFile>(output_file.c_str(), "RECREATE");

  auto meta_tuple =
      ROOT::RNTupleWriter::Append(std::move(meta.model), "meta", *outf);
  auto ixn_tuple =
      ROOT::RNTupleWriter::Append(std::move(event.model), "event", *outf);

  auto sr_model = ROOT::RNTupleModel::Create();
  auto sr = sr_model->MakeField<caf::StandardRecord>("rec");
  auto sr_reader =
      ROOT::RNTupleReader::Open(std::move(sr_model), "cafRNTuple", input_file);

  sr_reader->LoadEntry(0);

  auto det = GetDetector(*sr);
  auto &det_sel = GetDetectorSelection(det);

  auto global_model = ROOT::RNTupleModel::Create();
  auto gl = global_model->MakeField<caf::SRGlobal>("global");
  auto global_reader = ROOT::RNTupleReader::Open(std::move(global_model),
                                                 "globalRNTuple", input_file);
  global_reader->LoadEntry(0);
  gl->UpdateVersionInformation();

  *meta.verinfo.duneanaobj_input = gl->first_version;
  *meta.verinfo.duneanaobj_process = gl->latest_version;

  auto sanitze_pname = [](std::string pn) {
    for (auto &c : pn) {
      if (c == '_') {
        c = '-';
      }
    }
    return pn;
  };

  for (auto const &xp : gl->wgts.xsec_params) {
    meta.syst.param_names->push_back(sanitze_pname(xp.name));
    meta.syst.param_knots->push_back(xp.vals);
    std::cout << "Expecting to find " << meta.syst.param_knots->back().size()
              << " knots for parameter: " << meta.syst.param_names->back()
              << std::endl;
  }
  for (auto const &xp : gl->wgts.flux_params) {
    meta.syst.param_names->push_back(sanitze_pname(xp.name));
    meta.syst.param_knots->push_back(xp.vals);
    std::cout << "Expecting to find " << meta.syst.param_knots->back().size()
              << " knots for parameter: " << meta.syst.param_names->back()
              << std::endl;
  }

  std::vector<std::unique_ptr<TH1F>> nom_hists;
  std::vector<std::vector<std::vector<std::unique_ptr<TH1F>>>> syst_hists;
  std::vector<std::string> projections = {"enutrue", "enurec", "eleprec"};
  if (do_syst_hists) {
    TH1::SetDefaultSumw2();
    for (auto const &proj : projections) {
      syst_hists.emplace_back();
      TDirectory *prdir = outf->mkdir(proj.c_str());
      nom_hists.emplace_back(
          new TH1F("nom", (std::string(";") + proj + ";").c_str(), 25, 0, 10));
      nom_hists.back()->SetDirectory(prdir);
      for (int pni = 0; pni < meta.syst.param_names->size(); ++pni) {
        syst_hists.back().emplace_back();
        TDirectory *padir =
            prdir->mkdir(meta.syst.param_names->at(pni).c_str());
        for (int pki = 0; pki < meta.syst.param_knots->at(pni).size(); ++pki) {
          syst_hists.back().back().emplace_back(
              new TH1F((std::string("k") + std::to_string(pki)).c_str(),
                       (std::string(";") + proj + ";").c_str(), 25, 0, 10));
          syst_hists.back().back().back()->SetDirectory(padir);
        }
      }
    }
  }
  *meta.verinfo.duneanasel = DUNEANASEL_VERSION;

  *meta.truth.categories = ana::TruthCategories;
  *meta.truth.cctopologies = ana::CCTopologies;
  *meta.truth.nixn_cctopo = std::vector<std::vector<int>>(
      ana::TruthCategories.size(),
      std::vector<int>(ana::CCTopologies.size(), 0));

  *meta.processed.nspills = 0;
  *meta.processed.nrecoixn = 0;
  *meta.processed.nrecoixn_cctopo = std::vector<std::vector<int>>(
      ana::TruthCategories.size(),
      std::vector<int>(ana::CCTopologies.size(), 0));

  *meta.det.name = det_sel.name;

  *meta.reco.path = ana::to_string(det_sel.reco_stack);
  *meta.reco.sample_names = det_sel.sampsel.sample_names;

  size_t filled = 0;

  ana::swap_config swap = ana::kNonSwap;
  bool matterlike = 0;

  std::cout << std::endl;
  for (const auto &i : *sr_reader) {
    sr_reader->LoadEntry(i);
    (*meta.processed.nspills)++;

    for (size_t tj = 0; tj < sr->mc.nu.size(); ++tj) {
      auto const *tixn = &sr->mc.nu.at(tj);

      auto sc = ana::GetSwap(*tixn);

      if (tj == 0) {
        swap = sc;
      } else if (swap != sc) {
        throw std::runtime_error(
            "Encountered mixed swap file. Cannot continue.");
      }

      matterlike -= std::signbit(tixn->pdgorig);

      auto tcat = static_cast<int>(
          ana::GetTrueCategory(tixn, det_sel.InDetTrueVtxVolume));
      auto tcctopo = static_cast<int>(ana::GetTrueCCTopology(tixn));

      meta.truth.nixn_cctopo->at(tcat)[tcctopo]++;

      if (det == nd_lar) {
        det_sel.seldiags[0].ProcessTruth(tcat);
        det_sel.seldiags[1].ProcessTruth(
            ana::numucc::nopi::GetTrueInteractionCategory(
                tixn, det_sel.InDetTrueVtxVolume));

      } else {
        det_sel.seldiags[0].ProcessTruth(tcat);
        det_sel.seldiags[1].ProcessTruth(tcat);
      }
    }

    auto const &ixns = ana::GetInteractions(*sr, det_sel.reco_stack);

    for (size_t ij = 0; ij < ixns.size(); ++ij) {
      auto const &ixn = ixns.at(ij);
      (*meta.processed.nrecoixn)++;

      auto const *tixn = ana::GetTrueInteraction(*sr, ixn);

      *event.truth.category = static_cast<int>(
          ana::GetTrueCategory(tixn, det_sel.InDetTrueVtxVolume));
      *event.truth.cctopology = static_cast<int>(ana::GetTrueCCTopology(tixn));
      meta.processed.nrecoixn_cctopo->at(
          *event.truth.category)[*event.truth.cctopology]++;

      *event.reco.sample = det_sel.sampsel(ixn);

      if (det == nd_lar) {
        det_sel.seldiags[0].ProcessReco(
            det_sel.sampsel.sels[0].CutFailBits(ixn), *event.truth.category);
        det_sel.seldiags[1].ProcessReco(
            det_sel.sampsel.sels[1].CutFailBits(ixn),
            ana::numucc::nopi::GetTrueInteractionCategory(
                tixn, det_sel.InDetTrueVtxVolume));
      } else {
        det_sel.seldiags[0].ProcessReco(
            det_sel.sampsel.sels[0].CutFailBits(ixn), *event.truth.category);
        det_sel.seldiags[1].ProcessReco(
            det_sel.sampsel.sels[1].CutFailBits(ixn), *event.truth.category);
      }

      if (!*event.reco.sample) {
        continue;
      }

      *event.sr_entry = i;
      *event.ixn_entry = ij;
      *event.reco.vtx_pos_cm = {ixn.vtx.x, ixn.vtx.y, ixn.vtx.z};

      std::tie(*event.reco.enu_GeV, *event.reco.elep_GeV) =
          det_sel.obs(ixn, *event.reco.sample);

      *event.truth.is_cc = false;
      *event.truth.mode = 0;
      *event.truth.vtx_pos_cm = {-9999, -9999, -9999};
      *event.truth.pdgnu = 0;
      *event.truth.pdgnu_original = 0;
      *event.truth.enu_GeV = 0;
      event.truth.param_responses->clear();
      if (tixn) {
        *event.truth.is_cc = tixn->iscc;

        *event.truth.mode = tixn->mode;
        *event.truth.vtx_pos_cm = {tixn->vtx.x, tixn->vtx.y, tixn->vtx.z};
        *event.truth.pdgnu = tixn->pdg;
        *event.truth.pdgnu_original = tixn->pdgorig;
        *event.truth.enu_GeV = tixn->E;

        for (auto const &r : tixn->xsec_systs) {
          event.truth.param_responses->push_back(r.weights);
        }
        for (auto const &r : tixn->flux_systs) {
          event.truth.param_responses->push_back(r.weights);
        }
      }

      if (do_syst_hists && event.truth.param_responses->size()) {
        std::array<double, 3> evproj = {
            *event.truth.enu_GeV, *event.reco.enu_GeV, *event.reco.elep_GeV};
        for (size_t pi = 0; pi < evproj.size(); ++pi) {
          nom_hists[pi]->Fill(evproj[pi]);
          for (int pni = 0; pni < event.truth.param_responses->size(); ++pni) {
            for (int pki = 0; pki < event.truth.param_responses->at(pni).size();
                 ++pki) {

              double w = event.truth.param_responses->at(pni)[pki];
              if ((w != 0) && !std::isnormal(w)) {
                std::cout << "bad weight: " << w << " for knot " << pki
                          << " of systematic: "
                          << meta.syst.param_names->at(pni)
                          << " on true category: "
                          << ana::TruthCategories[*event.truth.category]
                          << " at enu_true = " << *event.truth.enu_GeV
                          << std::endl;
                continue;
              }
              syst_hists[pi][pni][pki]->Fill(evproj[pi], w);
            }
          }
        }
      }

      ixn_tuple->Fill();
      filled++;
    }
    if (i && !(i % 100)) {
      std::cout << "\rprocessed " << i << "/" << sr_reader->GetNEntries()
                << " (" << filled << "/" << *meta.processed.nrecoixn
                << " skimmed events kept) spills from the input" << std::flush;
    }
  }

  std::cout << "\rprocessed " << sr_reader->GetNEntries() << "/"
            << sr_reader->GetNEntries() << " (" << filled << "/"
            << *meta.processed.nrecoixn
            << " skimmed events kept) spills from the input" << std::endl;

  for (auto const &seld : det_sel.seldiags) {
    std::cout << seld.Report() << std::endl;
  }

  double pot = 0;
  if (det == nd_lar) {
    // broken in inputs, mashed together here
    *meta.processed.swap_pot = {0, 0, 0, 0, 0, 0};
    pot = *meta.processed.nspills * 1E14;
    meta.processed.swap_pot->at((matterlike > 0) ? 0 : 3) = pot;

  } else {
    *meta.processed.swap_pot = {0, 0, 0, 0, 0, 0};

    size_t potidx = int(swap) + ((matterlike > 0) ? 0 : 3);

    // empirical PPS when its not saved correctly to the file.
    std::array<double, 6> hardcoded_pps = {1.8E18, 1.7E18, 4.9e+18, 1, 1, 1};
    pot = *meta.processed.nspills * hardcoded_pps[potidx] * (1.13 / 40.0);
    meta.processed.swap_pot->at(potidx) = pot;
  }

  if (do_syst_hists) {

    const double POT120 = 1.1e21;
    const double exp_7yr = POT120 * 7;

    std::cout << "POT Scale: " << exp_7yr / pot << std::endl;

    gStyle->SetOptStat(false);
    TCanvas c1("c1", "");
    c1.Print("syst_hists.pdf[");

    std::vector<int> color_wheel;
    for (auto const &RGB : std::vector<std::array<double, 3>>{
             {18, 90, 86},
             {35, 143, 157},
             {157, 204, 239},
             {255, 185, 84},
             {233, 76, 31},
             {160, 24, 19},
         }) {
      color_wheel.push_back(TColor::GetFreeColorIndex());
      new TColor(color_wheel.back(), RGB[0] / 255., RGB[1] / 255.,
                 RGB[2] / 255.);
    }

    for (size_t pi = 0; pi < nom_hists.size(); ++pi) {
      nom_hists[pi]->Scale(exp_7yr / pot);
      for (int pni = 0; pni < meta.syst.param_names->size(); ++pni) {
        TCanvas c2("c2", "");

        auto legend = new TLegend(0.45, 0.5, 0.89, 0.89);
        legend->SetBorderSize(0);

        nom_hists[pi]->SetLineColor(kBlack);
        nom_hists[pi]->SetTitle(meta.syst.param_names->at(pni).c_str());
        nom_hists[pi]->GetYaxis()->SetTitle("Event Rate for 7yr exposure.");
        nom_hists[pi]->Draw("EHIST");

        legend->AddEntry(nom_hists[pi].get(), "Unweighted", "l");

        double hmax =
            nom_hists[pi]->GetBinContent(nom_hists[pi]->GetMaximumBin());
        for (int pki = 0; pki < meta.syst.param_knots->at(pni).size(); ++pki) {
          syst_hists[pi][pni][pki]->SetLineColor(
              color_wheel[pki % color_wheel.size()]);
          syst_hists[pi][pni][pki]->SetLineStyle(2);
          syst_hists[pi][pni][pki]->SetLineWidth(2);
          syst_hists[pi][pni][pki]->Scale(exp_7yr / pot);
          syst_hists[pi][pni][pki]->Draw("HIST SAME");
          legend->AddEntry(
              syst_hists[pi][pni][pki].get(),
              (std::string("Weighted to knot ") + std::to_string(pki)).c_str(),
              "l");

          hmax = std::max(hmax, syst_hists[pi][pni][pki]->GetBinContent(
                                    syst_hists[pi][pni][pki]->GetMaximumBin()));
        }
        nom_hists[pi]->GetYaxis()->SetRangeUser(0, hmax * 1.1);
        nom_hists[pi]->SetMarkerStyle(20);
        nom_hists[pi]->SetMarkerSize(1);
        nom_hists[pi]->Draw("*SAME");
        legend->Draw();

        c2.Print("syst_hists.pdf");
      }
    }
    c1.Print("syst_hists.pdf]");
  }

  meta_tuple->Fill();

  outf->Write();
}
