#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/Selection.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Common.h"

#include "duneanasel/nd/ndlar/numucc/0pi/Merge.h"

#include <limits>

namespace sel::beam::ndlar::numucc {

constexpr double kCC0piMuon_Minimum_Track_Length_cm = 18.0;

constexpr bool kUseSPINE = true;

inline bool NonPrimaryNonMuonTracksContained(caf::SRInteraction const &ixn,
                                             double Containment_Crop_cm = 5.0) {

  caf::SRVector3D min, max;
  // bounding box must include vertex
  min = ixn.vtx;
  max = ixn.vtx;

  for (const auto &part : ixn.part.dlp) {
    if ((part.primary != 1) || (std::abs(part.pdg) == 13) ||
        (ana::GetTrackShower<kUseSPINE>(part) == caf::kShower)) {
      continue;
    }

    min.x = std::min({min.x, part.start.x, part.end.x});
    max.x = std::max({max.x, part.start.x, part.end.x});

    min.y = std::min({min.y, part.start.y, part.end.y});
    max.y = std::max({max.y, part.start.y, part.end.y});

    min.z = std::min({min.z, part.start.z, part.end.z});
    max.z = std::max({max.z, part.start.z, part.end.z});
  }

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  return NDLArAABB.CroppedContains(
             min, geo::ndlar::MakeUniformCrop(Containment_Crop_cm)) &&
         NDLArAABB.CroppedContains(
             max, geo::ndlar::MakeUniformCrop(Containment_Crop_cm));
}

inline bool PrimaryMuonContained(caf::SRInteraction const &ixn,
                                 double Containment_Crop_cm = 5.0) {

  auto prim_muon = ana::GetFirstPrimaryWithPDG<kUseSPINE>(
      ixn, {ana::pdg::kMuon, ana::pdg::kAMuon});

  if (!prim_muon) {
    return false;
  }

  caf::SRVector3D min, max;

  min.x = std::min(prim_muon->start.x, prim_muon->end.x);
  max.x = std::max(prim_muon->start.x, prim_muon->end.x);

  min.y = std::min(prim_muon->start.y, prim_muon->end.y);
  max.y = std::max(prim_muon->start.y, prim_muon->end.y);

  min.z = std::min(prim_muon->start.z, prim_muon->end.z);
  max.z = std::max(prim_muon->start.z, prim_muon->end.z);

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  // makes the end of the z box 1km downstream
  auto const no_z_hi_crop = geo::ndlar::AABBCrop{
      Containment_Crop_cm, Containment_Crop_cm, Containment_Crop_cm,
      Containment_Crop_cm, Containment_Crop_cm, -1E5};

  return NDLArAABB.CroppedContains(
             min, geo::ndlar::MakeUniformCrop(Containment_Crop_cm)) &&
         NDLArAABB.CroppedContains(max, no_z_hi_crop);
}

ana::Selection FreddiesCC0Pi{
    "NDLAr CCNuMu 0Pi (Freddie's)",
    {ana::Selection::NamedCut("NoShowersInteractions",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::NoShowersInteractions(
                                    &ixn);
                              }),
     ana::Selection::NamedCut("IsInNDLArFiducialVolume",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::IsInNDLArFiducialVolume(
                                    &ixn);
                              }),
     ana::Selection::NamedCut("ExactlyOnePrimaryMuon",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::ExactlyOnePrimaryMuon(
                                    &ixn);
                              }),
     ana::Selection::NamedCut("PrimMuMinTrackLength",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::PrimMuMinTrackLength(
                                    &ixn);
                              }),
     ana::Selection::NamedCut("ProducesZeroPions",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::ProducesZeroPions(&ixn);
                              }),
     ana::Selection::NamedCut("Nu_muCCContained",
                              [](caf::SRInteraction const &ixn) {
                                return ana::numucc0pi::Nu_muCCContained(&ixn);
                              })}};

ana::Selection CC0Pi{
    "NDLAr CCNuMu 0Pi",
    {ana::Selection::NamedCut("Reconstructed vertex in FV", VtxInCombinedFV,
                              {
                                  {"NDLAr Crop X Hi [cm]", kNDLAr_Crop_X_Hi_cm},
                                  {"NDLAr Crop X Lo [cm]", kNDLAr_Crop_X_Lo_cm},
                                  {"NDLAr Crop Y Hi [cm]", kNDLAr_Crop_Y_Hi_cm},
                                  {"NDLAr Crop Y Lo [cm]", kNDLAr_Crop_Y_Lo_cm},
                                  {"NDLAr Crop Z Hi [cm]", kNDLAr_Crop_Z_Hi_cm},
                                  {"NDLAr Crop Z Lo [cm]", kNDLAr_Crop_Z_Lo_cm},
                                  {"TPC Crop [cm]", kTPC_Crop_cm},
                              }),
     ana::Selection::NamedCut("Has exactly one reconstructed primary muon",
                              HasOneRecoPrimaryMuon),
     ana::Selection::NamedCut("Primary muon track length",
                              RecoPrimaryMuonTrackIsLongEnough,
                              {"Muon Minimum Track Length [cm]",
                               kCC0piMuon_Minimum_Track_Length_cm}),

     ana::Selection::NamedCut("Has no reconstructed showers",
                              [](caf::SRInteraction const &ixn) {
                                return !ana::CountShowers<kUseSPINE>(
                                    ixn, ana::kAllParticles);
                              }),
     ana::Selection::NamedCut("Has no reconstructed charged pions",
                              [](caf::SRInteraction const &ixn) {
                                return !ana::CountPrimariesWithPDG<kUseSPINE>(
                                    ixn,
                                    {ana::pdg::kPiPlus, ana::pdg::kPiMinus});
                              }),
     ana::Selection::NamedCut("Non primary muon tracks contained",
                              NonPrimaryNonMuonTracksContained,
                              {"Containment Crop [cm]", 5.0}),
     ana::Selection::NamedCut("primary muon contained", PrimaryMuonContained,
                              {"Containment Crop [cm]", 5.0})}};

inline Sample Apply0PiSelection(caf::SRInteraction const &ixn) {
  return CC0Pi(ixn) ? k0Pi : kRejected;
}

} // namespace sel::beam::ndlar::numucc
