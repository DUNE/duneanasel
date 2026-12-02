#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Cuts.h"

#include <limits>

namespace sel::beam::ndlar::numucc::nopi {

constexpr double kCCnopiMuon_Minimum_Track_Length_cm = 18.0;
constexpr double kCCnopiContainment_crop_cm = 5.0;

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NonPrimaryNonMuonTracksContained(T const &ixn,
                                             double containment_crop_cm) {

  caf::SRVector3D min, max;
  // bounding box must include vertex
  min = caf::SRVector3D{ixn.vtx.x, ixn.vtx.y, ixn.vtx.z};
  max = caf::SRVector3D{ixn.vtx.x, ixn.vtx.y, ixn.vtx.z};

  for (const auto &part : ixn.part.dlp) {
    if ((part.primary != 1) || (std::abs(part.pdg) == 13) ||
        (ana::GetTrackShower<ana::RecoBranch::kSPINE>(part) == caf::kShower)) {
      continue;
    }

    min.x = std::min({min.x, float(part.start.x), float(part.end.x)});
    max.x = std::max({max.x, float(part.start.x), float(part.end.x)});

    min.y = std::min({min.y, float(part.start.y), float(part.end.y)});
    max.y = std::max({max.y, float(part.start.y), float(part.end.y)});

    min.z = std::min({min.z, float(part.start.z), float(part.end.z)});
    max.z = std::max({max.z, float(part.start.z), float(part.end.z)});
  }

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  return NDLArAABB.CroppedContains(
             min, geo::ndlar::MakeUniformCrop(containment_crop_cm)) &&
         NDLArAABB.CroppedContains(
             max, geo::ndlar::MakeUniformCrop(containment_crop_cm));
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool PrimaryMuonContained(T const &ixn, double containment_crop_cm) {

  auto prim_muon = ana::GetFirstPrimaryWithPDG<ana::RecoBranch::kSPINE>(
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
      containment_crop_cm, containment_crop_cm, containment_crop_cm,
      containment_crop_cm, containment_crop_cm, -1E5};

  return NDLArAABB.CroppedContains(
             min, geo::ndlar::MakeUniformCrop(containment_crop_cm)) &&
         NDLArAABB.CroppedContains(max, no_z_hi_crop);
}

// wrapper functions to preserve name/call signature for existing code
template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NoShowersInteractions(T const &ixn) {
  return ana::CountShowers<ana::RecoBranch::kSPINE>(ixn, ana::kAllParticles) ==
         0;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool IsInNDLArFiducialVolume(T const &ixn) {
  return VtxInCombinedFV(ixn);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool PrimMuMinTrackLength(
    T const &ixn,
    double const &min_track_length = kCCnopiMuon_Minimum_Track_Length_cm) {
  return RecoPrimaryMuonTrackIsLongEnough(ixn, min_track_length);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool ProducesZeroPions(T const &ixn) {
  return ana::CountPrimariesWithPDG<ana::RecoBranch::kSPINE>(
             ixn, {ana::pdg::kPiPlus, ana::pdg::kPiMinus}) == 0;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool
Nu_muCCContained(T const &ixn,
                 double const &containement_crop = kCCnopiContainment_crop_cm) {
  return NonPrimaryNonMuonTracksContained(ixn, containement_crop) &&
         PrimaryMuonContained(ixn, containement_crop);
}

} // namespace sel::beam::ndlar::numucc::nopi
