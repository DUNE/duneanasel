#pragma once

#include "duneanasel/nd/ndlar/numucc/Constants.h"

namespace sel::beam::ndlar::numucc {

enum Sample { kRejected = 0, kInclusive, k0Pi };

// template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool VtxInCombinedFV(caf::SRInteraction const &ixn,
                            std::vector<double> const &crops = {
                                kNDLAr_Crop_X_Hi_cm, kNDLAr_Crop_X_Lo_cm,
                                kNDLAr_Crop_Y_Hi_cm, kNDLAr_Crop_Y_Lo_cm,
                                kNDLAr_Crop_Z_Hi_cm, kNDLAr_Crop_Z_Lo_cm,
                                kTPC_Crop_cm}) {
  return geo::ndlar::PointInCroppedLArVolume(ixn.vtx, crops[0], crops[1],
                                             crops[2], crops[3], crops[4],
                                             crops[5], crops[6]);
}

// template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool HasOneRecoPrimaryMuon(caf::SRInteraction const &ixn) {
  return ana::CountPrimariesWithPDG(ixn, {ana::pdg::kMuon, ana::pdg::kAMuon},
                                    ana::RecoBranch::kSPINE) == 1;
}

// template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool RecoPrimaryMuonTrackIsLongEnough(
    caf::SRInteraction const &ixn,
    double const &min_track_length_cm = kMuon_Minimum_Track_Length_cm) {
  return ana::ParticleLength_cm(*ana::GetFirstPrimaryWithPDG(
             ixn, {ana::pdg::kMuon, ana::pdg::kAMuon},
             ana::RecoBranch::kSPINE)) > min_track_length_cm;
}

// template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline bool PartcleStartContained(caf::SRRecoParticle const &part,
                                  double uniform_crop_cm) {

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  static auto const wall_crop = geo::ndlar::MakeUniformCrop(uniform_crop_cm);

  return NDLArAABB.CroppedContains(part.start, wall_crop);
}

// template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline bool PartcleEscapesDownstream(caf::SRRecoParticle const &p,
                                     double uniform_crop_cm) {

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  // makes the end of the z box 1km downstream
  static auto const no_z_hi_crop =
      geo::ndlar::AABBCrop{uniform_crop_cm, uniform_crop_cm, uniform_crop_cm,
                           uniform_crop_cm, uniform_crop_cm, -1E5};

  return NDLArAABB.CroppedContains(p.end, no_z_hi_crop);
}

} // namespace sel::beam::ndlar::numucc
