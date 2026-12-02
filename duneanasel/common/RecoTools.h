#pragma once

#include "duneanasel/common/type_traits.h"

#include "duneanaobj/StandardRecord/SRInteraction.h"

#include <limits>
#include <set>
#include <vector>

namespace ana {

// below is ugly, but lets us define it only once and get the enum and both
// maps https://en.wikipedia.org/wiki/X_macro
#define LIST_OF_VARIABLES                                                      \
  X(Pandora)                                                                   \
  X(SPINE)

#define X(a) k##a,
enum class RecoBranch { LIST_OF_VARIABLES };
#undef X

#define X(a)                                                                   \
  case RecoBranch::k##a:                                                       \
    return #a;
inline std::string_view const to_string(RecoBranch b) {
  switch (b) {
    LIST_OF_VARIABLES
  default: {
    throw std::runtime_error("Invalid RecoBranch specified.");
  }
  }
}
#undef X

#undef LIST_OF_VARIABLES

template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline double ParticleLength_cm(T const &part) {
  if (std::isnan(part.start.x) || std::isinf(part.start.x) ||
      std::isnan(part.end.x) || std::isinf(part.end.x)) {
    return -1.;
  }
  if (std::isnan(part.start.y) || std::isinf(part.start.y) ||
      std::isnan(part.end.y) || std::isinf(part.end.y)) {
    return -1.;
  }
  if (std::isnan(part.start.z) || std::isinf(part.start.z) ||
      std::isnan(part.end.z) || std::isinf(part.end.z)) {
    return -1.;
  }
  return std::hypot(part.end.x - part.start.x, part.end.y - part.start.y,
                    part.end.z - part.start.z);
}

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline auto GetTrackShower(T const &part) {
  if constexpr (RB == RecoBranch::kSPINE) {
    switch (part.recoobj.type) {
    case caf::SRRecoBaseID::kNDLArDLPTrack:
      return caf::kTrack;
    case caf::SRRecoBaseID::kNDLArDLPShower:
      return caf::kShower;
    default:
      return caf::kUnknownRecoObj;
    }
  } else {
    switch (part.recoobj.type) {
    case caf::SRRecoBaseID::kNDLArPandoraTrack:
      return caf::kTrack;
    case caf::SRRecoBaseID::kNDLARPandoraShower:
      return caf::kShower;
    default:
      return caf::kUnknownRecoObj;
    }
  }
}

// looks silly but lets you avoid a runtime branch if you know which reco you're
// using ahead of time
template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline auto GetTrackShower(T const &part,
                           RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetTrackShower<RecoBranch::kSPINE>(part)
             : GetTrackShower<RecoBranch::kPandora>(part);
}

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::StandardRecord, T>>
inline auto const &GetInteractions(T const &sr) {
  if constexpr (RB == RecoBranch::kSPINE) {
    return sr.common.ixn.dlp;
  }
  return sr.common.ixn.pandora;
}

template <typename T, typename C = Proxyable_t<caf::StandardRecord, T>>
inline auto const &GetInteractions(T const &sr,
                                   RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetInteractions<RecoBranch::kSPINE>(sr)
             : GetInteractions<RecoBranch::kPandora>(sr);
}

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto const &GetRecoParticles(T const &ixn) {
  if constexpr (RB == RecoBranch::kSPINE) {
    return ixn.part.dlp;
  }
  return ixn.part.pandora;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto const &GetRecoParticles(T const &ixn,
                                    RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetRecoParticles<RecoBranch::kSPINE>(ixn)
             : GetRecoParticles<RecoBranch::kPandora>(ixn);
}

// the auto return type here lets the compiler figure out whether to return a
//  caf::SRRecoParticle * or a caf::SRRecoParticleProxy * for a given
//  instantiation
template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto const *GetLongestParticle(T const &ixn) {

  auto const &parts = GetRecoParticles<RB>(ixn);

  double longest = std::numeric_limits<double>::lowest();
  size_t longest_idx = std::numeric_limits<size_t>::max();
  for (size_t i = 0; i < parts.size(); ++i) {
    const auto &part = parts.at(i);
    if (part.primary != 1) {
      continue;
    }
    double const &plen = ParticleLength_cm(part);
    if (plen > longest) {
      longest = plen;
      longest_idx = i;
    }
  }
  return (longest_idx == std::numeric_limits<size_t>::max())
             ? nullptr
             : &parts.at(longest_idx);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto const *GetLongestParticle(T const &ixn,
                                      RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetLongestParticle<RecoBranch::kSPINE>(ixn)
             : GetLongestParticle<RecoBranch::kPandora>(ixn);
}

template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline bool IsPrimaryWithPDG(T const &part, std::set<int> const &pdgs) {
  return (part.primary == 1) && pdgs.count(part.pdg);
}

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRInteraction, T>>
inline int CountPrimariesWithPDG(T const &ixn, std::set<int> const &pdgs) {

  auto const &parts = GetRecoParticles<RB>(ixn);

  int n = 0;
  for (auto const &part : parts) {
    n += IsPrimaryWithPDG(part, pdgs);
  }
  return n;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline int CountPrimariesWithPDG(T const &ixn, std::set<int> const &pdgs,
                                 RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? CountPrimariesWithPDG<RecoBranch::kSPINE>(ixn, pdgs)
             : CountPrimariesWithPDG<RecoBranch::kPandora>(ixn, pdgs);
}

/// single pdg override
template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline int CountPrimariesWithPDG(T const &ixn, int pdg,
                                 RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? CountPrimariesWithPDG<RecoBranch::kSPINE>(ixn, {pdg})
             : CountPrimariesWithPDG<RecoBranch::kPandora>(ixn, {pdg});
}

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto GetFirstPrimaryWithPDG(T const &ixn, std::set<int> const &pdgs) {
  auto const &parts = GetRecoParticles<RB>(ixn);

  for (auto const &part : parts) {
    if (IsPrimaryWithPDG(part, pdgs)) {
      return &part;
    }
  }
  // excuse this nightmare, used to deduce SRRecoParticle or SRRecoParticleProxy
  // based on whether T is a proxy and then make it a const pointer type
  return std::add_pointer_t<std::add_const_t<
      Proxyable_ot<caf::SRInteraction, T, caf::SRRecoParticle>>>{nullptr};
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto GetFirstPrimaryWithPDG(T const &ixn, std::set<int> const &pdgs,
                                   RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetFirstPrimaryWithPDG<RecoBranch::kSPINE>(ixn, pdgs)
             : GetFirstPrimaryWithPDG<RecoBranch::kPandora>(ixn, pdgs);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto GetFirstPrimaryWithPDG(T const &ixn, int pdg,
                                   RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? GetFirstPrimaryWithPDG<RecoBranch::kSPINE>(ixn, {pdg})
             : GetFirstPrimaryWithPDG<RecoBranch::kPandora>(ixn, {pdg});
}

constexpr bool kPrimary = true;
constexpr bool kAllParticles = false;

template <RecoBranch RB, typename T,
          typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto CountShowers(T const &ixn, bool only_primary) {
  auto const &parts = GetRecoParticles<RB>(ixn);

  int NShowers = 0;
  for (auto const &part : parts) {
    if (only_primary && !part.primary) {
      continue;
    }
    NShowers += (GetTrackShower<RB>(part) == caf::kShower);
  }
  return NShowers;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline auto CountShowers(T const &ixn, bool only_primary,
                         RecoBranch reco = RecoBranch::kSPINE) {
  return (reco == RecoBranch::kSPINE)
             ? CountShowers<RecoBranch::kSPINE>(ixn, only_primary)
             : CountShowers<RecoBranch::kPandora>(ixn, only_primary);
}

} // namespace ana
