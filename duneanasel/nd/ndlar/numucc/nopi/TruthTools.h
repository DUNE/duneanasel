#pragma once

#include "duneanaobj/StandardRecord/StandardRecord.h"

namespace ana::numucc::nopi {

// below is ugly, but lets us define it only once and get the enum and both
// maps https://en.wikipedia.org/wiki/X_macro
#define LIST_OF_VARIABLES                                                      \
  X(Signal_NuMuCCNoPi_InFVAr, "Signal: NuMuCCNoPi Ar40 FV")                    \
  X(Bkg_NuMuCCNoPi_InFVNotAr, "Bkg: NuMuCCNoPi Not Ar40 FV")                   \
  X(Bkg_NuMuCCNotNoPi_InFV, "Bkg: NuMuCC Non-NoPi FV")                         \
  X(Bkg_NuMuBarCCInc_InFV, "Bkg: NuMuBarCC FV")                                \
  X(Bkg_NuECCInc_InFV, "Bkg: NuECC FV")                                        \
  X(Bkg_NuEBarCCInc_InFV, "Bkg: NuEBarCC FV")                                  \
  X(Bkg_NC_InFV, "Bkg: NC FV")                                                 \
  X(Bkg_NuMuNuMuBarCC_Entering, "Bkg: NuMu/NuMuBarCC Entering")                \
  X(Bkg_Other_Entering, "Bkg: Non-NuMu/NuMuBarCC Entering")                    \
  X(Uncatagorisable, "Uncatagorisable")                                        \
  X(NoMatch, "No Truth Match")

#define X(a, b) k##a,
enum true_interaction_category { LIST_OF_VARIABLES };
#undef X

#define X(a, b)                                                                \
  case true_interaction_category::k##a:                                        \
    return b;

inline std::string const to_string(int ti) {
  switch (ti) {
    LIST_OF_VARIABLES
  default: {
    throw std::runtime_error("Invalid true_interaction_category specified.");
  }
  }
}
#undef X

#define X(a, b) b,

static std::vector<std::string> const TruthCategories = {
LIST_OF_VARIABLES
};

#undef X
#undef LIST_OF_VARIABLES

template <typename T, typename C = Proxyable_t<caf::SRTrueInteraction, T>>
inline int GetTrueInteractionCategory(
    T const *tixn,
    std::function<bool(caf::SRVector3D const &)> const &InFVTrue) {
  if (!tixn) {
    return kNoMatch;
  }
  if (!InFVTrue(tixn->vtx)) {
    return ((std::abs(tixn->pdg) == 14) && tixn->iscc)
               ? kBkg_NuMuNuMuBarCC_Entering
               : kBkg_Other_Entering;
  }
  if (!tixn->iscc) {
    return kBkg_NC_InFV;
  }
  if (tixn->pdg == 12) {
    return kBkg_NuECCInc_InFV;
  }
  if (tixn->pdg == -12) {
    return kBkg_NuEBarCCInc_InFV;
  }
  if (tixn->pdg == -14) {
    return kBkg_NuMuBarCCInc_InFV;
  }
  if (ana::GetTrueCCTopology(tixn) != ana::CCTopo::kCC0Meson) {
    return kBkg_NuMuCCNotNoPi_InFV;
  }
  if (tixn->targetPDG != 1000180400) {
    return kBkg_NuMuCCNoPi_InFVNotAr;
  }
  return kSignal_NuMuCCNoPi_InFVAr;
}
} // namespace ana::numucc::nopi
