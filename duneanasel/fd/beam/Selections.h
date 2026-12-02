#pragma once

#include "duneanaobj/StandardRecord/SRInteraction.h"

#include "duneanasel/common/Selection.h"
#include "duneanasel/common/type_traits.h"

namespace sel::beam {
namespace fd1x8x6 {

enum Sample { kRejected = 0, kNuMuCCLike, kNuECCLike, kNCLike };

// from CVN training, here:
// https://github.com/DUNE/dunereco/blob/ff92d1bc966c6e3cf7db1a434c8a723e74b0712c/dunereco/CVN/art/CVNZlibMaker_module.cc#L295
template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool InFV(T const &fd_int) {

  if (std::fabs(fd_int.vtx.x) > 300) {
    return false;
  }
  if (std::fabs(fd_int.vtx.y) > 680) {
    return false;
  }
  float z = fd_int.vtx.z;
  if ((z < 50) || (z > 850)) {
    return false;
  }

  return true;
}

namespace numode {

// Motivating analysis in jupyter notebook in this repository @
// /examples/cut_optimization/fd/VDFDToySelections.ipynb
template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NuMuCCLike(T const &fd_int) {

  return (fd_int.nuhyp.cvn.numu > 0.21) && (fd_int.nuhyp.cvn.nue < 0.77) &&
         (fd_int.nuhyp.cvn.nc < 0.54);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NuECCLike(T const &fd_int) {

  return (fd_int.nuhyp.cvn.nue > 0.58) && (fd_int.nuhyp.cvn.numu < 0.051) &&
         (fd_int.nuhyp.cvn.nc < 0.071);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NCLike(T const &fd_int) {

  return (fd_int.nuhyp.cvn.nc > 0.32) && (fd_int.nuhyp.cvn.numu < 0.34) &&
         (fd_int.nuhyp.cvn.nue < 0.68);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline sel::beam::fd1x8x6::Sample ApplySelection(T const &fd_int) {

  if (!sel::beam::fd1x8x6::InFV(fd_int)) {
    return sel::beam::fd1x8x6::kRejected;
  }

  if (sel::beam::fd1x8x6::numode::NuMuCCLike(fd_int)) {
    return sel::beam::fd1x8x6::kNuMuCCLike;
  } else if (sel::beam::fd1x8x6::numode::NuECCLike(fd_int)) {
    return sel::beam::fd1x8x6::kNuECCLike;
  } else if (sel::beam::fd1x8x6::numode::NCLike(fd_int)) {
    return sel::beam::fd1x8x6::kNCLike;
  }
  return sel::beam::fd1x8x6::kRejected;
}

} // namespace numode
} // namespace fd1x8x6

namespace FDVD = fd1x8x6;
namespace FD1 = FDVD;

namespace fd1x2x6 {

enum Sample { kRejected = 0, kNuMuCCLike, kNuECCLike, kNCLike };

// from CVN training, here:
//
// https://github.com/DUNE/dunereco/blob/ff92d1bc966c6e3cf7db1a434c8a723e74b0712c/dunereco/CVN/art/CVNZlibMaker_module.cc#L295
inline bool InFV(double x, double y, double z) {

  if (std::fabs(x) > 310) {
    return false;
  }
  if (std::fabs(y) > 550) {
    return false;
  }
  if ((z < 50) || (z > 1244)) {
    return false;
  }

  return true;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool InFV(T const &fd_int) {
  return InFV(fd_int.vtx.x, fd_int.vtx.y, fd_int.vtx.z);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NuMuCCLike(T const &fd_int, double const &cvn_threshold = 0.85) {
  return fd_int.nuhyp.cvn.numu > cvn_threshold;
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool NuECCLike(T const &fd_int, double const &cvn_threshold = 0.5) {
  return fd_int.nuhyp.cvn.nue > cvn_threshold;
}

ana::Selection::NamedCut vtx_position("Vertex Position",
                                      [](caf::SRInteraction const &ixn) {
                                        return InFV(ixn);
                                      });

ana::Selection sel_numucc{
    "FDHD NuMuCCLike",
    {vtx_position,
     ana::Selection::NamedCut(
         "Is NuMuCCLike",
         [](caf::SRInteraction const &ixn, double const &cvn_threshold) {
           return NuMuCCLike(ixn, cvn_threshold);
         },
         {"CVN numu score threshold", 0.85})}};

ana::Selection sel_nuecc{
    "FDHD NueCCLike",
    {vtx_position, ana::Selection::NamedCut("Is NuECCLike",
                                            [](caf::SRInteraction const &ixn,
                                               double const &cvn_threshold) {
                                              return NuECCLike(ixn,
                                                               cvn_threshold);
                                            },
                                            {"CVN nue score threshold", 0.5})}

};

} // namespace fd1x2x6

namespace FDHD = fd1x2x6;
namespace FD2 = FDHD;

} // namespace sel::beam
