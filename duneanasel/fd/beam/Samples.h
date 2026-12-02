#pragma once

#include "duneanasel/common/SampleSelection.h"

#include "duneanasel/fd/beam/Selections.h"

namespace sel::beam {
namespace fd1x2x6 {

ana::SampleSelection GetSample{"FDHD CC",
                               {sel_numucc, sel_nuecc},
                               {"not_selected", "numucc_inc", "nuecc_inc"},
                               [](std::vector<int> const &cut_fail_bits) {
                                 if (!cut_fail_bits[1]) { // prioritise nuecc
                                   return kNuECCLike;
                                 }
                                 if (!cut_fail_bits[0]) {
                                   return kNuMuCCLike;
                                 }
                                 return kRejected;
                               }};
} // namespace fd1x2x6

namespace FDHD = fd1x2x6;
namespace FD2 = FDHD;
} // namespace sel::beam
