#pragma once

#include "duneanasel/common/SampleSelection.h"

#include "duneanasel/nd/ndlar/numucc/inc/Selections.h"
#include "duneanasel/nd/ndlar/numucc/nopi/Selections.h"

namespace sel::beam::ndlar::numucc {

ana::SampleSelection GetSample{
    "NDLAr_numucc",
    {inc::sel_SPINE_containment, nopi::sel},
    {"not_selected", "numucc_inc", "numucc_0pi", "numucc_inc+numucc_0pi"},
    [](std::vector<int> const &cut_fail_bits) {
      bool is_numucc_inc = cut_fail_bits[0] == 0;  // passes all cuts
      bool is_numucc_nopi = cut_fail_bits[1] == 0; // passes all cuts

      return is_numucc_inc + (is_numucc_nopi << 1);
    }};

} // namespace sel::beam::ndlar::numucc
