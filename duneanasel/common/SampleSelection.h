#pragma once

#include "duneanasel/common/Selection.h"

namespace ana {
struct SampleSelection {
  std::string name;
  std::vector<Selection> sels;
  std::vector<std::string> sample_names;
  std::function<int(std::vector<int> const &)> GetSample;
  int operator()(caf::SRInteraction const &ixn) const {
    std::vector<int> selection_cut_bits(sels.size(), 0);
    for (size_t i = 0; i < sels.size(); ++i) {
      selection_cut_bits[i] = sels[i].CutFailBits(ixn);
    }
    return GetSample(selection_cut_bits);
  }
};
} // namespace ana
