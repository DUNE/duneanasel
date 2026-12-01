# NDLAr NuMu CC Selections

There are two muon-like selections implemented in this package, a CCInclusive
selection developed by Eva Sabater and a CCNoPi selection developed by Freddie
Vosper. Both of these selections were developed with SPINE (dlp) reconstruction
objects and will need to be re-assessed (and code modified) to be used with
Pandora reconstruction artifacts. The majority of `duneanasel` common
functionality is templated over reconstruction branch and so such work will be
straightforward when official Pandora NDLAr files are available.

## A note on SRProxy usage

These selections operate on instances of objects from the `duneanaobj` schema,
specifically `caf::SRInteraction` instances. The CAFAna framework uses a proxy
file reading scheme which provides instances of a proxy class which only
triggers I/O on relevant data-member access. The proxy classes have typename
aliases to the equivalent schema classname postfixed with `Proxy`, _e.g._
`caf::SRInteractionProxy`. Many of the constiuent functions of the selection
are provided as function templates which can be called with either proxy or
non-proxy class instances with `static_assert` based compile-time
type constraints. The instances of the high-level `ana::Selection` and
`ana::SampleSelection` cannot be used with proxied instances, but
`bool`-returning selection methods with a proxyable interface are provided.

## The Structure of the Selections

Selection-specific cuts and logic are contained in subfolders, [`inc`](inc/)
and [`nopi`](nopi/), respectively. Generally free-standing cut functions are
contained in a header called `Cuts.h`, _e.g._ [`inc/Cuts.h`](inc/Cuts.h), and
the high-level selection instances are contained in a header called
`Selections.h`, _e.g._ [`nopi/Selections.h`](nopi/Selections.h).

Selection functionality and cut thresholds common to both analyses are defined
in [`Common.h`](Common.h) and [`Constants.h`](Constants.h), respectively. A
higher-level sample selection, which combines the two separate selections to
give a single sample value per input `caf::SRInteraction` can be found in
[`Samples.h`](Samples.h).

A technical note describing, motivating, and demonstrating the efficiacy of
these two selections is forthcoming and this file will be updated when it is
available.

# Quickstart

To ensure that the following interface examples build and run, MWEs are
provided in [`interface_tests`](interface_tests/).

If you don't need proxy reading support, you may use this package as a
header-only library. Just provide the repository root directory as an include
directory in your dependent build:

```bash
git clone https://github.com/DUNE/duneanasel.git
duneanasel_ROOT=$(pwd)/duneanasel
cd /other/package
g++ -I${duneanasel_ROOT} <other build flags>
```

_n.b._ Functions in this package make extensive use of duneanaobj classes, you
cannot get around needing to link to duneanaobj.

## Quickstart: Highest Level

If you just want to trade events for an integer that specifies whether an
event was selected you can use the following snippet:

```c++
#include "duneanasel/nd/ndlar/numucc/Samples.h"

  //... (read caf::StandardRecord instances out of a file)

    for(auto const & ixn : sr->common.ixn.dlp){ //using SPINE reco
      int sample = sel::beam::ndlar::numucc::GetSample(ixn);

      if(!sample){ //was not selected
        continue;
      } else if(sample == 1){ // sample was CCInc but not CCNoPi
        //...
      } else if(sample >= 2){ // sample was CCNoPi
        //...
      }
    }

```

String descriptions of the sample integers can be queried with:

```c++
  //{"not_selected", "numucc_inc", "numucc_0pi", "numucc_inc+numucc_0pi"}
  sel::beam::ndlar::numucc::GetSample.sample_names[sample];
```

## Quickstart: High Level, individual selections

If you want to pass events to each selection and ascertain whether they pass
either whole selection or not, you can use the following snippet:

```c++
#include "duneanasel/nd/ndlar/numucc/inc/Selections.h"
#include "duneanasel/nd/ndlar/numucc/nopi/Selections.h"

  //... (read caf::StandardRecord instances out of a file)

    for(auto const & ixn : sr->common.ixn.dlp){ //using SPINE reco
      auto ccnopi_sample =
        sel::beam::ndlar::numucc::nopi::Apply0PiSelection(ixn);

      if(ccnopi_sample != sel::beam::ndlar::numucc::kRejected){ //passes nopi
        //...
      }

      auto ccinc_sample =
        sel::beam::ndlar::numucc::nopi::ApplyInclusiveSelectionV1_SPINE(ixn);
      if(ccinc_sample != sel::beam::ndlar::numucc::kRejected){ //passes ccinc
        //...
      }
    }
```

If you want a little more information on why a given event did not pass a
selection (_e.g._ numuccinc) you can use the below snippet:

```c++
#include "duneanasel/nd/ndlar/numucc/inc/Selections.h"

using namespace sel::beam::ndlar::numucc;

  //... (read caf::StandardRecord instances out of a file)

    for(auto const & ixn : sr->common.ixn.dlp){ //using SPINE reco
      auto cut_fail_bits = inc::sel_SPINE_containment.CutFailBits(ixn);

      bool passes_selection = !cut_fail_bits;

      bool fails_cut_1 = (cut_fail_bits & 1);
      bool fails_cut_2 = ((cut_fail_bits>>1) & 1);
      //...

      // Printout report of event, cuts, and any variable threshold parameters
      inc::sel_SPINE_containment.CutReport(ixn);
    }
```

The CutReport might say something like:

```
Selection: NDLAr CCNuMu Inclusive (SPINE containment)
  - VtxInCombinedFV(NDLAr Crop X Hi [cm]=10, NDLAr Crop X Lo [cm]=10, NDLAr Crop Y Hi [cm]=10, NDLAr Crop Y Lo [cm]=10, NDLAr Crop Z Hi [cm]=20, NDLAr Crop Z Lo [cm]=40, TPC Crop [cm]=2)
  - 1RecoPrimMu()
  - PrimMuTrackLen(Muon Minimum Track Length [cm]=25)
  + SPINEcontained(Wall margin [cm]=5)
  cutfailmask: 7
```

where a `-` as the first character represents a cut that would remove the event
and a `+` represents a cut that would not remove the event. Named cut parameters
are given for each cut. _n.b._ the _order_ of the cuts is (and should be)
irrelevant here, cut 2 is not meaningfully applied _after_ cut 1. If using
the high-level selection interface (not calling `CutFailBits`), then a
short-circuit optimisation is applied that later cuts are not tested if an
earlier cut rejects an event, but all cuts must be independent for `CutFailBits`
to function.

## Quickstart: Low Level

If you want to build the full selection yourself out of the constituent cut
functions, or you are constrained to use proxy-based standard record instances
you can use the below snippet to determine if a given event passes either
selection:

```c++
#include "duneanasel/nd/ndlar/numucc/inc/Cuts.h"
#include "duneanasel/nd/ndlar/numucc/nopi/Cuts.h"

using namespace sel::beam::ndlar::numucc;
  //... (create caf::StandardRecordProxy instances from an input file)

    for(auto const & ixn : srp.common.ixn.dlp){ //using SPINE reco

      bool passes_common = VtxInCombinedFV(ixn) && ExactlyOnePrimaryMuon(ixn);

      bool passes_inc =
          passes_common && inc::MuonLengthCut(ixn) && inc::SPINEContained(ixn);

      bool passes_nopi = passes_common && nopi::NoShowersInteractions(ixn) &&
                         nopi::PrimMuMinTrackLength(ixn) &&
                         nopi::ProducesZeroPions(ixn) &&
                         nopi::Nu_muCCContained(ixn);

      //..
    }

```
