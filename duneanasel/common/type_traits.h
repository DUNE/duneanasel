#pragma once

#if duneanasel_SRProxy_available
#include "duneanaobj/StandardRecord/Proxy/SRProxy.h"
#endif

template <typename SRTypeConstraint, typename T> struct Proxyable {

  constexpr static bool is_type = std::is_same_v<SRTypeConstraint, T>;
  constexpr static bool is_proxy_to_type =
#if duneanasel_SRProxy_available
      std::is_same_v<typename caf::Proxy<SRTypeConstraint>, T>;
#else
      false;
#endif

  static_assert(is_type || is_proxy_to_type,
                "Invalid type used for template function");

  using type = std::enable_if_t<is_type || is_proxy_to_type, T>;
};

template <typename SRType, typename T>
using Proxyable_t = typename Proxyable<SRType, T>::type;

template <typename SRType, typename T, typename SROType>
using Proxyable_ot =
    typename std::conditional_t<Proxyable<SRType, T>::is_type, SROType,
                                typename caf::Proxy<SROType>>;
