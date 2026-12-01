add_executable(SampleSelections SampleSelections.cc)
target_link_libraries(SampleSelections duneanasel::all duneanaobj::StandardRecord ROOT::ROOTNTuple)

add_executable(Selections Selections.cc)
target_link_libraries(Selections duneanasel::all duneanaobj::StandardRecord ROOT::ROOTNTuple)

install(TARGETS SampleSelections Selections DESTINATION bin)

if(duneanasel_USE_SRPROXY)
  add_executable(ProxyCuts ProxyCuts.cc)
  target_link_libraries(ProxyCuts duneanasel::all duneanaobj::StandardRecordProxy ROOT::ROOTNTuple)

  install(TARGETS ProxyCuts DESTINATION bin)
endif()
