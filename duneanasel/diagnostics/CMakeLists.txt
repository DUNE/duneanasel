add_executable(ndlarsel_diagnostics ndlarsel_diagnostics.cc)
target_link_libraries(ndlarsel_diagnostics duneanasel::all duneanaobj::StandardRecordProxy ROOT::ROOTNTuple)

install(TARGETS ndlarsel_diagnostics DESTINATION bin)
