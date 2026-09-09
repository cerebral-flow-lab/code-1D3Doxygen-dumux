# link the parameter file and the grid file to the build directory
  dune_symlink_to_source_files(FILES params.input plot.py Network_14.dgf Network_6.dgf Network_7.dgf Network_1_MVN2_13.dgf Network_2_MVN2_14.dgf)
dumux_add_test(
    NAME example_microstroke_MTC_hematocrit
    SOURCES main.cc
    LABELS microstroke MTC hematocrit example
    CMAKE_GUARD "( HAVE_UMFPACK AND dune-foamgrid_FOUND )"
)
