cet_enable_asserts()

cet_transitive_paths(FHICL_DIR BINARY IN_TREE)
cet_test_env_prepend(FHICL_FILE_PATH ${TRANSITIVE_PATHS_WITH_FHICL_DIR})

cet_transitive_paths(LIBRARY_DIR BINARY IN_TREE)
cet_test_env_prepend(CET_PLUGIN_PATH ${TRANSITIVE_PATHS_WITH_LIBRARY_DIR})

cet_transitive_paths(GDML_DIR BINARY IN_TREE)
cet_test_env_prepend(FW_SEARCH_PATH ${TRANSITIVE_PATHS_WITH_GDML_DIR})

# art-free unit test of the provider, with real (standalone) geometry
cet_test(SIOVChannelStatusProvider_test USE_BOOST_UNIT
  SOURCE SIOVChannelStatusProvider_test.cxx
  DATAFILES test_siov_channel_status.fcl
  TEST_ARGS -- ./test_siov_channel_status.fcl
  LIBRARIES PRIVATE
  larevt::CalibrationDBI_Providers
  larevt::CalibrationDBI_IOVData
  larcorealg::Geometry
  larcorealg::StandaloneBasicSetup
  messagefacility::MF_MessageLogger
  fhiclcpp::fhiclcpp
  cetlib_except::cetlib_except
)

# art job using the real SIOVChannelStatusService; the analyzer plugin
# SimpleChannelStatusTest is built in ../Filters
cet_test(SIOVChannelStatusServiceTest HANDBUILT
  DATAFILES test_siov_channel_status.fcl
  TEST_EXEC lar
  TEST_ARGS --rethrow-all --config ./test_siov_channel_status.fcl
)
