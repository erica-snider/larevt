/**
 * @file   SIOVChannelStatusProvider_test.cxx
 * @brief  Unit test for lariov::SIOVChannelStatusProvider, without art
 *
 * Usage: SIOVChannelStatusProvider_test -- configuration.fcl
 */

#define BOOST_TEST_MODULE SIOVChannelStatusProvider_test
#include "boost/test/unit_test.hpp"

// LArSoft libraries
#include "larcorealg/Geometry/StandaloneBasicSetup.h"
#include "larcorealg/Geometry/StandaloneGeometrySetup.h"
#include "larevt/CalibrationDBI/IOVData/IOVDataError.h"
#include "larevt/CalibrationDBI/Providers/SIOVChannelStatusProvider.h"

// framework libraries
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"

// C/C++ standard libraries
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>

namespace {

  /// Configuration and standalone geometry, shared by all the test cases
  struct TestEnvironment {
    fhicl::ParameterSet config;
    std::unique_ptr<geo::GeometryCore> geom;
    std::unique_ptr<geo::WireReadoutGeom> readout;

    TestEnvironment()
    {
      auto const& suite = boost::unit_test::framework::master_test_suite();
      if (suite.argc < 2) throw std::runtime_error("Configuration file argument missing");

      config = lar::standalone::ParseConfiguration(suite.argv[1]);
      lar::standalone::SetupMessageFacility(config, "siov_channel_status_test");
      geom = lar::standalone::SetupGeometry(config.get<fhicl::ParameterSet>("services.Geometry"));
      readout = lar::standalone::SetupReadout(
        config.get<fhicl::ParameterSet>("services.WireReadout"), geom.get());
    }
  };

  TestEnvironment const& environment()
  {
    static TestEnvironment const env;
    return env;
  }

  /// The standard provider configuration (default data source)
  fhicl::ParameterSet providerConfig()
  {
    return environment().config.get<fhicl::ParameterSet>(
      "services.ChannelStatusService.ChannelStatusProvider");
  }

  /// Writes a status file covering every channel; `special` overrides kGOOD
  fhicl::ParameterSet fileProviderConfig(std::string const& fileName,
                                         std::map<unsigned int, lariov::chStatus> const& special)
  {
    std::ofstream file(fileName);
    for (unsigned int ch = 0; ch < environment().readout->Nchannels(); ++ch) {
      auto const it = special.find(ch);
      file << ch << ','
           << static_cast<int>(it == special.end() ? lariov::kGOOD : it->second) << '\n';
    }

    // the provider looks the file up in FW_SEARCH_PATH
    char const* oldPath = std::getenv("FW_SEARCH_PATH");
    std::string const searchPath =
      std::filesystem::current_path().string() + ':' + (oldPath ? oldPath : "");
    setenv("FW_SEARCH_PATH", searchPath.c_str(), 1);

    auto config = providerConfig();
    config.put_or_replace("UseFile", true);
    config.put_or_replace("FileName", fileName);
    return config;
  }

} // local namespace

//------------------------------------------------------------------------------
// T1: the injected geometry drives the global queries
BOOST_AUTO_TEST_CASE(DefaultSourceUsesInjectedGeometry)
{
  auto const* readout = environment().readout.get();
  unsigned int const nChannels = readout->Nchannels();
  BOOST_TEST_REQUIRE(nChannels > 6U);

  lariov::SIOVChannelStatusProvider const provider(providerConfig(), readout);

  for (raw::ChannelID_t const ch : {0U, 1U, nChannels / 2, nChannels - 1}) {
    BOOST_TEST(provider.GetChannelStatus(ch).Status() == lariov::kGOOD);
    BOOST_TEST(provider.IsGood(ch));
    BOOST_TEST(provider.IsPresent(ch));
    BOOST_TEST(!provider.IsBad(ch));
    BOOST_TEST(!provider.IsNoisy(ch));
  }

  BOOST_TEST(provider.GoodChannels().size() == nChannels - 1);
  BOOST_TEST(provider.BadChannels().empty());
  BOOST_TEST(provider.NoisyChannels().empty());
}

//------------------------------------------------------------------------------
// T2: file data source
BOOST_AUTO_TEST_CASE(FileSource)
{
  auto const* readout = environment().readout.get();
  unsigned int const nChannels = readout->Nchannels();
  BOOST_TEST_REQUIRE(nChannels > 6U);

  std::map<unsigned int, lariov::chStatus> const special{{1, lariov::kDEAD},
                                                         {2, lariov::kLOWNOISE},
                                                         {3, lariov::kNOISY},
                                                         {4, lariov::kGOOD},
                                                         {5, lariov::kDISCONNECTED}};
  lariov::SIOVChannelStatusProvider const provider(
    fileProviderConfig("channel_status_file.txt", special), readout);

  for (auto const& [ch, status] : special)
    BOOST_TEST(provider.GetChannelStatus(ch).Status() == status);
  BOOST_TEST(!provider.IsPresent(5));

  auto const bad = provider.BadChannels();
  BOOST_TEST(bad.size() == 2U);
  BOOST_TEST(bad.count(1) == 1U);
  BOOST_TEST(bad.count(2) == 1U);

  auto const noisy = provider.NoisyChannels();
  BOOST_TEST(noisy.size() == 1U);
  BOOST_TEST(noisy.count(3) == 1U);

  auto const good = provider.GoodChannels();
  BOOST_TEST(good.size() == nChannels - 1 - 4); // all but 1, 2, 3 and 5
  BOOST_TEST(good.count(0) == 1U);
  BOOST_TEST(good.count(4) == 1U);
  BOOST_TEST(good.count(5) == 0U);

  // a channel absent from the file is an error
  BOOST_CHECK_THROW(provider.GetChannelStatus(nChannels), lariov::IOVDataError);
}

//------------------------------------------------------------------------------
// T3: NOTE: SIOVChannelStatusProvider::GetChannelsWithStatus() iterates
//   for (ch = 0; ch != Nchannels() - 1; ++ch)
// so the last channel is never examined. This is a known off-by-one (tracking
// issue not yet filed). This test asserts the CURRENT behaviour on purpose:
// when it is fixed, update these assertions (and the set sizes in T1 and T2).
BOOST_AUTO_TEST_CASE(LastChannelNotExamined)
{
  auto const* readout = environment().readout.get();
  unsigned int const nChannels = readout->Nchannels();
  lariov::SIOVChannelStatusProvider const provider(providerConfig(), readout);

  auto const good = provider.GoodChannels();
  BOOST_TEST(good.count(nChannels - 1) == 0U);
  BOOST_TEST(good.count(nChannels - 2) == 1U);
}

//------------------------------------------------------------------------------
// T4: without geometry only the global queries are unavailable
BOOST_AUTO_TEST_CASE(NullGeometry)
{
  lariov::SIOVChannelStatusProvider const provider(providerConfig(), nullptr);

  BOOST_TEST(provider.GetChannelStatus(0).Status() == lariov::kGOOD);
  BOOST_TEST(provider.IsGood(0));
  BOOST_TEST(!provider.IsBad(0));

  auto const isMissingGeometry = [](cet::exception const& e) {
    return std::string{e.what()}.find("wire-readout geometry") != std::string::npos;
  };
  BOOST_CHECK_EXCEPTION(provider.GoodChannels(), cet::exception, isMissingGeometry);
  BOOST_CHECK_EXCEPTION(provider.BadChannels(), cet::exception, isMissingGeometry);
  BOOST_CHECK_EXCEPTION(provider.NoisyChannels(), cet::exception, isMissingGeometry);
}
