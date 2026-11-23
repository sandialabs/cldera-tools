#include <catch2/catch.hpp>

#include "profiling/cldera_profiling_archive.hpp"
#include "profiling/stats/cldera_field_global_max.hpp"
#include "io/cldera_pnetcdf.hpp"

TEST_CASE ("archive") {
  using namespace cldera;

  const ekat::Comm comm(MPI_COMM_WORLD);

  int ymd = 20220915;
  int tod = 43000;
  TimeStamp ts(ymd,tod);

  ekat::ParameterList params;
  params.set<std::string>("filename_prefix","archive_tests");
  params.set("Flush Frequency",5);

  const TimeStamp t0 = ts;
  {
    ProfilingArchive archive(comm,ts,ts,params);

    std::vector<Real> foo_data (20,3.0);
    Field foo_in("foo",{5,4},{"col","lev"},foo_data.data());
    foo_in.set_attribute("units","K");
    foo_in.set_attribute("long_name","foo temperature");
    archive.add_field(foo_in);
    REQUIRE (archive.has_field("foo"));
    REQUIRE_THROWS (archive.get_field("bar"));

    auto foo = archive.get_field("foo");
    REQUIRE (foo.layout().size()==20);
    REQUIRE (foo.units()=="K");

    FieldGlobalMax foo_max(comm,ekat::ParameterList("foo_global_max"));
    foo_max.set_field(foo);
    foo_max.create_stat_field();
    archive.update_stat("foo",foo_max.name(),foo_max.compute(ts));
    archive.end_timestep(ts+=86400);
  } // archive destructor closes the file

  // Check the metadata in the output file
  using namespace io::pnetcdf;
  auto file = open_file("archive_tests.INSTANT." + t0.to_string() + ".nc",comm,IOMode::Read);
  std::string att;
  get_att(*file,"units","foo_global_max",att);
  REQUIRE (att=="K");
  get_att(*file,"long_name","foo_global_max",att);
  REQUIRE (att=="foo temperature");
  get_att(*file,"history","foo_global_max",att);
  REQUIRE (att=="foo_global_max = global_max(foo)");
  get_att(*file,"cell_methods","foo_global_max",att);
  REQUIRE (att=="col: lev: maximum time: point");
  get_att(*file,"source_field","foo_global_max",att);
  REQUIRE (att=="foo");
  get_att(*file,"units","time",att);
  REQUIRE (att=="days since 2022-09-15 11:56:40");
  get_att(*file,"calendar","time",att);
  REQUIRE (att=="proleptic_gregorian");
  get_att(*file,"Conventions","NC_GLOBAL",att);
  REQUIRE (att=="CF-1.8");
  get_att(*file,"history","NC_GLOBAL",att);
  REQUIRE (att.find("created by cldera-tools")!=std::string::npos);
  close_file(*file);
}
