#include "profiling/stats/cldera_field_stat.hpp"
#include "profiling/stats/cldera_register_stats.hpp"

#include <ekat/mpi/ekat_comm.hpp>

#include <catch2/catch.hpp>

#include <map>

TEST_CASE ("vertical_contraction") {
  using namespace cldera;

  // REQUIRE_THROWS causes some start_timer calls to not be matched
  // by a corresponding stop_timer. When that happens, a subsequent
  // call to start_timer for that timer would throw. For this test,
  // we can just disable timings
  timing::TimingSession::instance().toggle_session(false);

  register_stats();

  ekat::Comm comm(MPI_COMM_WORLD);

  int ymd = 20220915;
  int tod = 43000;
  TimeStamp time(ymd,tod);

  // Field dimensions
  constexpr int nlevs = 4;
  constexpr int ncols = 4;
  constexpr int nparts = 2;
  constexpr int part_size = ncols / nparts;

  // Create input field
  Field s3d("scalar3d", {nlevs,      ncols}, {"lev",        "ncol"}, nparts, 1,DataAccess::Copy);
  for (int i = 0; i < nparts; ++i) {
    s3d.set_part_extent(i, part_size);
  }
  s3d.commit();

  std::vector<Real> data(part_size*nlevs);
  for (int i = 0; i < nparts; ++i) {
    for (int lev=0; lev<nlevs; ++lev) {
      auto beg = data.begin()+lev*part_size;
      auto end = beg + part_size;
      std::iota(beg,end,lev*ncols + i*part_size);
    }
    s3d.copy_part_data(i, data.data());
  }

  // Compute global_sum and compare against a piped vertical_contraction+sum_along_cols
  auto& f = StatFactory::instance();

  ekat::ParameterList pl_gsum ("gsum");
  pl_gsum.set<std::string>("type","global_sum");
  auto gsum = f.create("global_sum",comm,pl_gsum);

  ekat::ParameterList pl_pipe ("piped");
  pl_pipe.set<std::string>("type","pipe");
  pl_pipe.sublist("outer").set<std::string>("type","sum_along_columns");
  pl_pipe.sublist("inner").set<std::string>("type","vertical_contraction");
  pl_pipe.sublist("inner").set<std::vector<int>>("level_bounds",{0,nlevs-1}); // All levels
  pl_pipe.sublist("inner").set("average",false);
  auto pipe = f.create("pipe",comm,pl_pipe);

  gsum->set_field(s3d);
  gsum->create_stat_field();
  pipe->set_field(s3d);
  pipe->create_stat_field();

  auto stat_gsum = gsum->compute(time);
  auto stat_pipe = pipe->compute(time);

  REQUIRE (stat_pipe.layout()==stat_gsum.layout());
  REQUIRE (stat_gsum.data<Real>()[0] == stat_pipe.data<Real>()[0]);

  SECTION ("metadata") {
    Field t ("T", {nlevs,ncols}, {"lev","ncol"}, nparts, 1,DataAccess::Copy);
    for (int i = 0; i < nparts; ++i) {
      t.set_part_extent(i, part_size);
    }
    t.set_attribute("units","K");
    t.set_attribute("long_name","temperature");
    t.commit();

    // Weight field for the vertical contraction
    Field w ("pdel", {nlevs,ncols}, {"lev","ncol"}, nparts, 1,DataAccess::Copy);
    for (int i = 0; i < nparts; ++i) {
      w.set_part_extent(i, part_size);
    }
    w.set_attribute("units","Pa");
    w.commit();
    w.deep_copy(1.0);

    // Inherited units, and composed history/cell_methods
    {
      ekat::ParameterList pl ("T_avg");
      pl.set<std::string>("type","pipe");
      pl.sublist("outer").set<std::string>("type","avg_along_columns");
      pl.sublist("inner").set<std::string>("type","vertical_contraction");
      pl.sublist("inner").set<std::vector<int>>("level_bounds",{0,nlevs-1});
      pl.sublist("inner").set<std::string>("weight_field","pdel");
      auto p = f.create("pipe",comm,pl);
      p->set_field(t);
      p->set_aux_fields(w);
      p->create_stat_field();
      const auto& s = p->get_stat_field();
      REQUIRE (s.units()=="K");
      REQUIRE (s.long_name()=="temperature");
      REQUIRE (s.get_attribute("source_field")=="T");
      REQUIRE (s.get_attribute("history")==
               "T_avg = avg_along_columns(vertical_contraction[levels=0-3, weight=pdel, average](T))");
      REQUIRE (s.get_attribute("cell_methods")=="lev: mean ncol: mean");
    }

    // Single level: the stat is a selection of that level, so long_name and
    // cell_methods say so (and this propagates through the pipe)
    {
      ekat::ParameterList pl ("T_avg_lev2");
      pl.set<std::string>("type","pipe");
      pl.sublist("outer").set<std::string>("type","avg_along_columns");
      pl.sublist("inner").set<std::string>("type","vertical_contraction");
      pl.sublist("inner").set<std::vector<int>>("level_bounds",{2,2});
      pl.sublist("inner").set<std::string>("weight_field","pdel");
      auto p = f.create("pipe",comm,pl);
      p->set_field(t);
      p->set_aux_fields(w);
      p->create_stat_field();
      const auto& s = p->get_stat_field();
      REQUIRE (s.units()=="K");
      REQUIRE (s.long_name()=="temperature at model level 2 (0-based)");
      REQUIRE (s.get_attribute("history")==
               "T_avg_lev2 = avg_along_columns(vertical_contraction[levels=2-2, weight=pdel, average](T))");
      REQUIRE (s.get_attribute("cell_methods")=="lev: point (model level 2, 0-based) ncol: mean");
    }

    // Partial level range: long_name and cell_methods list the levels
    {
      ekat::ParameterList pl ("T_avg_lev12");
      pl.set<std::string>("type","pipe");
      pl.sublist("outer").set<std::string>("type","avg_along_columns");
      pl.sublist("inner").set<std::string>("type","vertical_contraction");
      pl.sublist("inner").set<std::vector<int>>("level_bounds",{1,2});
      pl.sublist("inner").set<std::string>("weight_field","pdel");
      auto p = f.create("pipe",comm,pl);
      p->set_field(t);
      p->set_aux_fields(w);
      p->create_stat_field();
      const auto& s = p->get_stat_field();
      REQUIRE (s.long_name()=="temperature averaged over model levels 1-2 (0-based)");
      REQUIRE (s.get_attribute("cell_methods")=="lev: mean (model levels 1-2, 0-based) ncol: mean");
    }

    // Weighted sum over a single level is still a sum (f*w), not a point value
    {
      ekat::ParameterList pl ("T_int_lev2");
      pl.set<std::string>("type","vertical_contraction");
      pl.set<std::vector<int>>("level_bounds",{2,2});
      pl.set<std::string>("weight_field","pdel");
      pl.set("average",false);
      auto vc = f.create("vertical_contraction",comm,pl);
      vc->set_field(t);
      vc->set_aux_fields(w);
      vc->create_stat_field();
      REQUIRE (vc->get_stat_field().units()=="K Pa");
      REQUIRE (vc->get_stat_field().long_name()=="temperature at model level 2 (0-based)");
      REQUIRE (vc->get_stat_field().get_attribute("cell_methods")=="lev: sum (model level 2, 0-based)");
    }

    // Pipe-level long_name override still wins
    {
      ekat::ParameterList pl ("T_avg_lev2_named");
      pl.set<std::string>("type","pipe");
      pl.set<std::string>("long_name","near-surface temperature");
      pl.sublist("outer").set<std::string>("type","avg_along_columns");
      pl.sublist("inner").set<std::string>("type","vertical_contraction");
      pl.sublist("inner").set<std::vector<int>>("level_bounds",{2,2});
      auto p = f.create("pipe",comm,pl);
      p->set_field(t);
      p->create_stat_field();
      REQUIRE (p->get_stat_field().long_name()=="near-surface temperature");
    }

    // Weighted sum: units are composed
    {
      ekat::ParameterList pl ("T_int");
      pl.set<std::string>("type","vertical_contraction");
      pl.set<std::vector<int>>("level_bounds",{0,nlevs-1});
      pl.set<std::string>("weight_field","pdel");
      pl.set("average",false);
      auto vc = f.create("vertical_contraction",comm,pl);
      vc->set_field(t);
      vc->set_aux_fields(w);
      vc->create_stat_field();
      REQUIRE (vc->get_stat_field().units()=="K Pa");
      REQUIRE (vc->get_stat_field().get_attribute("cell_methods")=="lev: sum");
    }

    // Explicit overrides in the stat params
    {
      ekat::ParameterList pl ("T_max");
      pl.set<std::string>("type","global_max");
      pl.set<std::string>("units","degK");
      pl.set<std::string>("long_name","max temperature");
      auto gm = f.create("global_max",comm,pl);
      gm->set_field(t);
      gm->create_stat_field();
      REQUIRE (gm->get_stat_field().units()=="degK");
      REQUIRE (gm->get_stat_field().long_name()=="max temperature");
      REQUIRE (gm->get_stat_field().get_attribute("cell_methods")=="lev: ncol: maximum");
    }

    // Unknown units stay unknown
    {
      Field u ("u", {nlevs,ncols}, {"lev","ncol"}, nparts, 1,DataAccess::Copy);
      for (int i = 0; i < nparts; ++i) {
        u.set_part_extent(i, part_size);
      }
      u.commit();
      auto gs = f.create("global_sum",comm,ekat::ParameterList("u_sum"));
      gs->set_field(u);
      gs->create_stat_field();
      REQUIRE (not gs->get_stat_field().has_attribute("units"));
    }
  }
}
