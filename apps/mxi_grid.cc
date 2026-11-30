// mxi_grid: spots in Kabsch space, next to an average of their neighbours.
//
//   mxi_grid refined.expt refined.refl --out grids.txt
//
// Writes, for each chosen spot, its own density on the grid and the average of
// the spots nearest it on the detector, so the two can be looked at together.
// A single spot is badly undersampled -- a shoebox is a handful of pixels
// across -- and the reference is what says whether its shape is the spot's or
// the sampling's.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <hdf5.h>

#include "../src/expt.hh"
#include "../src/hdf5_handle.hh"
#include "../src/refl.hh"
#include "args.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "profile_grid.hh"
#include "rflx.hh"
#include "shoebox.hh"
#include "timing.hh"

namespace mxi {

namespace {

void usage(const char *program) {
  mxi::print(
      "usage: %s [options] EXPT REFL\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "\n"
      "  --out FILE        where to write the grids (grids.txt)\n"
      "  --n N             grid is 2N+1 points a side (4)\n"
      "  --half-width W    grid spans plus and minus W sigma (3)\n"
      "  --neighbours K    spots averaged for the reference profile (200)\n"
      "  --spots N         how many example spots to write (4)\n"
      "  --recentre        put each spot on its own centroid before adding "
      "it,\n"
      "                    rather than on its predicted position. The\n"
      "                    prediction is off by 0.44 sigma_D on average, "
      "which\n"
      "                    blurs an aggregate by about root two\n"
      "  --subdivisions S  split each pixel S ways per axis; 1 to see the\n"
      "                    undersampling raw (5)\n"
      "  --points FILE     instead, write the chosen spots' pixels in their\n"
      "                    Kabsch frames as points, for mxi-kabsch to view\n"
      "                    (subdivisions 1 unless given)\n"
      "  --max-spots N     with --points, a sample of N spots (20000; 0 all)\n"
      "  --sigma-b B --sigma-m M   use these instead of estimating\n"
      "  --timing          where the time goes\n",
      program);
}

} // namespace

// mxi grid --points (Graeme, 29 November): the chosen spots' pixels in their
// Kabsch frames, as points for mxi-kabsch, the viewer, to rescale and rebin.
// HDF5: /points (spot, e1, e2, e3, e3_width, counts, mask) and /spots (one
// row a spot: its table row, d, zeta, tan theta, panel, its observed pixel
// and image, its predicted phi, its strength -- foreground counts less
// background -- its counts-weighted centroid in the frame, and where its
// points start and how many), sigma_D, sigma_M and the rest as attributes.
int write_points(const std::string &path, const Experiment &e,
                 const Table &reflections, const std::vector<Shoebox> &boxes,
                 const std::vector<std::size_t> &chosen, double sigma_b,
                 double sigma_m, std::int32_t subdivisions,
                 std::size_t max_spots, const std::string &source) {
  std::vector<std::size_t> rows = chosen;
  if (max_spots > 0 && rows.size() > max_spots) {
    std::vector<std::size_t> sample;
    for (std::size_t k = 0; k < max_spots; ++k)
      sample.push_back(rows[k * rows.size() / max_spots]);
    rows.swap(sample);
  }
  const Column &s = reflections.at("s1");
  const Column &cal = reflections.at("xyzcal.mm");
  const bool has_obs = reflections.has("xyzobs.px.value");
  const Vec3 s0 = e.beam.s0();
  std::vector<std::int32_t> p_spot;
  std::vector<float> p_e1, p_e2, p_e3, p_w, p_c;
  std::vector<std::uint8_t> p_mask;
  std::vector<std::int64_t> s_row, s_first, s_count;
  std::vector<std::int32_t> s_panel;
  std::vector<double> s_d, s_zeta, s_tan, s_x, s_y, s_z, s_phi, s_strength,
      s_c1, s_c2, s_c3;
  bool any_background = false;
  for (const std::size_t i : rows) {
    const Vec3 s1{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
    const std::vector<KabschPoint> points =
        kabsch_points(e, boxes[i], s1, cal.real(i, 2), subdivisions);
    if (points.empty())
      continue;
    double w = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    for (const KabschPoint &q : points) {
      if ((q.mask & shoebox_mask::kForeground) == 0 || !(q.counts > 0.0f))
        continue;
      w += q.counts;
      c1 += q.counts * q.e1;
      c2 += q.counts * q.e2;
      c3 += q.counts * q.e3;
    }
    if (!(w > 0.0))
      continue;
    const std::int32_t spot = static_cast<std::int32_t>(s_row.size());
    s_first.push_back(static_cast<std::int64_t>(p_spot.size()));
    s_count.push_back(static_cast<std::int64_t>(points.size()));
    for (const KabschPoint &q : points) {
      p_spot.push_back(spot);
      p_e1.push_back(q.e1);
      p_e2.push_back(q.e2);
      p_e3.push_back(q.e3);
      p_w.push_back(q.e3_width);
      p_c.push_back(q.counts);
      p_mask.push_back(q.mask);
    }
    for (std::int32_t k = 0;
         k < boxes[i].nz() * boxes[i].ny() * boxes[i].nx() && !any_background &&
         !boxes[i].background.empty();
         ++k)
      any_background = boxes[i].background[static_cast<std::size_t>(k)] != 0.0f;
    const double cos2t = s1.normalized().dot(s0.normalized());
    s_row.push_back(static_cast<std::int64_t>(i));
    s_d.push_back(1.0 / (s1 - s0).norm());
    s_zeta.push_back(compute_zeta(e, s1));
    s_tan.push_back(
        std::tan(0.5 * std::acos(std::fmax(-1.0, std::fmin(1.0, cos2t)))));
    s_panel.push_back(boxes[i].panel);
    s_x.push_back(has_obs ? reflections.at("xyzobs.px.value").real(i, 0) : 0.0);
    s_y.push_back(has_obs ? reflections.at("xyzobs.px.value").real(i, 1) : 0.0);
    s_z.push_back(has_obs ? reflections.at("xyzobs.px.value").real(i, 2) : 0.0);
    s_phi.push_back(Scan::degrees(cal.real(i, 2)));
    s_strength.push_back(w);
    s_c1.push_back(c1 / w);
    s_c2.push_back(c2 / w);
    s_c3.push_back(c3 / w);
  }
  if (s_row.empty()) {
    mxi::eprint("mxi grid --points: no spot with counts to write\n");
    return 1;
  }
  std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
  const hid_t file =
      H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (file < 0) {
    mxi::eprint("mxi grid --points: cannot write %s\n", path.c_str());
    return 1;
  }
  const bool deflate = H5Zfilter_avail(H5Z_FILTER_DEFLATE) > 0;
  const auto column = [&](hid_t group, const char *name, const void *data,
                          std::size_t n, hid_t type) {
    const hsize_t dims[1] = {static_cast<hsize_t>(n)};
    const hid_t space = H5Screate_simple(1, dims, nullptr);
    const hid_t plist = H5Pcreate(H5P_DATASET_CREATE);
    if (n > 0) {
      const hsize_t chunk[1] = {std::min<hsize_t>(dims[0], 1 << 18)};
      H5Pset_chunk(plist, 1, chunk);
      if (deflate) {
        H5Pset_shuffle(plist);
        H5Pset_deflate(plist, 1);
      }
    }
    const hid_t set =
        H5Dcreate2(group, name, type, space, H5P_DEFAULT, plist, H5P_DEFAULT);
    if (n > 0)
      H5Dwrite(set, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(set);
    H5Pclose(plist);
    H5Sclose(space);
  };
  const auto attribute = [&](const char *name, double value) {
    const hid_t space = H5Screate(H5S_SCALAR);
    const hid_t a = H5Acreate2(file, name, H5T_NATIVE_DOUBLE, space,
                               H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, H5T_NATIVE_DOUBLE, &value);
    H5Aclose(a);
    H5Sclose(space);
  };
  const auto text = [&](const char *name, const std::string &value) {
    const hid_t type = H5Tcopy(H5T_C_S1);
    H5Tset_size(type, std::max<std::size_t>(1, value.size()));
    const hid_t space = H5Screate(H5S_SCALAR);
    const hid_t a =
        H5Acreate2(file, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, type, value.c_str());
    H5Aclose(a);
    H5Sclose(space);
    H5Tclose(type);
  };
  const hid_t points =
      H5Gcreate2(file, "points", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const std::size_t np = p_spot.size();
  column(points, "spot", p_spot.data(), np, H5T_NATIVE_INT32);
  column(points, "e1", p_e1.data(), np, H5T_NATIVE_FLOAT);
  column(points, "e2", p_e2.data(), np, H5T_NATIVE_FLOAT);
  column(points, "e3", p_e3.data(), np, H5T_NATIVE_FLOAT);
  column(points, "e3_width", p_w.data(), np, H5T_NATIVE_FLOAT);
  column(points, "counts", p_c.data(), np, H5T_NATIVE_FLOAT);
  column(points, "mask", p_mask.data(), np, H5T_NATIVE_UINT8);
  H5Gclose(points);
  const hid_t spots =
      H5Gcreate2(file, "spots", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const std::size_t ns = s_row.size();
  column(spots, "row", s_row.data(), ns, H5T_NATIVE_INT64);
  column(spots, "first", s_first.data(), ns, H5T_NATIVE_INT64);
  column(spots, "count", s_count.data(), ns, H5T_NATIVE_INT64);
  column(spots, "panel", s_panel.data(), ns, H5T_NATIVE_INT32);
  for (const auto &[name, v] :
       std::vector<std::pair<const char *, const std::vector<double> *>>{
           {"d", &s_d},
           {"zeta", &s_zeta},
           {"tan_theta", &s_tan},
           {"x", &s_x},
           {"y", &s_y},
           {"z", &s_z},
           {"phi", &s_phi},
           {"strength", &s_strength},
           {"centroid_e1", &s_c1},
           {"centroid_e2", &s_c2},
           {"centroid_e3", &s_c3}})
    column(spots, name, v->data(), ns, H5T_NATIVE_DOUBLE);
  H5Gclose(spots);
  attribute("sigma_d", sigma_b);
  attribute("sigma_m", sigma_m);
  attribute("osc_width", e.scan.osc_width);
  attribute("wavelength", e.beam.wavelength);
  attribute("subdivisions", static_cast<double>(subdivisions));
  attribute("background_subtracted", any_background ? 1.0 : 0.0);
  text("source", source);
  text("creator", "mxi_grid");
  H5Fclose(file);
  mxi::print("Wrote %zu spots, %zu points, to %s%s\n", ns, np, path.c_str(),
             any_background ? ""
                            : " -- WITHOUT background: no box carried one "
                              "(mxi find --subtract-background keeps it)");
  return 0;
}

int run_grid(int argc, char **argv) {
  const std::set<std::string> known = {
      "--timing",       "--out",        "--n",
      "--half-width",   "--neighbours", "--spots",
      "--subdivisions", "--sigma-b",    "--sigma-m",
      "--map",          "--recentre",   "--points",
      "--max-spots"};
  // Not every known option takes a value: passing one set as both made
  // --recentre demand an argument.
  std::set<std::string> takes_value = known;
  takes_value.erase("--recentre");
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  Timing timing(args.has("--timing"));
  double mark = Timing::now();
  if (args.help) {
    usage(argv[0]);
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi grid: %s\n", args.error.c_str());
    return 2;
  }
  if (args.positional.size() != 2) {
    mxi::eprint("mxi grid: expected an .expt and a .refl\n");
    usage(argv[0]);
    return 2;
  }

  try {
    const ExperimentList experiments = read_experiments(args.positional[0]);
    const Table reflections = read_reflections(args.positional[1]);
    timing.add("reading", Timing::now() - mark);
    mark = Timing::now();
    const std::vector<Shoebox> boxes = decode_shoeboxes(reflections);
    if (boxes.empty()) {
      mxi::eprint("mxi grid: %s has no shoeboxes\n",
                  args.positional[1].c_str());
      return 1;
    }
    if (!reflections.has("s1") || !reflections.has("xyzcal.mm")) {
      mxi::eprint("mxi grid: needs the s1 and xyzcal.mm columns\n");
      return 1;
    }

    const Experiment &e = experiments[0];
    const Column &s = reflections.at("s1");
    const Column &cal = reflections.at("xyzcal.mm");
    const Column &obs = reflections.at("xyzobs.px.value");
    const bool has_flags = reflections.has("flags");

    // The same selection the profile model uses, so the picture is of the
    // spots the sigmas were measured on and not of some other set -- or, where
    // no row carries that flag, as in an integrated table, every reflection
    // with a prediction.
    bool any_refined = false;
    for (std::size_t i = 0; has_flags && i < reflections.nrows; ++i)
      any_refined = any_refined || (reflections.at("flags").integer(i) &
                                    flag::kUsedInRefinement) != 0;
    std::vector<std::size_t> chosen;
    for (std::size_t i = 0; i < reflections.nrows && i < boxes.size(); ++i) {
      if (any_refined &&
          (reflections.at("flags").integer(i) & flag::kUsedInRefinement) == 0) {
        continue;
      }
      if (boxes[i].nz() < 1 || boxes[i].mask.empty())
        continue;
      const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
      if (std::fabs(compute_zeta(e, beam)) < 0.05)
        continue;
      if (!has_prediction(reflections, i))
        continue;
      chosen.push_back(i);
    }
    if (chosen.size() < 10) {
      mxi::eprint("mxi grid: only %zu usable spots\n", chosen.size());
      return 1;
    }

    double sigma_b = args.number("--sigma-b", 0.0);
    double sigma_m = args.number("--sigma-m", 0.0);
    if (!(sigma_b > 0.0) || !(sigma_m > 0.0)) {
      std::vector<Shoebox> selected;
      std::vector<Vec3> beams;
      std::vector<RangeSample> samples;
      for (std::size_t i : chosen) {
        const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
        selected.push_back(boxes[i]);
        beams.push_back(beam);
        for (const RangeSample &sample : range_samples(
                 e, boxes[i], cal.real(i, 2), compute_zeta(e, beam))) {
          samples.push_back(sample);
        }
      }
      std::size_t used = 0;
      if (!(sigma_b > 0.0))
        sigma_b = beam_divergence(e, selected, beams, &used);
      if (!(sigma_m > 0.0)) {
        sigma_m =
            reflecting_range(samples, Scan::radians(e.scan.osc_width), 0.0);
      }
    }
    mxi::print("sigma_b %.6f  sigma_m %.6f  over %zu spots\n", sigma_b, sigma_m,
               chosen.size());
    if (args.has("--points"))
      return write_points(
          args.value("--points", "points.h5"), e, reflections, boxes, chosen,
          sigma_b, sigma_m,
          static_cast<std::int32_t>(args.number("--subdivisions", 1)),
          static_cast<std::size_t>(args.number("--max-spots", 20000)),
          args.positional.empty() ? "" : args.positional.back());

    const std::int32_t n = static_cast<std::int32_t>(args.number("--n", 4));
    const double half = args.number("--half-width", 3.0);
    const std::int32_t subdivisions =
        static_cast<std::int32_t>(args.number("--subdivisions", 5));
    const std::size_t neighbours =
        static_cast<std::size_t>(args.number("--neighbours", 200));
    const bool recentre = args.has("--recentre");
    const std::size_t examples =
        static_cast<std::size_t>(args.number("--spots", 4));

    const std::string path = args.value("--out", "grids.txt");
    std::FILE *out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
      mxi::eprint("mxi grid: cannot write %s\n", path.c_str());
      return 1;
    }
    std::fprintf(out, "# side %d half_width %g sigma_b %.9f sigma_m %.9f\n",
                 2 * n + 1, half, sigma_b, sigma_m);

    const auto write = [&](const char *label, const ProfileGrid &grid) {
      std::fprintf(out, "%s %zu %.6g %.6g\n", label, grid.n_spots,
                   grid.counts_added, grid.counts_outside);
      for (double v : grid.value)
        std::fprintf(out, "%.9g\n", v);
    };

    // Everything, as the reference of last resort.
    ProfileGrid all = make_grid(n, sigma_b, sigma_m, half);
    for (std::size_t i : chosen) {
      add_to_grid(e, boxes[i], {s.real(i, 0), s.real(i, 1), s.real(i, 2)},
                  cal.real(i, 2), &all, subdivisions, recentre);
    }
    all.normalise();
    write("all", all);
    mxi::print("wrote the average of %zu spots\n", all.n_spots);

    // A few examples, each with the spots nearest it on the detector.
    for (std::size_t k = 0; k < examples && k < chosen.size(); ++k) {
      const std::size_t centre =
          chosen[(k + 1) * chosen.size() / (examples + 1)];
      ProfileGrid one = make_grid(n, sigma_b, sigma_m, half);
      add_to_grid(e, boxes[centre],
                  {s.real(centre, 0), s.real(centre, 1), s.real(centre, 2)},
                  cal.real(centre, 2), &one, subdivisions, recentre);
      one.normalise();

      // Nearest on the detector face, which is what "nearby" has to mean: the
      // profile varies across the detector, and two spots at the same place on
      // different images are far more alike than two at opposite corners.
      std::vector<std::pair<double, std::size_t>> distance;
      for (std::size_t i : chosen) {
        if (i == centre)
          continue;
        const double dx = obs.real(i, 0) - obs.real(centre, 0);
        const double dy = obs.real(i, 1) - obs.real(centre, 1);
        distance.emplace_back(dx * dx + dy * dy, i);
      }
      std::partial_sort(distance.begin(),
                        distance.begin() + static_cast<std::int64_t>(std::min(
                                               neighbours, distance.size())),
                        distance.end());
      ProfileGrid reference = make_grid(n, sigma_b, sigma_m, half);
      for (std::size_t j = 0; j < neighbours && j < distance.size(); ++j) {
        const std::size_t i = distance[j].second;
        add_to_grid(e, boxes[i], {s.real(i, 0), s.real(i, 1), s.real(i, 2)},
                    cal.real(i, 2), &reference, subdivisions, recentre);
      }
      reference.normalise();

      char label[64];
      std::snprintf(label, sizeof(label), "spot_%zu_at_%.0f_%.0f", k,
                    obs.real(centre, 0), obs.real(centre, 1));
      write(label, one);
      std::snprintf(label, sizeof(label), "reference_%zu", k);
      write(label, reference);
    }
    std::fclose(out);
    mxi::print("wrote %s\n", path.c_str());

    // The anisotropy against position, and the sensor smear that may explain
    // it. eps2 lies in the scattering plane -- radially on the detector --
    // and eps1 across it, so a smear from the depth at which a photon is
    // absorbed belongs entirely to eps2. If that is what the difference is, it
    // must grow with obliquity in the way the absorption predicts.
    const std::string map_path = args.value("--map", "");
    if (!map_path.empty()) {
      std::FILE *m = std::fopen(map_path.c_str(), "w");
      if (m == nullptr) {
        mxi::eprint("mxi grid: cannot write %s\n", map_path.c_str());
        return 1;
      }
      const Panel &p0 = e.detector[0];
      std::fprintf(m,
                   "# x_mm y_mm radius_mm obliquity_deg width1 width2 width3 "
                   "counts predicted_smear width_along_axis width_across_axis "
                   "geometry_per_mm\n");
      const Vec3 normal = p0.fast.cross(p0.slow).normalized();
      for (std::size_t i : chosen) {
        const SpotMoments mom = spot_moments(
            e, boxes[i], {s.real(i, 0), s.real(i, 1), s.real(i, 2)},
            cal.real(i, 2));
        if (!mom.valid)
          continue;
        const double predicted =
            sensor_depth_width(p0.mu, p0.thickness, mom.obliquity, mom.path_mm);
        // The angular smear a source of one millimetre would give, so any
        // extent can be tested afterwards without recomputing the geometry.
        const double per_mm =
            source_extent_width(1.0, mom.obliquity, mom.path_mm);
        std::fprintf(m,
                     "%.3f %.3f %.4f %.5f %.6f %.6f %.6f %.6g %.6f %.6f %.6f "
                     "%.8f\n",
                     obs.real(i, 0) * p0.pixel_size[0],
                     obs.real(i, 1) * p0.pixel_size[1], mom.radius_mm,
                     Scan::degrees(mom.obliquity), mom.width1, mom.width2,
                     mom.width3, mom.counts, predicted, mom.width_along_axis,
                     mom.width_across_axis, per_mm);
      }
      std::fclose(m);
      (void)normal;
      mxi::print("wrote %s\n", map_path.c_str());
    }
    timing.add("computing, printing and writing", Timing::now() - mark);
    timing.report(mxi::Stream::out);
    return 0;
  } catch (const std::exception &e) {
    mxi::eprint("mxi grid: %s\n", e.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (grid) -- apps/mxi.cc.
int mxi_grid_main(int argc, char **argv) {
  // Mirrored to mxi_grid.log in the working directory, as DIALS writes
  // dials.<program>.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_grid.log");
  return mxi::run_grid(argc, argv);
}
