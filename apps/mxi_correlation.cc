// mxi_correlation: intensity-based clustering of isomorphous data sets, as
// dials.correlation_matrix (Thompson et al. 2025). Stage 1: the sigma-weighted
// correlation of every pair of data sets and its effective sample size, from
// a scaled file whose lattices are each a data set (docs/correlation.md).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "args.hh"
#include "combine.hh"
#include "correlation.hh"
#include "expt.hh"
#include "json.hh"
#include "laue.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "refl.hh"
#include "rflx.hh"
#include "summary_cut.hh"
#include "symmetry.hh"
#include "views.hh"

namespace {

const char *kUsage =
    "usage: mxi correlation SCALED.rflx [options]\n"
    "       mxi correlation SCALED.expt SCALED.refl [options]\n"
    "  -j, --threads N   threads for everything this does in parallel; 0, "
    "every\n"
    "                    core this job may use (0)\n"
    "\n"
    "Data sets -- each lattice of a scaled file -- clustered by their\n"
    "intensities, as dials.correlation_matrix: the correlation of every pair,\n"
    "weighted by the intensities' uncertainties; their cosym coordinates; and\n"
    "OPTICS's clusters among those (docs/correlation.md).\n"
    "\n"
    "  --min-partiality P  reflections at least this partial (0.4)\n"
    "  --min-pairs N       a pair's correlation needs N reflections in common "
    "(3)\n"
    "  --no-normalise      correlate the data sets as scaled, not each first\n"
    "                      normalised by its own Wilson fall-off\n"
    "  --dimensions N      the cosym coordinates in N dimensions (by default\n"
    "                      the elbow of the functional over 1 to\n"
    "                      min(n, 50), as dials.correlation_matrix)\n"
    "  --by-projection     the functional for each dimension from one\n"
    "                      minimisation, projected (DIALS #3248): faster\n"
    "  --xi X              OPTICS's steepness for a cluster's edge (0.05)\n"
    "  --max-distance D    OPTICS's max_eps (0.5, as DIALS's)\n"
    "  --min-samples N     OPTICS's min_samples, not searched for\n"
    "  --html FILE         the report (mxi_correlation.html): the matrices "
    "with\n"
    "                      their dendrograms, the reachability plot, the\n"
    "                      principal components, the dimension functional\n"
    "  --write-clusters    each cluster as its own .rflx, PREFIX_0.rflx and\n"
    "                      on: its data sets and their reflections, for\n"
    "                      mxi scale\n"
    "  --prefix PREFIX     those files' names (cluster)\n"
    "  --json FILE         the matrix, its weights, the data sets, the\n"
    "                      coordinates and their principal components\n"
    "  -h, --help          this\n";

} // namespace

// A Plotly figure, as mxi_report draws them.
std::string figure(std::int32_t number, const mxi::json::Array &traces,
                   const mxi::json::Object &layout, std::int32_t height = 420) {
  using namespace mxi;
  json::Object l = layout;
  l["height"] = json::Value(static_cast<std::int64_t>(height));
  l["margin"] = json::Value(json::Object{{"t", json::Value(std::int64_t{40})}});
  std::ostringstream o;
  o << "<div class=\"plot\" id=\"plot" << number
    << "\"></div><script>Plotly.newPlot('plot" << number << "', "
    << json::dump(json::Value(traces), 0) << ", "
    << json::dump(json::Value(std::move(l)), 0)
    << ", {responsive: true});</script>\n";
  return o.str();
}

mxi::json::Value text(const std::string &s) { return mxi::json::Value(s); }

// A matrix as a heat map in its Ward dendrogram's order, the dendrogram
// above it: as dials.correlation_matrix draws the correlations and the cosine
// angles. `values` n x n; the distances 1 - value.
std::string matrix_figure(std::int32_t number, const std::string &title,
                          const std::vector<double> &values, std::size_t n,
                          const std::vector<std::size_t> &which) {
  using namespace mxi;
  std::vector<double> distance(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j)
      distance[i * n + j] =
          i == j ? 0.0 : std::max(0.0, 1.0 - values[i * n + j]);
  const Dendrogram tree = dendrogram(ward_linkage(distance, n), n);
  json::Array traces, places, labels;
  for (std::size_t k = 0; k < tree.leaves.size(); ++k) {
    places.push_back(json::Value(10.0 * static_cast<double>(k) + 5.0));
    labels.push_back(text(std::to_string(which[tree.leaves[k]])));
  }
  json::Array z;
  for (std::size_t a : tree.leaves) {
    json::Array row;
    for (std::size_t b : tree.leaves)
      row.push_back(json::Value(a == b ? 1.0 : values[a * n + b]));
    z.push_back(json::Value(std::move(row)));
  }
  traces.push_back(json::Value(json::Object{
      {"type", text("heatmap")},
      {"x", json::Value(places)},
      {"y", json::Value(places)},
      {"z", json::Value(std::move(z))},
      {"colorscale", text("Viridis")},
      {"colorbar", json::Value(json::Object{{"len", json::Value(0.7)},
                                            {"y", json::Value(0.35)}})},
      {"xaxis", text("x")},
      {"yaxis", text("y")}}));
  for (std::size_t k = 0; k < tree.x.size(); ++k) {
    json::Array xs, ys;
    for (std::int32_t q = 0; q < 4; ++q) {
      xs.push_back(json::Value(tree.x[k][q]));
      ys.push_back(json::Value(tree.y[k][q]));
    }
    traces.push_back(json::Value(json::Object{
        {"type", text("scatter")},
        {"mode", text("lines")},
        {"x", json::Value(std::move(xs))},
        {"y", json::Value(std::move(ys))},
        {"line",
         json::Value(json::Object{{"color", text("#444")},
                                  {"width", json::Value(std::int64_t{1})}})},
        {"hoverinfo", text("skip")},
        {"showlegend", json::Value(false)},
        {"xaxis", text("x")},
        {"yaxis", text("y2")}}));
  }
  const json::Object ticks{
      {"tickvals", json::Value(places)},
      {"ticktext", json::Value(labels)},
      {"tickfont",
       json::Value(json::Object{{"size", json::Value(std::int64_t{9})}})}};
  json::Object x = ticks, y = ticks;
  x["title"] = text("data set (experiment), in the dendrogram's order");
  y["domain"] = json::Value(json::Array{json::Value(0.0), json::Value(0.72)});
  y["autorange"] = text("reversed");
  json::Object y2{
      {"domain", json::Value(json::Array{json::Value(0.75), json::Value(1.0)})},
      {"title", text("Ward distance")},
      {"zeroline", json::Value(false)}};
  json::Object layout{{"title", text(title)},
                      {"xaxis", json::Value(std::move(x))},
                      {"yaxis", json::Value(std::move(y))},
                      {"yaxis2", json::Value(std::move(y2))},
                      {"showlegend", json::Value(false)}};
  return figure(number, traces, layout, 760);
}

std::size_t members_count(const std::vector<std::int32_t> &labels,
                          std::int32_t label) {
  std::size_t n = 0;
  for (std::int32_t l : labels)
    n += l == label;
  return n;
}

// The program's entry, run by mxi (correlation) -- apps/mxi.cc.
int mxi_correlation_main(int argc, char **argv) {
  using namespace mxi;
  if (!only_asks_for_help(argc, argv))
    mirror_to_log("mxi_correlation.log");
  const std::set<std::string> known = {
      "--html",      "--write-clusters", "--prefix",      "--min-partiality",
      "--min-pairs", "--json",           "--dimensions",  "--by-projection",
      "--xi",        "--max-distance",   "--min-samples", "-h",
      "--help",      "--no-normalise"};
  std::set<std::string> takes_value = known;
  takes_value.erase("--by-projection");
  takes_value.erase("--no-normalise");
  takes_value.erase("--write-clusters");
  takes_value.erase("-h");
  takes_value.erase("--help");
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // A refused option said, not passed over: this had not looked, so that an
  // option it did not know was ignored whenever the files came first.
  if (!args.ok) {
    mxi::eprint("mxi correlation: %s\n", args.error.c_str());
    mxi::put(mxi::Stream::err, kUsage);
    return 2;
  }
  if (args.has("--help") || args.has("-h") || args.positional.empty()) {
    mxi::put(args.has("--help") || args.has("-h") ? mxi::Stream::out
                                                  : mxi::Stream::err,
             kUsage);
    return args.positional.empty() && !args.has("--help") && !args.has("-h")
               ? 2
               : 0;
  }
  args.positional = rflx::as_pair(args.positional);
  if (args.positional.size() != 2) {
    mxi::put(mxi::Stream::err, kUsage);
    return 2;
  }
  try {
    const ExperimentList experiments = read_experiments(args.positional[0]);
    const Table reflections = read_reflections(args.positional[1]);
    const Experiment *first = nullptr;
    for (const Experiment &e : experiments)
      if (e.crystal) {
        first = &e;
        break;
      }
    if (first == nullptr) {
      mxi::eprint("mxi correlation: no experiment has a crystal\n");
      return 1;
    }
    const SpaceGroup group =
        SpaceGroup::from_hall(first->crystal->space_group_hall);
    std::vector<std::size_t> which;
    std::vector<MergedSet> sets =
        merged_by_experiment(experiments, reflections, group,
                             args.number("--min-partiality", 0.4), &which);
    // Each data set normalised before its correlations, as
    // dials.correlation_matrix normalises: divided by a Wilson model's scale
    // and fall-off fitted by maximum likelihood (laue.hh, as mxi_symmetry
    // uses it). A correlation over all resolutions is blind to scale but not
    // to fall-off: unnormalised, the cow whose B was lowest (10.8 A^2, the
    // others 12.8-15.7) correlated worst and fell out as an outlier, where
    // DIALS on the same scaled data found one cluster (20 October).
    if (!args.has("--no-normalise")) {
      mxi::print("Normalised by a Wilson model fitted to each data set (the\n"
                 "isotropic equivalent of its anisotropic B):");
      for (std::size_t s = 0; s < sets.size(); ++s) {
        const Mat3 &A = experiments[which[s]].crystal->A;
        P1Intensities p1;
        for (std::size_t r = 0; r < sets[s].hkl.size(); ++r) {
          const Miller &h = sets[s].hkl[r];
          const Vec3 q = A * Vec3{double(h[0]), double(h[1]), double(h[2])};
          p1.hkl.push_back(h);
          p1.i.push_back(sets[s].intensity[r]);
          p1.sigma.push_back(sets[s].sigma[r]);
          p1.d.push_back(1.0 / q.norm());
        }
        WilsonFit fit;
        normalise(p1, 200, &fit);
        sets[s].hkl = p1.hkl;
        sets[s].intensity = p1.i;
        sets[s].sigma = p1.sigma;
        // The fit's b is in Miller-index units, exp(-h^T beta h); the isotropic
        // B equivalent, as DIALS prints it: exp(-B d*^2 / 2), d*^2 = h^T G* h,
        // so B = 2 tr(beta G) / 3, G the direct metric (G*^-1, G* = A^T A).
        const Mat3 Gs = A.transpose() * A;
        const Mat3 G = Gs.inverse();
        const double beta[9] = {fit.b[0], fit.b[3], fit.b[4],
                                fit.b[3], fit.b[1], fit.b[5],
                                fit.b[4], fit.b[5], fit.b[2]};
        double trace = 0.0;
        for (std::int32_t r = 0; r < 3; ++r)
          for (std::int32_t c2 = 0; c2 < 3; ++c2)
            trace += beta[r * 3 + c2] * G.m[c2 * 3 + r];
        if (fit.fitted)
          mxi::print(" %.2f", 2.0 * trace / 3.0);
        else
          mxi::print(" (by shells)");
      }
      mxi::print(" A^2\n");
    }
    const auto min_pairs =
        static_cast<std::size_t>(args.number("--min-pairs", 3.0));
    const CorrelationMatrix m = correlation_matrix(sets, min_pairs);
    const std::size_t n = m.n;
    mxi::print("%zu data sets, in %s\n", n, group.name().c_str());
    std::vector<std::size_t> sizes;
    for (const MergedSet &s : sets)
      sizes.push_back(s.hkl.size());
    if (!sizes.empty()) {
      std::vector<std::size_t> sorted = sizes;
      std::sort(sorted.begin(), sorted.end());
      mxi::print("merged reflections a data set: %zu to %zu, median %zu\n",
                 sorted.front(), sorted.back(), sorted[sorted.size() / 2]);
    }
    std::vector<double> rs, ns;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j)
        if (m.w[i * n + j] > 0.0)
          rs.push_back(m.r[i * n + j]);
    const std::size_t pairs = n * (n - 1) / 2;
    mxi::print("%zu of %zu pairs have a correlation\n", rs.size(), pairs);
    if (!rs.empty()) {
      std::sort(rs.begin(), rs.end());
      mxi::print("correlations: %.3f to %.3f, median %.3f\n", rs.front(),
                 rs.back(), rs[rs.size() / 2]);
    }
    if (n <= 16 && n > 0) {
      mxi::print("\nthe correlation matrix, by experiment:\n%6s", "");
      for (std::size_t j = 0; j < n; ++j)
        mxi::print(" %6zu", which[j]);
      mxi::print("\n");
      for (std::size_t i = 0; i < n; ++i) {
        mxi::print("%6zu", which[i]);
        for (std::size_t j = 0; j < n; ++j) {
          if (i == j)
            mxi::print(" %6s", "-");
          else if (m.w[i * n + j] > 0.0)
            mxi::print(" %6.3f", m.r[i * n + j]);
          else
            mxi::print(" %6s", "none");
        }
        mxi::print("\n");
      }
    }
    // Stage 2: the coordinates, their dimension, their principal components.
    CosymOptions options;
    options.dimensions =
        static_cast<std::size_t>(args.number("--dimensions", 0.0));
    options.by_projection = args.has("--by-projection");
    const CosymCoordinates c = cosym_coordinates(m, options);
    if (c.dim > 0) {
      if (!c.functional.empty()) {
        mxi::print("\nthe cosym functional by dimension%s:\n",
                   options.by_projection ? " (by projection)" : "");
        for (std::size_t k = 0; k < c.functional.size(); ++k)
          mxi::print("  %3.0f  %.6g\n", c.dimensions[k], c.functional[k]);
      }
      mxi::print("\n%zu dimensions%s; the functional there %.6g\n", c.dim,
                 options.dimensions > 0 ? " (as asked)" : ", at the elbow",
                 c.final_functional);
      mxi::print("the variance each principal component explains:");
      for (std::size_t k = 0; k < c.explained_variance_ratio.size(); ++k)
        mxi::print(" %.3f", c.explained_variance_ratio[k]);
      mxi::print("\n");
    }
    // Stage 3: OPTICS on the coordinates, the clusters and the outliers.
    SignificantClusters clusters;
    if (c.dim > 0) {
      ClusterOptions co;
      co.xi = args.number("--xi", 0.05);
      co.max_eps = args.number("--max-distance", 0.5);
      if (args.has("--min-samples")) {
        co.optimise = false;
        co.min_points_buffer = 0.0; // the initial guess replaced below
      }
      CosymCoordinates for_clusters = c;
      clusters = significant_clusters(for_clusters, co);
      if (args.has("--min-samples")) {
        std::vector<double> points(c.n * c.dim);
        for (std::size_t i = 0; i < c.n; ++i)
          for (std::size_t k = 0; k < c.dim; ++k)
            points[i * c.dim + k] = c.x[k * c.n + i];
        const auto ms =
            static_cast<std::size_t>(args.number("--min-samples", 5));
        clusters.model = optics(points, c.n, c.dim, ms, co.max_eps, co.xi);
        clusters.labels = clusters.model.labels;
        clusters.min_samples = ms;
      }
      mxi::print("\nOPTICS (Ankerst et al. 1999), xi %.3g, max distance %.3g: ",
                 co.xi, co.max_eps);
      if (args.has("--min-samples"))
        mxi::print("min_samples %zu, as asked\n", clusters.min_samples);
      else if (c.n < 5)
        mxi::print("fewer than five data sets, min_samples %zu, as DIALS's\n",
                   clusters.min_samples);
      else if (clusters.single_cluster)
        mxi::print("no min_samples gave two clusters; one cluster, as DIALS's "
                   "single-cluster heuristic finds it, min_samples %zu\n",
                   clusters.min_samples);
      else
        mxi::print("min_samples %zu (the initial guess %zu), silhouette %.3f, "
                   "score %.3f\n",
                   clusters.min_samples, clusters.initial_min_samples,
                   clusters.silhouette, clusters.score);
      std::map<std::int32_t, std::vector<std::size_t>> members;
      for (std::size_t i = 0; i < clusters.labels.size(); ++i)
        members[clusters.labels[i]].push_back(which[i]);
      for (const auto &[label, list] : members) {
        if (label == -1)
          continue;
        mxi::print("  cluster %d, %zu data sets:", label, list.size());
        for (std::size_t e : list)
          mxi::print(" %zu", e);
        mxi::print("\n");
      }
      if (members.count(-1)) {
        mxi::print("  outliers, %zu:", members[-1].size());
        for (std::size_t e : members[-1])
          mxi::print(" %zu", e);
        mxi::print("\n");
      }
    }
    // Stage 4: the report.
    if (c.dim > 0) {
      const std::size_t n = c.n;
      std::ostringstream html;
      html
          << "<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>"
             "mxi correlation: "
          << args.positional[0]
          << "</title><script src=\"https://cdn.plot.ly/plotly-2.27.0.min.js\">"
             "</script><style>body{font-family:sans-serif;margin:2em;"
             "max-width:1100px}table{border-collapse:collapse}td,th{padding:"
             "2px 10px;text-align:right}th{border-bottom:1px solid #888}"
             ".plot{margin:1em 0}</style></head><body>\n"
             "<h1>mxi correlation</h1>\n<p>"
          << n << " data sets of " << args.positional[0] << ", in "
          << group.name()
          << ". Clustered as dials.correlation_matrix (Thompson et al. "
             "2025): the sigma-weighted correlation of every pair, cosym's "
             "coordinates in "
          << c.dim << " dimensions, OPTICS (min_samples "
          << clusters.min_samples << ").</p>\n";
      std::map<std::int32_t, std::vector<std::size_t>> members;
      for (std::size_t i = 0; i < clusters.labels.size(); ++i)
        members[clusters.labels[i]].push_back(which[i]);
      html << "<h2>Clusters</h2><table><tr><th>cluster</th><th>data sets"
              "</th><th style=\"text-align:left\">experiments</th></tr>";
      for (const auto &[label, list] : members) {
        html << "<tr><td>"
             << (label == -1 ? std::string("outliers") : std::to_string(label))
             << "</td><td>" << list.size()
             << "</td><td style=\"text-align:left\">";
        for (std::size_t k = 0; k < list.size(); ++k)
          html << (k ? " " : "") << list[k];
        html << "</td></tr>";
      }
      html << "</table>\n";
      if (clusters.single_cluster)
        html << "<p>No min_samples gave two clusters: one cluster, as "
                "DIALS's single-cluster heuristic finds it.</p>\n";
      else if (clusters.score > -1.0)
        html << "<p>Silhouette " << clusters.silhouette << ", score "
             << clusters.score << ".</p>\n";
      std::int32_t number = 0;
      std::vector<double> r = m.r;
      for (std::size_t i = 0; i < n; ++i)
        r[i * n + i] = 1.0;
      html << "<h2>The correlation matrix</h2>\n"
           << matrix_figure(++number,
                            "Correlation between data sets, sigma-weighted", r,
                            n, which);
      std::vector<double> cosine(n * n, 1.0);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
          double ab = 0, aa = 0, bb = 0;
          for (std::size_t k = 0; k < c.dim; ++k) {
            ab += c.x[k * n + i] * c.x[k * n + j];
            aa += c.x[k * n + i] * c.x[k * n + i];
            bb += c.x[k * n + j] * c.x[k * n + j];
          }
          cosine[i * n + j] = aa > 0 && bb > 0 ? ab / std::sqrt(aa * bb) : 0.0;
        }
      html << "<h2>The cosine-angle matrix</h2>\n"
           << matrix_figure(++number,
                            "Cosine of the angle between data sets' cosym "
                            "coordinates",
                            cosine, n, which);
      {
        std::map<std::int32_t, std::pair<json::Array, json::Array>> by;
        double top = 0.0;
        for (double v : clusters.model.reachability)
          if (std::isfinite(v))
            top = std::max(top, v);
        for (std::size_t k = 0; k < clusters.model.ordering.size(); ++k) {
          const std::size_t i = clusters.model.ordering[k];
          const double v = clusters.model.reachability[i];
          auto &[xs, ys] = by[clusters.labels[i]];
          xs.push_back(json::Value(static_cast<double>(k)));
          ys.push_back(json::Value(std::isfinite(v) ? v : 1.1 * top));
        }
        json::Array traces;
        for (auto &[label, xy] : by)
          traces.push_back(json::Value(json::Object{
              {"type", text("bar")},
              {"name", text(label == -1 ? std::string("outliers")
                                        : "cluster " + std::to_string(label))},
              {"x", json::Value(std::move(xy.first))},
              {"y", json::Value(std::move(xy.second))}}));
        html << "<h2>OPTICS</h2>\n"
             << figure(++number, traces,
                       json::Object{
                           {"title", text("Reachability, in OPTICS's order "
                                          "(infinite drawn at 1.1 x the "
                                          "largest)")},
                           {"xaxis", json::Value(json::Object{
                                         {"title", text("OPTICS's order")}})},
                           {"yaxis", json::Value(json::Object{
                                         {"title", text("reachability")}})},
                           {"bargap", json::Value(0.1)}});
      }
      if (c.dim >= 2) {
        std::map<std::int32_t, std::array<json::Array, 3>> by;
        for (std::size_t i = 0; i < n; ++i) {
          auto &v = by[clusters.labels[i]];
          v[0].push_back(json::Value(c.components[i * c.dim]));
          v[1].push_back(json::Value(c.components[i * c.dim + 1]));
          v[2].push_back(text("experiment " + std::to_string(which[i])));
        }
        json::Array traces;
        for (auto &[label, v] : by)
          traces.push_back(json::Value(json::Object{
              {"type", text("scatter")},
              {"mode", text("markers")},
              {"name", text(label == -1 ? std::string("outliers")
                                        : "cluster " + std::to_string(label))},
              {"x", json::Value(std::move(v[0]))},
              {"y", json::Value(std::move(v[1]))},
              {"text", json::Value(std::move(v[2]))}}));
        std::ostringstream xt, yt;
        xt.precision(3);
        yt.precision(3);
        xt << "principal component 1 (" << 100.0 * c.explained_variance_ratio[0]
           << " per cent)";
        yt << "principal component 2 (" << 100.0 * c.explained_variance_ratio[1]
           << " per cent)";
        html << "<h2>The coordinates' principal components</h2>\n"
             << figure(++number, traces,
                       json::Object{
                           {"title", text("Each data set's cosym "
                                          "coordinates, on their first two "
                                          "principal components")},
                           {"xaxis", json::Value(json::Object{
                                         {"title", text(xt.str())}})},
                           {"yaxis", json::Value(json::Object{
                                         {"title", text(yt.str())}})}});
      }
      if (!c.functional.empty()) {
        json::Array xs, ys;
        for (std::size_t k = 0; k < c.functional.size(); ++k) {
          xs.push_back(json::Value(c.dimensions[k]));
          ys.push_back(json::Value(c.functional[k]));
        }
        json::Array traces{
            json::Value(json::Object{{"type", text("scatter")},
                                     {"mode", text("lines+markers")},
                                     {"name", text("functional")},
                                     {"x", json::Value(std::move(xs))},
                                     {"y", json::Value(std::move(ys))}})};
        const std::size_t at = std::min(c.dim, c.functional.size()) - 1;
        traces.push_back(json::Value(json::Object{
            {"type", text("scatter")},
            {"mode", text("markers")},
            {"name", text("chosen")},
            {"marker",
             json::Value(json::Object{{"size", json::Value(std::int64_t{14})},
                                      {"symbol", text("circle-open")}})},
            {"x",
             json::Value(json::Array{json::Value(static_cast<double>(c.dim))})},
            {"y", json::Value(json::Array{json::Value(c.functional[at])})}}));
        html << "<h2>The dimensions</h2>\n"
             << figure(++number, traces,
                       json::Object{
                           {"title", text("The cosym functional by "
                                          "dimension, with outlier "
                                          "rejection; the dimension at its "
                                          "elbow")},
                           {"xaxis", json::Value(json::Object{
                                         {"title", text("dimensions")}})},
                           {"yaxis", json::Value(json::Object{
                                         {"title", text("functional")},
                                         {"type", text("log")}})}});
      }
      html << "</body></html>\n";
      const std::string html_path =
          args.value("--html", "mxi_correlation.html");
      std::ofstream file(html_path);
      file << html.str();
      if (!file)
        throw std::runtime_error("cannot write " + html_path);
      mxi::print("\nWrote the report to %s\n", html_path.c_str());
    }
    // Stage 4: each cluster written as its own file -- its data sets, any
    // crystal-less sweep experiment of theirs (the same image set and scan),
    // and their reflections, the ids renumbered (keep_experiments).
    if (args.has("--write-clusters") && !clusters.labels.empty()) {
      const json::Value document = read_experiment_document(args.positional[0]);
      const json::Array &all = document["experiment"].as_array();
      std::optional<json::Value> summary;
      if (rflx::has_experiments(args.positional[0]))
        summary = rflx::read_summary(args.positional[0]);
      const std::string prefix = args.value("--prefix", "cluster");
      std::set<std::int32_t> labels(clusters.labels.begin(),
                                    clusters.labels.end());
      labels.erase(-1);
      mxi::print("\n");
      for (std::int32_t label : labels) {
        // The cluster's data sets, each with its sweep, and their rows
        // renumbered: as mxi_split writes them (src/combine.hh).
        std::vector<bool> keep(all.size(), false);
        for (std::size_t i = 0; i < clusters.labels.size(); ++i)
          if (clusters.labels[i] == label)
            keep[which[i]] = true;
        const ExperimentsAndReflections part =
            select_experiments(document, reflections, keep);
        const json::Value &sub = part.document;
        const Table &table = part.reflections;
        const std::string path = prefix + "_" + std::to_string(label) + ".rflx";
        // The cluster's own history, not the whole run's: each record cut
        // to its crystals (summary_cut.hh), and this step's record after,
        // saying what it was cut from. Carried whole, its report had been
        // every crystal's (Graeme, 5 November).
        std::optional<json::Value> cut;
        if (summary) {
          json::Object own;
          own["program"] = json::Value("mxi_correlation");
          char stamp[32];
          const std::time_t now = std::time(nullptr);
          std::strftime(stamp, sizeof stamp, "%Y-%m-%dT%H:%M:%SZ",
                        std::gmtime(&now));
          own["time"] = json::Value(std::string(stamp));
          own["cluster"] = json::Value(static_cast<std::int64_t>(label));
          own["clusters"] =
              json::Value(static_cast<std::int64_t>(labels.size()));
          own["data_sets"] = json::Value(
              static_cast<std::int64_t>(members_count(clusters.labels, label)));
          own["of_data_sets"] =
              json::Value(static_cast<std::int64_t>(clusters.labels.size()));
          own["cut_from"] = json::Value(args.positional[0]);
          const json::Value record(std::move(own));
          cut = cut_summary(*summary, document, keep, &record);
        }
        rflx::write(path, &sub, &table, "mxi_correlation", false,
                    cut ? &*cut : nullptr);
        mxi::print("Wrote %s: cluster %d, %zu data sets, %zu reflections\n",
                   path.c_str(), label, members_count(clusters.labels, label),
                   table.nrows);
      }
    }
    if (args.has("--json")) {
      json::Array exps, r_rows, w_rows, merged;
      for (std::size_t i = 0; i < n; ++i) {
        exps.push_back(json::Value(static_cast<std::int64_t>(which[i])));
        merged.push_back(json::Value(static_cast<std::int64_t>(sizes[i])));
        json::Array rr, ww;
        for (std::size_t j = 0; j < n; ++j) {
          rr.push_back(json::Value(m.r[i * n + j]));
          ww.push_back(json::Value(m.w[i * n + j]));
        }
        r_rows.push_back(json::Value(std::move(rr)));
        w_rows.push_back(json::Value(std::move(ww)));
      }
      json::Object doc;
      doc["experiments"] = json::Value(std::move(exps));
      doc["merged_reflections"] = json::Value(std::move(merged));
      doc["r"] = json::Value(std::move(r_rows));
      doc["w"] = json::Value(std::move(w_rows));
      json::Array dims, func, comps, ratio;
      for (std::size_t k = 0; k < c.dimensions.size(); ++k) {
        dims.push_back(json::Value(c.dimensions[k]));
        func.push_back(json::Value(c.functional[k]));
      }
      for (std::size_t i = 0; i < c.n && c.dim > 0; ++i) {
        json::Array row;
        for (std::size_t k = 0; k < c.dim; ++k)
          row.push_back(json::Value(c.components[i * c.dim + k]));
        comps.push_back(json::Value(std::move(row)));
      }
      for (double v : c.explained_variance_ratio)
        ratio.push_back(json::Value(v));
      json::Array coords;
      for (double v : c.x)
        coords.push_back(json::Value(v));
      doc["dimension"] = json::Value(static_cast<std::int64_t>(c.dim));
      doc["scan_dimensions"] = json::Value(std::move(dims));
      doc["scan_functional"] = json::Value(std::move(func));
      doc["coordinates"] = json::Value(std::move(coords));
      doc["components"] = json::Value(std::move(comps));
      doc["explained_variance_ratio"] = json::Value(std::move(ratio));
      doc["functional"] = json::Value(c.final_functional);
      json::Array labels, order, reach, search;
      for (std::int32_t l : clusters.labels)
        labels.push_back(json::Value(static_cast<std::int64_t>(l)));
      for (std::size_t k : clusters.model.ordering) {
        order.push_back(json::Value(static_cast<std::int64_t>(k)));
        reach.push_back(json::Value(clusters.model.reachability[k]));
      }
      for (const auto &[ms, score] : clusters.scores) {
        json::Array pair;
        pair.push_back(json::Value(static_cast<std::int64_t>(ms)));
        pair.push_back(json::Value(score));
        search.push_back(json::Value(std::move(pair)));
      }
      doc["labels"] = json::Value(std::move(labels));
      doc["ordering"] = json::Value(std::move(order));
      doc["reachability_in_order"] = json::Value(std::move(reach));
      doc["min_samples"] =
          json::Value(static_cast<std::int64_t>(clusters.min_samples));
      doc["min_samples_scores"] = json::Value(std::move(search));
      json::dump_file(args.value("--json", "correlation.json"),
                      json::Value(std::move(doc)));
      mxi::print("\nWrote the matrix to %s\n",
                 args.value("--json", "correlation.json").c_str());
    }
  } catch (const std::exception &e) {
    mxi::eprint("mxi correlation: %s\n", e.what());
    return 1;
  }
  return 0;
}
