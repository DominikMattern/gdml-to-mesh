#include "InterfaceExtractor.hh"

#include <OpticalInterface.hh>
#include <VolumeInstance.hh>

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>

#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>

#include <BRepClass3d.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>

#include <TopAbs_Orientation.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>

#include <Message_Alert.hxx>
#include <Message_Gravity.hxx>
#include <Message_ListOfAlert.hxx>
#include <Message_Report.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepGProp.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>

#include <BRepClass3d_SolidClassifier.hxx>

#include <ShapeUpgrade_UnifySameDomain.hxx>

#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>

#include <TopoDS_Vertex.hxx>

#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using json = nlohmann::json;

// ============================================================
// HasRealSurface — reject null / empty-COMPOUND / degenerate
// (edge-or-vertex-only) intersection results.
//
// An empty TopoDS_Compound is NOT null, so the old
// `if (result.IsNull())` guard let zero-area touching results
// through. Require at least one face and a total area above a
// small floor.
// ============================================================

static bool HasRealSurface(const TopoDS_Shape &s, double area_floor_mm2) {
  if (s.IsNull())
    return false;

  TopExp_Explorer exp(s, TopAbs_FACE);
  if (!exp.More())
    return false; // empty COMPOUND → 0 faces

  GProp_GProps props;
  BRepGProp::SurfaceProperties(s, props);
  return props.Mass() > area_floor_mm2;
}

// ============================================================
// NormalPointsInto — sample a point + (orientation-corrected)
// normal on the first face of `boundary`, step 1 µm along it,
// and classify against `classifyAgainst`.
//
// Returns true if the outward normal points INTO that solid.
// `ok` is false when no face / no defined normal (caller should
// fall back).
// ============================================================

// BRepClass3d_SolidClassifier::Load() explores and spatially indexes the
// ENTIRE target shape -- for every daughter of a mother with thousands of
// daughters (LAr), `classifyAgainst` is that same mother, and it got
// rebuilt from scratch on every single call. Confirmed via live `sample`
// profiling (OrientInterfaceClassifier -> NormalPointsInto ->
// BRepClass3d_SolidClassifier). Cache the loaded
// classifier per distinct target shape instead, so the same "lar" (or
// any other repeated target) is indexed once, not once per interface.
// thread_local because BRepClass3d_SolidClassifier is not safe to share
// across threads calling Perform() concurrently -- each thread builds
// its own copy of whichever few target shapes it happens to classify
// against, which is still a tiny number compared to the interface count.
static BRepClass3d_SolidClassifier &
CachedClassifierFor(const TopoDS_Shape &target) {
  thread_local std::unordered_map<const void *, BRepClass3d_SolidClassifier>
      tlCache;
  const void *key = target.TShape().get();
  auto it = tlCache.find(key);
  if (it != tlCache.end())
    return it->second;
  // operator[] default-constructs the value IN PLACE inside the map --
  // BRepClass3d_SolidClassifier has no copy/move constructor, so
  // emplace()-ing an already-built temporary into the map won't compile.
  BRepClass3d_SolidClassifier &clf = tlCache[key];
  clf.Load(target);
  return clf;
}

static bool NormalPointsInto(const TopoDS_Shape &boundary,
                             const TopoDS_Shape &classifyAgainst, bool &ok) {
  ok = false;

  TopExp_Explorer exp(boundary, TopAbs_FACE);
  if (!exp.More())
    return false;

  TopoDS_Face face = TopoDS::Face(exp.Current());
  BRepAdaptor_Surface surf(face);

  // BRepTools::UVBounds gives the trimmed-face bounds, tighter
  // than BRepAdaptor_Surface::First/LastUParameter which returns
  // the bounds of the underlying (untrimmed) surface.
  double u1, u2, v1, v2;
  BRepTools::UVBounds(face, u1, u2, v1, v2);
  double u = 0.5 * (u1 + u2);
  double v = 0.5 * (v1 + v2);

  BRepLProp_SLProps props(surf, u, v, 1, 1e-7);
  if (!props.IsNormalDefined())
    return false;

  gp_Pnt pt;
  surf.D0(u, v, pt);
  gp_Dir n = props.Normal();

  // BRepLProp returns the parametric surface normal and ignores
  // the TopoDS orientation flag — apply it manually.
  if (face.Orientation() == TopAbs_REVERSED)
    n.Reverse();

  constexpr double eps = 1e-4; // 0.1 µm in mm
  gp_Pnt test(pt.X() + eps * n.X(), pt.Y() + eps * n.Y(), pt.Z() + eps * n.Z());

  BRepClass3d_SolidClassifier &clf = CachedClassifierFor(classifyAgainst);
  clf.Perform(test, 1e-7);

  ok = true;
  return clf.State() == TopAbs_IN;
}

// ============================================================
// Orientation results: normals point from inside toward outside.
// ============================================================

struct OrientResult {
  TopoDS_Shape boundary;
  const VolumeInstance *inside;
  const VolumeInstance *outside;
};

// ============================================================
// OrientInterfaceClassifier — sibling↔sibling case.
//
// Labels follow the normal direction (the volume the normal
// points toward is lv_outside). For detector interfaces the
// detector is forced to lv_inside; if it would end up outside
// the mesh winding is reversed. This reproduces the original
// OrientInterface behaviour exactly.
// ============================================================

static OrientResult OrientInterfaceClassifier(const TopoDS_Shape &boundary,
                                              const VolumeInstance &A,
                                              const VolumeInstance &B,
                                              bool A_is_detector,
                                              bool B_is_detector) {
  bool ok = false;
  bool test_in_B = NormalPointsInto(boundary, B.shape, ok);
  if (!ok)
    return {boundary, &A, &B}; // fallback

  const VolumeInstance *vol_in = test_in_B ? &A : &B;
  const VolumeInstance *vol_out = test_in_B ? &B : &A;

  if (!A_is_detector && !B_is_detector)
    return {boundary, vol_in, vol_out};

  bool detector_is_inside =
      (A_is_detector && vol_in == &A) || (B_is_detector && vol_in == &B);

  if (detector_is_inside)
    return {boundary, vol_in, vol_out};

  // Detector ended up as lv_outside → flip mesh, swap labels.
  TopoDS_Shape flipped = boundary;
  flipped.Reverse();
  return {flipped, vol_out, vol_in};
}

// ============================================================
// OrientInterfaceForced — mother↔daughter (containment) case.
//
// The mother is always lv_outside, the daughter lv_inside
// (which is also what optical detectors require). The mesh
// winding is made deterministic: the normal must point from the
// daughter into the mother; if not, the boundary is reversed.
// ============================================================

static OrientResult OrientInterfaceForced(const TopoDS_Shape &boundary,
                                          const VolumeInstance &daughter,
                                          const VolumeInstance &mother) {
  bool ok = false;
  bool points_into_mother = NormalPointsInto(boundary, mother.shape, ok);

  TopoDS_Shape oriented = boundary;
  if (ok && !points_into_mother)
    oriented.Reverse();

  return {oriented, &daughter, &mother};
}

// ============================================================
// EnlargedBox — bbox of a shape inflated by the fuzzy gap so
// that exactly-touching / sub-µm-separated shapes are not culled.
// ============================================================

static Bnd_Box EnlargedBox(const TopoDS_Shape &s, double gap) {
  Bnd_Box b;
  BRepBndLib::Add(s, b);
  b.Enlarge(gap);
  return b;
}

// ============================================================
// VolCache — per-volume bbox + exploded faces + per-face bbox,
// all computed ONCE.
//
// Previously the O(N^2) pair loops rebuilt this data on every
// candidate pair: the sibling cull called EnlargedBox() on both
// shapes (a full BRepBndLib::Add each), and FindSharedFaces
// re-exploded BOTH solids into faces + face boxes on every call.
// With one flat mother (LAr) holding ~469 daughters that is
// ~110k pairs, so each volume's box + face list was rebuilt
// hundreds of times — the actual cause of the multi-hour run.
// Caching turns the broad phase into O(1) precomputed box tests.
//
// Boxes are enlarged by fuzzy_mm so the broad-phase cull never
// rejects a pair the fuzzy Boolean would still treat as touching.
//
// fuzzy_mm is deliberately ONE fixed value for every pair, not scaled
// with the size of the shapes: what bounds it is the thinnest layer or
// gap in the model, not the size of a body. A size-scaled tolerance
// (1e-5 x bbox diagonal, capped at 10 um) made the 1 um TPB coating of
// the L-200 fibers and the 0.6 um TPB layer of the WLSR "flush" with
// the volume inside them, so the inner volume stole the coating's
// whole outer surface and the layer vanished optically.
// ============================================================

struct VolCache {
  Bnd_Box box; // enlarged by fuzzy_mm
  std::vector<TopoDS_Face> faces;
  std::vector<Bnd_Box> faceBox; // each enlarged by fuzzy_mm
};

// ============================================================
// FacesMayTouch — cheap pre-filter before an expensive per-face
// BRepAlgoAPI_Common, in two tiers:
//
//   1. BOTH faces planar (O(1), exact): every face
//      SolidConverter::ConvertViaPolyhedron produces (G4Polyhedron-
//      tessellated solids -- PMT domes, HPGe crystals, and
//      critically the ~200-point genericPolycone-derived fiber bend
//      segments) is built via BRepBuilderAPI_MakePolygon +
//      BRepBuilderAPI_MakeFace, i.e. a genuine flat Geom_Plane, never
//      a curved analytic surface. Two non-coplanar planes cannot
//      share a real coincident patch no matter their position, so
//      comparing plane normal + offset directly (a couple of dot
//      products) rules them out exactly. Confirmed the dominant cost
//      for bend-fiber-vs-bend-fiber sibling checks (~15-28s each) was
//      exactly this per-pair Common call (see memory:
//      project-legend200-fiber-lar-stall).
//
//   2. ONE planar + one curved analytic (approximate, sample-based):
//      e.g. a fiber's flat facet against "lar" (a G4UnionSolid,
//      converted via a real BRepAlgoAPI_Fuse of its analytic
//      constituents -- ConvertUnion -- so its faces stay genuine
//      cylinders/cones, never flattened). Tier 1 can't shortcut this
//      combination at all (it requires BOTH sides planar), which is
//      exactly why it didn't help the fiber<->lar mother-daughter
//      stall. Here, project the planar face's own vertices onto the
//      curved surface (GeomAPI_ProjectPointOnSurf, a single-point
//      projection against one known analytic surface -- NOT the
//      whole-shape BRepExtrema_DistShapeShape search that was tried
//      and made things worse) and rule the pair out only if every
//      sampled vertex is farther than the fuzzy tolerance.
//
//   3. Neither/both curved: can't cheaply decide, fall through.
//
// Returns true ("can't cheaply rule out, do the real check") for
// tier 3 and whenever tier 1/2 don't prove non-intersection, so this
// never risks a false negative -- it only ever skips work it can
// prove is unnecessary.
// ============================================================

static bool FacesMayTouch(const TopoDS_Face &fa, const TopoDS_Face &fb,
                          double fuzzy_mm) {
  Handle(Geom_Surface) sa = BRep_Tool::Surface(fa);
  Handle(Geom_Surface) sb = BRep_Tool::Surface(fb);
  Handle(Geom_Plane) pa = Handle(Geom_Plane)::DownCast(sa);
  Handle(Geom_Plane) pb = Handle(Geom_Plane)::DownCast(sb);

  if (!pa.IsNull() && !pb.IsNull()) {
    // Tier 1: both planar -- exact plane-vs-plane comparison.
    const gp_Dir na = pa->Pln().Axis().Direction(); // copy: Pln() is a temporary
    const gp_Dir nb = pb->Pln().Axis().Direction();

    // normals must be parallel or anti-parallel within a small angular
    // tolerance (coplanar faces can be wound either direction depending
    // on which solid "owns" them)
    double dot = na.Dot(nb);
    constexpr double kAngTol = 1e-3;
    if (std::abs(std::abs(dot) - 1.0) > kAngTol)
      return false;

    // planes must sit at (nearly) the same offset along that normal
    double dist = pb->Pln().Distance(pa->Pln().Location());
    return dist <= fuzzy_mm;
  }

  if (pa.IsNull() == pb.IsNull())
    return true; // both curved (or somehow both null) -- can't cheaply decide

  // Tier 2: one planar, one curved -- sample the planar face's own
  // vertices and check their distance to the curved surface directly.
  const TopoDS_Face &planarFace = pa.IsNull() ? fb : fa;
  const Handle(Geom_Surface) &curvedSurf = pa.IsNull() ? sa : sb;

  bool sampled_any = false;
  for (TopExp_Explorer ve(planarFace, TopAbs_VERTEX); ve.More(); ve.Next()) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(ve.Current()));
    GeomAPI_ProjectPointOnSurf proj(p, curvedSurf);
    sampled_any = true;
    if (proj.NbPoints() > 0 && proj.LowerDistance() <= fuzzy_mm)
      return true; // at least one vertex close enough -- can't rule out
  }

  return !sampled_any; // no vertices found (shouldn't happen) -> don't
                       // risk a false negative, fall through to the
                       // real check instead of skipping blind
}

// ============================================================
// BuildBoolean — run a Boolean operation exactly once.
//
// The two-shape constructors of BRepAlgoAPI_Common/Cut already call
// Build(), so setting the fuzzy value afterwards and building again
// ran every operation twice, the first time without fuzzy value.
//
// Non-destructive: by default a Boolean may modify its arguments
// (e.g. raise the tolerances of their edges and vertices). The
// arguments here are volume faces and interface boundaries that
// other threads use at the same time, so they must stay untouched.
//
// Arguments and tools are LISTS of shapes, and every shape in them must
// be free of self-interference: OCC requires that sub-shapes of ONE
// argument which touch or overlap geometrically share that topology,
// otherwise the result is undefined (BOPAlgo_AlertSelfInterferingShape).
// Faces from different Booleans never share topology, so a compound of
// them (a patch from FindSharedFaces, or several patches) must not be
// passed as one argument; FacesOf() splits it into a list of single
// faces instead, which may interfere with each other freely. Passing all
// patches of a face as one compound left the coincident part of the
// SiPM wraps' cylindrical pocket walls in L-200 uncut, while Build()
// reported success.
//
// OCC's alerts are counted per type (summary at the end of Extract);
// errors and self-interference are also reported where they happen.
// ============================================================

static std::map<std::string, long> g_boolean_alerts; // alert type -> count

static void ResetBooleanAlerts() { g_boolean_alerts.clear(); }

static void PrintBooleanAlerts() {
  if (g_boolean_alerts.empty())
    return;
  std::cout << "Alerts of OCC Boolean operations (type: count):\n";
  for (const auto &kv : g_boolean_alerts)
    std::cout << "  " << kv.first << ": " << kv.second << "\n";
}

// every face of `s` as a list entry of its own (see above)
static TopTools_ListOfShape FacesOf(const TopoDS_Shape &s) {
  TopTools_ListOfShape faces;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    faces.Append(e.Current());
  return faces;
}

static TopTools_ListOfShape ListOf(const TopoDS_Shape &s) {
  TopTools_ListOfShape list;
  list.Append(s);
  return list;
}

template <class BooleanOp>
static void BuildBoolean(BooleanOp &op, const TopTools_ListOfShape &arguments,
                         const TopTools_ListOfShape &tools, double fuzzy_mm,
                         const std::string &context) {
  op.SetArguments(arguments);
  op.SetTools(tools);
  op.SetFuzzyValue(fuzzy_mm);
  op.SetNonDestructive(Standard_True);
  op.Build();

  const Handle(Message_Report) &report = op.GetReport();
  if (report.IsNull())
    return;
  std::vector<std::string> serious; // reported where they happen
  std::map<std::string, long> seen;
  for (Message_Gravity g : {Message_Warning, Message_Fail}) {
    for (const Handle(Message_Alert) &alert : report->GetAlerts(g)) {
      std::string name = alert->GetMessageKey();
      ++seen[name];
      if (g == Message_Fail || name == "BOPAlgo_AlertSelfInterferingShape")
        serious.push_back(name);
    }
  }
  if (seen.empty())
    return;
#pragma omp critical(boolean_alerts)
  {
    for (const auto &kv : seen)
      g_boolean_alerts[kv.first] += kv.second;
    if (!serious.empty()) {
      std::sort(serious.begin(), serious.end());
      serious.erase(std::unique(serious.begin(), serious.end()), serious.end());
      std::cout << "  [WARN] Boolean in " << context << ":";
      for (const auto &n : serious)
        std::cout << " " << n;
      std::cout << "\n";
    }
  }
}

// two single shapes (faces of volumes: free of self-interference)
template <class BooleanOp>
static void BuildBoolean(BooleanOp &op, const TopoDS_Shape &argument,
                         const TopoDS_Shape &tool, double fuzzy_mm,
                         const std::string &context) {
  BuildBoolean(op, ListOf(argument), ListOf(tool), fuzzy_mm, context);
}

// ============================================================
// FindSharedFaces — detect coincident faces between two solids.
//
// Iterates face pairs (bbox pre-filtered) and runs a 2D
// face-on-face BRepAlgoAPI_Common with a fuzzy value. Coincident
// faces yield a real-area patch; these are merged into one
// compound. Returns a null shape if no genuine shared face.
//
// Retained for callers that pass DERIVED shapes not present in
// the per-volume cache (steal_for passes flush footprints and
// existing interface boundaries).
// ============================================================

static TopoDS_Shape FindSharedFaces(const TopoDS_Shape &solidA,
                                    const TopoDS_Shape &solidB, double fuzzy_mm,
                                    double area_floor_mm2) {
  std::vector<TopoDS_Face> facesA, facesB;
  std::vector<Bnd_Box> boxA, boxB;

  for (TopExp_Explorer e(solidA, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    facesA.push_back(f);
    boxA.push_back(EnlargedBox(f, fuzzy_mm));
  }
  for (TopExp_Explorer e(solidB, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    facesB.push_back(f);
    boxB.push_back(EnlargedBox(f, fuzzy_mm));
  }

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  bool any = false;

  for (size_t a = 0; a < facesA.size(); ++a) {
    for (size_t b = 0; b < facesB.size(); ++b) {

      if (boxA[a].IsOut(boxB[b]))
        continue; // face-level cull

      if (!FacesMayTouch(facesA[a], facesB[b], fuzzy_mm))
        continue; // geometry-level cull -- see FacesMayTouch

      BRepAlgoAPI_Common common;
      BuildBoolean(common, facesA[a], facesB[b], fuzzy_mm, "FindSharedFaces");
      if (!common.IsDone())
        continue;

      TopoDS_Shape r = common.Shape();
      if (!HasRealSurface(r, area_floor_mm2))
        continue;

      builder.Add(out, r);
      any = true;
    }
  }

  return any ? TopoDS_Shape(out) : TopoDS_Shape();
}

// ============================================================
// FindSharedFacesCached — identical logic to FindSharedFaces but
// takes precomputed faces + per-face boxes for both solids, so
// nothing is re-exploded or re-boxed per pair. Used on the two
// hot loops where both operands are cached volumes.
// ============================================================

static TopoDS_Shape FindSharedFacesCached(
    const std::vector<TopoDS_Face> &facesA, const std::vector<Bnd_Box> &boxA,
    const std::vector<TopoDS_Face> &facesB, const std::vector<Bnd_Box> &boxB,
    double fuzzy_mm, double area_floor_mm2) {
  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  bool any = false;

  for (size_t a = 0; a < facesA.size(); ++a) {
    for (size_t b = 0; b < facesB.size(); ++b) {

      if (boxA[a].IsOut(boxB[b]))
        continue; // face-level cull

      if (!FacesMayTouch(facesA[a], facesB[b], fuzzy_mm))
        continue; // geometry-level cull -- see FacesMayTouch

      BRepAlgoAPI_Common common;
      BuildBoolean(common, facesA[a], facesB[b], fuzzy_mm, "FindSharedFaces");
      if (!common.IsDone())
        continue;

      TopoDS_Shape r = common.Shape();
      if (!HasRealSurface(r, area_floor_mm2))
        continue;

      builder.Add(out, r);
      any = true;
    }
  }

  return any ? TopoDS_Shape(out) : TopoDS_Shape();
}

// ============================================================
// ToFaceCompound — flatten any shape into a TopoDS_Compound of
// its faces.
//
// mother.shape / daughter.shape for G4 primitives (box, tubs,
// cons, sphere, ...) are genuine TopoDS_SOLIDs, not shells. When a
// daughter has no sibling/flush contact to cut, the mother↔daughter
// boundary was previously left as that raw solid — SurfaceMesher's
// "skip volumetric intersections" guard then silently dropped the
// WHOLE interface (ShapeType() == TopAbs_SOLID), even though the
// daughter's own outer surface is exactly the interface we want.
// ============================================================

static TopoDS_Shape ToFaceCompound(const TopoDS_Shape &s) {
  if (s.ShapeType() == TopAbs_COMPOUND)
    return s;

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    builder.Add(out, e.Current());
  return out;
}

// ============================================================
// UnifyCoplanarFaces — merge a shape's many small same-domain
// (coplanar/connected) faces into far fewer, larger faces.
//
// Tessellated solids are fan-triangulated into hundreds of tiny
// individual planar faces. SubtractPatches's face-by-face Cut was
// designed assuming "one real flat wall vs. one overlapping patch"
// — a clean coplanar 2D cut. Instead it was getting "one tiny
// triangle vs. up to ~800 tiny triangles from a differently-
// tessellated neighbour", which is a far messier Boolean input:
// confirmed via [DIAG] instrumentation that BRepAlgoAPI_Cut
// reported success (IsDone()) while silently removing only 6-12%
// of the true overlap, regardless of how precisely the candidate
// patches were bbox-culled. Unifying same-domain faces first turns
// that back into the small number of real, large flat faces the
// algorithm actually expects. Falls back to the original shape if
// unification fails — never worse than before.
//
// NOTE: relaxing SetLinearTolerance/SetAngularTolerance to merge
// near-(but not exactly)-coplanar tessellation facets was tried and
// made a known-broken case (PMTvacuum's remainder after two stolen
// patches) measurably WORSE -- removed area dropped from 5667mm² to
// 2837mm² out of a 6214mm² target, and it introduced non-manifold
// edges/degenerate triangles that weren't there before. Reverted.
// ============================================================

static TopoDS_Shape UnifyCoplanarFaces(const TopoDS_Shape &s) {
  if (s.IsNull())
    return s;
  try {
    ShapeUpgrade_UnifySameDomain unify(s, /*UnifyEdges=*/true,
                                       /*UnifyFaces=*/true,
                                       /*ConcatBSplines=*/false);
    unify.Build();
    TopoDS_Shape result = unify.Shape();
    if (!result.IsNull())
      return result;
  } catch (...) {
  }
  return s;
}

// ============================================================
// SubtractPatches — remove shared sibling patches from a
// mother↔daughter boundary so each surface region belongs to
// exactly one interface (no double coverage).
//
// Works face-by-face (each cut is a coplanar 2D operation,
// the robust regime), always as an EXACT Cut. On a failed cut the
// full face is kept and a warning is logged — never silently wrong.
//
// Faces are never kept or dropped whole by how much of them a patch
// covers: a partly covered face dropped whole leaves a hole (a ray
// crosses from one volume into the other without meeting any
// surface), one kept whole double-covers the overlap with two
// interfaces of different media; both show up as medium mismatches
// in the ray tracer. The fragmentation exact cuts can cause on
// tessellated input is handled by UnifyCoplanarFaces instead.
// ============================================================

static TopoDS_Shape SubtractPatches(const TopoDS_Shape &boundary_raw,
                                    const std::vector<TopoDS_Shape> &patches,
                                    double fuzzy_mm, double area_floor_mm2,
                                    int iface_id, bool &warned) {
  if (patches.empty())
    return ToFaceCompound(boundary_raw); // fast path: no sibling contact,
                                          // but still normalize a raw solid
                                          // down to its face compound

  // Merge each side's many small tessellation-derived faces into fewer,
  // larger same-domain faces before doing any per-face Cut work below
  // (see UnifyCoplanarFaces).
  TopoDS_Shape boundary = UnifyCoplanarFaces(boundary_raw);

  // Sanity check: two DIFFERENT sibling-contact patches on the same
  // daughter should not themselves overlap each other — that would mean
  // the same physical region got claimed as touching two different
  // neighbours (seen in practice: a daughter with many siblings where
  // FindSharedFacesCached returned near the daughter's ENTIRE surface
  // as "shared" with several of them at once). Bbox-culled first (same
  // pattern as everywhere else in this file) so this stays cheap for
  // the common case of few, non-overlapping patches — only patches
  // whose boxes actually overlap pay for the real Boolean below.
  if (patches.size() > 1) {
    std::vector<Bnd_Box> patchBox(patches.size());
    std::vector<double> patchArea(patches.size());
    for (size_t k = 0; k < patches.size(); ++k) {
      patchBox[k] = EnlargedBox(patches[k], fuzzy_mm);
      GProp_GProps pp;
      BRepGProp::SurfaceProperties(patches[k], pp);
      patchArea[k] = pp.Mass();
    }
    int suspicious = 0;
    for (size_t i = 0; i < patches.size(); ++i) {
      for (size_t j = i + 1; j < patches.size(); ++j) {
        if (patchBox[i].IsOut(patchBox[j]))
          continue; // not touching -> skip the expensive Boolean entirely
        BRepAlgoAPI_Common common;
        BuildBoolean(common, FacesOf(patches[i]), FacesOf(patches[j]), fuzzy_mm,
                     "patch overlap check of interface " +
                         std::to_string(iface_id));
        if (!common.IsDone())
          continue;
        GProp_GProps op;
        BRepGProp::SurfaceProperties(common.Shape(), op);
        double overlap_area = op.Mass();
        // flag only a SUSPICIOUS (near-total) overlap, not incidental
        // edge-sharing between two genuinely distinct small patches
        if (overlap_area > 0.5 * std::min(patchArea[i], patchArea[j]))
          ++suspicious;
      }
    }
    if (suspicious > 0 && !warned) {
      std::cout << "  [WARN] interface " << iface_id << ": " << suspicious
                << " sibling-contact patch pair(s) suspiciously overlap "
                   "each other (possible double-counted contact)\n";
      warned = true;
    }
  }

  std::vector<TopoDS_Face> subfaces;
  std::vector<Bnd_Box> subbox;
  double sum_patch_area = 0.0;
  for (const auto &patch : patches) {
    TopoDS_Shape unified_patch = UnifyCoplanarFaces(patch);
    GProp_GProps pp;
    BRepGProp::SurfaceProperties(unified_patch, pp);
    sum_patch_area += pp.Mass();
    for (TopExp_Explorer pe(unified_patch, TopAbs_FACE); pe.More(); pe.Next()) {
      TopoDS_Face pf = TopoDS::Face(pe.Current());
      subfaces.push_back(pf);
      subbox.push_back(EnlargedBox(pf, fuzzy_mm));
    }
  }

  // NOTE: a "single whole-shape BRepAlgoAPI_Cut instead of the per-face
  // loop below" attempt was tried and reverted -- it fails outright
  // (IsDone()==false) on PMTvacuum's remainder after the
  // photocathode-cap patch is subtracted.

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);

  double removed_area = 0.0; // how much surface the cuts actually removed

  for (TopExp_Explorer e(boundary, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    Bnd_Box fb = EnlargedBox(f, fuzzy_mm);

    // collect the patch SUB-FACES whose bbox overlaps this face's bbox,
    // each as a tool of its own (see BuildBoolean: sub-faces of different
    // patches touch without sharing topology). A bbox overlap does not
    // imply coincidence (a perpendicular neighbour face shares an edge);
    // such tools remove nothing.
    TopTools_ListOfShape local;
    for (size_t k = 0; k < subfaces.size(); ++k) {
      if (fb.IsOut(subbox[k]))
        continue;
      local.Append(subfaces[k]);
    }
    const bool hasLocal = !local.IsEmpty();

    if (!hasLocal) {
      builder.Add(out, f); // face fully borders the mother
      continue;
    }

    GProp_GProps fprops;
    BRepGProp::SurfaceProperties(f, fprops);
    double orig_area = fprops.Mass();

    BRepAlgoAPI_Cut cut;
    BuildBoolean(cut, ListOf(f), local, fuzzy_mm,
                 "SubtractPatches of interface " + std::to_string(iface_id));

    if (!cut.IsDone()) {
      // fragile cut failed -> keep whole face, warn (possible overlap)
      builder.Add(out, f);
      if (!warned) {
        std::cout << "  [WARN] interface " << iface_id
                  << ": coplanar Cut failed; keeping full face "
                     "(possible double coverage)\n";
        warned = true;
      }
      continue;
    }

    TopoDS_Shape rem = cut.Shape();
    if (rem.IsNull()) { // face fully covered by the patches -> drop
      removed_area += orig_area;
      continue;
    }

    GProp_GProps rprops;
    BRepGProp::SurfaceProperties(rem, rprops);
    double rem_area = rprops.Mass();
    removed_area += (orig_area - rem_area);

    if (rem_area <= area_floor_mm2)
      continue; // fully covered -> drop

    for (TopExp_Explorer ce(rem, TopAbs_FACE); ce.More(); ce.Next())
      builder.Add(out, TopoDS::Face(ce.Current()));
  }

  // aggregate sanity check: every shared patch should have been removed
  // from exactly one daughter face. If much less area was removed than the
  // patches cover, some coplanar overlap was missed → possible double
  // coverage. (A per-face check would false-positive on perpendicular
  // neighbour faces that merely share an edge with a patch.)
  //
  // The tolerance is RELATIVE (1 % of the patch area): a coincident curved
  // face and its cut counterpart are tessellated slightly differently, so a
  // full removal lands a fraction of a mm² short of the patch area. An
  // absolute floor would false-alarm on every large curved interface.
  double agg_tol = std::max(area_floor_mm2, 0.01 * sum_patch_area);
  if (removed_area < sum_patch_area - agg_tol && !warned) {
    std::cout << "  [WARN] interface " << iface_id << ": subtracted "
              << removed_area << " mm² but siblings share " << sum_patch_area
              << " mm² (possible double coverage)\n";
    warned = true;
  }

  // Each per-face Cut above operates independently, so a remainder that
  // should read as one connected region (e.g. an annular strip left after
  // cutting a cap out of a dome) can come out as many small same-domain
  // fragments. Merge them back down before returning; falls back to the un-merged compound
  // if unification fails, never worse than before.
  return UnifyCoplanarFaces(out);
}

// ============================================================
// Extract
// ============================================================

void InterfaceExtractor::Extract(
    DetectorAssembly &assembly,
    const std::map<std::string, int> &optical_detectors, double fuzzy_mm) {
  auto &volumes = assembly.volumes;

  // The mother-group loop below is the outer `#pragma omp parallel for`
  // (ACROSS groups); each group has inner `parallel for` loops over its
  // sibling pairs and daughters. Capping active nesting at 1 level makes
  // the inner loops run serially while the outer team is active, so the
  // two never compound into N*N threads. When a batch holds a single
  // group, the outer region is inactive (its `if` clause) and the inner
  // loops get the full team instead. The previous cap is restored when
  // Extract returns, since it is a process-wide setting.
  struct MaxActiveLevelsGuard {
    int previous = omp_get_max_active_levels();
    ~MaxActiveLevelsGuard() { omp_set_max_active_levels(previous); }
  } max_active_levels_guard;
  omp_set_max_active_levels(1);

  constexpr double kAreaFloor = 1e-6; // mm² — reject degenerate patches
  ResetBooleanAlerts();

  std::cout << "\nChecking interfaces (fuzzy = " << fuzzy_mm << " mm)...\n"
            << std::endl;

  // --------------------------------------------------------
  // index maps. volumes[k].id is NOT guaranteed to equal k if
  // a node was skipped, so resolve ids through an explicit map.
  // children_of is ordered (std::map) for deterministic output.
  // --------------------------------------------------------

  std::unordered_map<uint64_t, size_t> id_to_index;
  for (size_t i = 0; i < volumes.size(); ++i)
    id_to_index[volumes[i].id] = i;

  std::map<uint64_t, std::vector<size_t>> children_of;
  for (size_t i = 0; i < volumes.size(); ++i)
    children_of[volumes[i].mother_id].push_back(i);

  // --------------------------------------------------------
  // per-volume cache: bbox + faces + per-face bbox, computed
  // ONCE (indexed by position in `volumes`, the same index
  // stored in children_of / id_to_index). This replaces the
  // repeated EnlargedBox()/face-explosion the pair loops used
  // to do on every candidate pair.
  // --------------------------------------------------------

  std::vector<VolCache> cache(volumes.size());
  for (size_t i = 0; i < volumes.size(); ++i) {
    BRepBndLib::Add(volumes[i].shape, cache[i].box);
    cache[i].box.Enlarge(fuzzy_mm);
    for (TopExp_Explorer e(volumes[i].shape, TopAbs_FACE); e.More(); e.Next()) {
      TopoDS_Face f = TopoDS::Face(e.Current());
      Bnd_Box b;
      BRepBndLib::Add(f, b);
      b.Enlarge(fuzzy_mm);
      cache[i].faces.push_back(f);
      cache[i].faceBox.push_back(std::move(b));
    }
  }

  // shared sibling patches accumulated per daughter VOLUME id, to be
  // cut out of the corresponding mother↔daughter boundaries
  std::unordered_map<uint64_t, std::vector<TopoDS_Shape>> shared_per_daughter;

  // emitted interfaces grouped by participating VOLUME id. A flush
  // daughter looks up its mother's outward interfaces here to
  // re-attribute ("steal") the surface region it covers.
  std::unordered_map<uint64_t, std::vector<int>> interfaces_of_volume;

  auto is_det = [&](const VolumeInstance &v) {
    return optical_detectors.count(v.name) > 0;
  };

  // --------------------------------------------------------
  // Hidden interfaces. Two volumes of the same material have no
  // optical boundary (G4OpBoundaryProcess ignores such steps), so
  // no interface between them is written out. Their contact patch
  // is still recorded as a HIDDEN interface whenever one of the two
  // has daughters: a flush daughter can only take over ("steal")
  // a region of its mother's surface that exists as an interface.
  // Without it, a daughter D of A lying flush on a same-material
  // contact A|B would never get its D↔B interface, and a daughter
  // E of a same-material D in M (LAr region in LAr) its E↔M. Hidden
  // interfaces take part in stealing like any other and are
  // dropped before the final sort; same material is the only
  // criterion, so it cannot disagree with the drop below.
  // --------------------------------------------------------
  auto has_daughters = [&](const VolumeInstance &v) {
    return children_of.count(v.id) > 0;
  };
  auto hidden = [](const TopoDS_Shape &boundary, const VolumeInstance &A,
                   const VolumeInstance &B) {
    return OrientResult{boundary, &A, &B};
  };

  auto emit = [&](const VolumeInstance &A, const VolumeInstance &B,
                  const OrientResult &orient, bool A_det, bool B_det) {
    OpticalInterface iface;
    iface.id = (int)assembly.interfaces.size();
    iface.volumeA = (int)A.id;
    iface.volumeB = (int)B.id;
    iface.nameA = A.name;
    iface.nameB = B.name;
    iface.materialA = A.material;
    iface.materialB = B.material;
    iface.pv_inside = orient.inside->name;
    iface.pv_outside = orient.outside->name;
    iface.lv_inside = orient.inside->lv_name;
    iface.lv_outside = orient.outside->lv_name;
    iface.mat_inside = orient.inside->material;
    iface.mat_outside = orient.outside->material;
    iface.is_detector = A_det || B_det;
    if (A_det)
      iface.detector_channel = optical_detectors.at(A.name);
    else if (B_det)
      iface.detector_channel = optical_detectors.at(B.name);
    iface.boundary = orient.boundary;
    iface.volume_inside = (int)orient.inside->id;
    assembly.interfaces.push_back(iface);

    interfaces_of_volume[A.id].push_back(iface.id);
    interfaces_of_volume[B.id].push_back(iface.id);

    if (A.material == B.material)
      return; // hidden interface, see above

    std::cout << "INTERFACE " << iface.id << ":\n  " << iface.pv_inside << " ("
              << iface.mat_inside << ")\n"
              << "  --> " << iface.pv_outside << " (" << iface.mat_outside
              << ")\n"
              << (iface.is_detector
                      ? "  detector channel: " +
                            std::to_string(iface.detector_channel) + "\n"
                      : "")
              << std::endl;
  };

  // --------------------------------------------------------
  // steal_for — re-attribute the part of a mother's OUTWARD
  // interfaces that a flush daughter D actually occupies.
  //
  // For every already-emitted interface M↔X where X lies
  // OUTSIDE M (sibling of M, or M's own mother — not a child
  // of M), the region covered by D's flush footprint is cut
  // out of M↔X and re-emitted as D↔X. Relies on top-down
  // (BFS) traversal so all M↔X already exist, and recurses
  // naturally for flush grand-daughters.
  // --------------------------------------------------------

  // Patches stolen from an M↔X interface, accumulated across ALL of M's
  // flush daughters within one mother_id iteration, applied in one
  // combined SubtractPatches call after that iteration's daughters loop
  // (see below) instead of one sequential call per daughter: fewer
  // Booleans, and no re-cutting of an already cut (fragmented) boundary.
  // Matches how the main containment path already batches
  // shared_per_daughter + flush together.
  //
  // Passed in explicitly (rather than captured) because the mother-group
  // loop below now runs whole groups concurrently (one per thread) --
  // each group needs its OWN accumulator, not one shared across groups.
  //
  // Locking: only the access to the shared containers is serialized,
  // in two short critical sections; the Booleans run lock-free in
  // between. The boundaries read in (a) cannot change before (c):
  // within this group they are only cut after its daughters loop, and
  // no concurrently running group touches an interface of M (that
  // would need an interface between the two groups, which the
  // colouring of the level loop excludes). Interfaces emitted
  // meanwhile by daughters of M (M↔D', D'↔X, sibling contacts) are
  // never steal targets of M's daughters, so the snapshot is complete.
  auto steal_for = [&](const VolumeInstance &D, const VolumeInstance &M,
                       const TopoDS_Shape &flush,
                       std::unordered_map<int, std::vector<TopoDS_Shape>> &pending_steals) {
    struct Target {
      int idx;
      const VolumeInstance *X;
      TopoDS_Shape boundary;
    };
    struct Steal {
      int idx;
      const VolumeInstance *X;
      TopoDS_Shape stolen;
      OrientResult orient;
      bool emit_it;
      bool D_det, X_det;
    };

    // (a) locked: outward interfaces M↔X and their current boundaries
    // (TopoDS_Shape copies are handle copies, the boundary itself is
    // never modified in place, only replaced)
    std::vector<Target> targets;
#pragma omp critical(iface_extract)
    {
      auto it = interfaces_of_volume.find(M.id);
      if (it != interfaces_of_volume.end()) {
        for (int idx : it->second) {
          const OpticalInterface &I = assembly.interfaces[idx];
          int x_id = (I.volumeA == (int)M.id) ? I.volumeB : I.volumeA;
          if (x_id == (int)D.id)
            continue; // skip the M↔D interface itself
          auto xit = id_to_index.find((uint64_t)x_id);
          if (xit == id_to_index.end())
            continue;
          const VolumeInstance &X = volumes[xit->second];
          // only outward-facing interfaces: X must not be a child of M
          if (X.mother_id == M.id)
            continue;
          targets.push_back({idx, &X, I.boundary});
        }
      }
    }

    // (b) lock-free: the part of each M↔X under D's flush footprint.
    // Always against the ORIGINAL (not-yet-cut) boundary, so every
    // daughter stealing from the same M↔X computes its own patch
    // against the same consistent boundary.
    std::vector<Steal> steals;
    for (const Target &t : targets) {
      const VolumeInstance &X = *t.X;
      TopoDS_Shape stolen =
          FindSharedFaces(flush, t.boundary, fuzzy_mm, kAreaFloor);
      if (!HasRealSurface(stolen, kAreaFloor))
        continue;
      // Same material: hidden, and only if a daughter of D or X could
      // later steal from it.
      if (D.material == X.material) {
        steals.push_back({t.idx, &X, stolen, hidden(stolen, D, X),
                          has_daughters(D) || has_daughters(X), false,
                          false});
        continue;
      }
      bool D_det = is_det(D);
      bool X_det = is_det(X);
      steals.push_back({t.idx, &X, stolen,
                        OrientInterfaceClassifier(stolen, D, X, D_det, X_det),
                        true, D_det, X_det});
    }
    if (steals.empty())
      return;

    // (c) locked: accumulate the stolen region for M↔X (applied in one
    // combined SubtractPatches call after this mother_id's daughters
    // loop, see below) and emit D↔X (sibling-style orientation)
#pragma omp critical(iface_extract)
    for (const Steal &s : steals) {
      pending_steals[s.idx].push_back(s.stolen);
      if (s.emit_it)
        emit(D, *s.X, s.orient, s.D_det, s.X_det);
    }
  };

  // --------------------------------------------------------
  // process mother groups TOP-DOWN (BFS from the root group,
  // mother_id == kNoMother). Required so a flush daughter can
  // steal from interfaces created one level up.
  // --------------------------------------------------------

  // depth of each mother_id in the BFS tree, kNoMother (the root) at 0.
  // A plain FIFO-queue BFS enqueues every depth-D node before any
  // depth-(D+1) node, so `ordered_mothers` comes out with depths in
  // non-decreasing, contiguous blocks -- exploited below to run whole
  // depth levels in parallel while still processing shallower levels
  // (whose emitted interfaces deeper groups may need to steal from)
  // strictly before deeper ones.
  // sibling contacts of the same material, cut out but not emitted
  long n_same_material_contacts = 0;

  std::vector<uint64_t> ordered_mothers;
  std::unordered_map<uint64_t, int> depth_of;
  {
    std::vector<uint64_t> q;
    if (children_of.count(VolumeInstance::kNoMother)) {
      q.push_back(VolumeInstance::kNoMother);
      depth_of[VolumeInstance::kNoMother] = 0;
    }

    for (size_t h = 0; h < q.size(); ++h) {
      uint64_t m = q[h];
      ordered_mothers.push_back(m);
      int d = depth_of[m];
      auto cit = children_of.find(m);
      if (cit == children_of.end())
        continue;
      for (size_t di : cit->second) {
        uint64_t cid = volumes[di].id;
        if (children_of.count(cid) && !depth_of.count(cid)) {
          depth_of[cid] = d + 1;
          q.push_back(cid);
        }
      }
    }
    // defensive: append any group not reached from the root (tree should
    // reach all; this only guards against a detached hierarchy). True
    // depth is unknowable here, so bucket them all one level past
    // everything real -- keeps the "non-decreasing depth" invariant the
    // level-parallel loop below relies on, at the cost of running this
    // (should-never-happen) leftover as its own final level.
    int stray_depth = ordered_mothers.empty() ? 0 : depth_of[ordered_mothers.back()] + 1;
    for (const auto &g : children_of) {
      if (!depth_of.count(g.first)) {
        depth_of[g.first] = stray_depth;
        ordered_mothers.push_back(g.first);
      }
    }
  }

  // --------------------------------------------------------
  // The mother-group loop is now parallelized ACROSS groups, one whole
  // group per thread, instead of only within each group's own sibling/
  // daughter loops. Confirmed via live profiling that with thousands of
  // fiber-layer groups having exactly one daughter each, the per-group
  // inner `#pragma omp parallel for` regions never had enough work to
  // engage more than ~1-1.5 cores in practice (measured 101-149% CPU
  // on a 10-core machine on the full fiber run) -- the real available
  // parallelism is ACROSS all those small independent groups, not
  // within any single one of them.
  //
  // Groups are only safe to run concurrently with groups at the SAME
  // BFS depth: a group's daughters-loop can steal from (read) its own
  // mother's already-emitted interfaces, which are only guaranteed to
  // exist once every shallower-depth group has fully finished. Depths
  // are non-decreasing and contiguous in `ordered_mothers` (see the BFS
  // construction above), so slicing it into depth-runs and putting an
  // implicit OpenMP barrier (the end of each `parallel for` region)
  // between them preserves that ordering exactly.
  //
  // Within a level, two groups U and V still conflict if an interface
  // U↔V (visible or hidden) exists: both groups' flush daughters steal
  // from it. Run concurrently, each would subtract its own stolen
  // patches from the same original boundary and the later write would
  // discard the earlier one, and neither side would see the other's
  // stolen interfaces, so the overlap of the two footprints would end
  // up twice (D↔V and E↔U) instead of once as D↔E. Each level is
  // therefore split into conflict-free batches by a greedy colouring
  // of the graph "interface U↔V exists"; batches run one after the
  // other, the groups of one batch concurrently. This reproduces the
  // sequential result exactly: a group reads and modifies only the
  // interfaces of its own mother volume, and any interface of a
  // same-level group created during the level (D↔V, stolen from U↔V)
  // requires U↔V to exist at the start of the level, i.e. an edge.
  // Same-material contacts without daughters create no interface and
  // hence no edge, so chains of fiber pieces stay fully parallel.
  // --------------------------------------------------------

  for (size_t level_begin = 0; level_begin < ordered_mothers.size();) {
    size_t level_end = level_begin;
    int level_depth = depth_of[ordered_mothers[level_begin]];
    while (level_end < ordered_mothers.size() &&
          depth_of[ordered_mothers[level_end]] == level_depth)
      ++level_end;

    // greedy colouring in level order (deterministic)
    const size_t n_level = level_end - level_begin;
    std::unordered_map<uint64_t, size_t> pos_in_level;
    for (size_t g = 0; g < n_level; ++g)
      pos_in_level[ordered_mothers[level_begin + g]] = g;
    std::vector<int> colour(n_level, -1);
    int n_colours = 0;
    for (size_t g = 0; g < n_level; ++g) {
      const uint64_t U = ordered_mothers[level_begin + g];
      std::vector<char> taken(n_colours + 1, 0);
      auto iit = interfaces_of_volume.find(U);
      if (iit != interfaces_of_volume.end()) {
        for (int idx : iit->second) {
          const OpticalInterface &f = assembly.interfaces[idx];
          int other = (f.volumeA == (int)U) ? f.volumeB : f.volumeA;
          auto pit = pos_in_level.find((uint64_t)other);
          if (pit != pos_in_level.end() && colour[pit->second] >= 0)
            taken[colour[pit->second]] = 1;
        }
      }
      int c = 0;
      while (taken[c])
        ++c;
      colour[g] = c;
      n_colours = std::max(n_colours, c + 1);
    }
    if (n_colours > 1)
      std::cout << "  depth " << level_depth << ": " << n_level
                << " mother groups in " << n_colours
                << " batches (shared interfaces between groups)\n";

    for (int c = 0; c < n_colours; ++c) {
    std::vector<uint64_t> batch;
    for (size_t g = 0; g < n_level; ++g)
      if (colour[g] == c)
        batch.push_back(ordered_mothers[level_begin + g]);

#pragma omp parallel for schedule(dynamic) if (batch.size() > 1)
  for (size_t group_pos = 0; group_pos < batch.size(); ++group_pos) {
    uint64_t mother_id = batch[group_pos];
    const std::vector<size_t> &daughters = children_of.find(mother_id)->second;

    // Each concurrently-running group needs its own accumulator --
    // see the note on steal_for's pending_steals parameter above.
    std::unordered_map<int, std::vector<TopoDS_Shape>> pending_steals;

    // ====================================================
    // (1) sibling ↔ sibling: shared coincident faces
    //
    // Candidate pairs: every pair of daughters whose cached boxes
    // (enlarged by fuzzy_mm, so touching pairs survive) overlap. The
    // plain all-pairs box test is cheap -- ~48 M tests for the 9808
    // daughters of L-200's LAr, well under a second; what once made
    // this loop take hours was rebuilding boxes and faces per pair,
    // which VolCache removed. A spatial grid sized by the median
    // daughter is no alternative: a group of many thin daughters plus
    // a few huge ones (L-200: fibers and the two WLSR tubes) needs
    // ~7e8 cell entries.
    //
    // Flattened into a single pair list so it can be handed to a plain
    // #pragma omp parallel for -- each pair's FindSharedFacesCached/
    // boolean work is independent; dynamic scheduling because pairs
    // without real contact are ~free and pairs with one run Booleans.
    // Only the shared-state mutations (shared_per_daughter,
    // assembly.interfaces / interfaces_of_volume via emit(), and the
    // console log) are protected by a critical section; the geometry
    // work itself runs lock-free.
    // ====================================================

    std::vector<std::pair<size_t, size_t>> sibling_pairs;
    for (size_t a = 0; a < daughters.size(); ++a)
      for (size_t b = a + 1; b < daughters.size(); ++b)
        if (!cache[daughters[a]].box.IsOut(cache[daughters[b]].box))
          sibling_pairs.emplace_back(a, b);

#pragma omp parallel for schedule(dynamic)
    for (size_t p = 0; p < sibling_pairs.size(); ++p) {
      size_t a = sibling_pairs[p].first;
      size_t b = sibling_pairs[p].second;
      const VolumeInstance &A = volumes[daughters[a]];
      const VolumeInstance &B = volumes[daughters[b]];

      // Same-material siblings produce no OPTICAL interface, but
      // their contact patch still exists physically and must
      // still be subtracted from each daughter's mother boundary.
      // Skipping the geometry check here (as before) silently
      // starves shared_per_daughter, letting the FULL un-subtracted
      // daughter surface leak into the mother interface instead —
      // this is what inflated DynodeSupportStructure/Dynodes/etc.
      bool same_material = (A.material == B.material);

      TopoDS_Shape shared = FindSharedFacesCached(
          cache[daughters[a]].faces, cache[daughters[a]].faceBox,
          cache[daughters[b]].faces, cache[daughters[b]].faceBox, fuzzy_mm,
          kAreaFloor);

      if (!HasRealSurface(shared, kAreaFloor))
        continue;

      // always record the contact patch so it gets subtracted
      // from both daughters' mother boundaries, regardless of
      // whether an optical interface is emitted for it
#pragma omp critical(iface_extract)
      {
        shared_per_daughter[A.id].push_back(shared);
        shared_per_daughter[B.id].push_back(shared);
      }

      if (same_material) {
#pragma omp atomic
        ++n_same_material_contacts;
        // no optical interface between identical media; hidden one only
        // as a steal source for flush daughters of A or B
        if (has_daughters(A) || has_daughters(B)) {
#pragma omp critical(iface_extract)
          emit(A, B, hidden(shared, A, B), false, false);
        }
        continue;
      }

      bool A_det = is_det(A);
      bool B_det = is_det(B);

      OrientResult orient =
          OrientInterfaceClassifier(shared, A, B, A_det, B_det);

#pragma omp critical(iface_extract)
      emit(A, B, orient, A_det, B_det);
    }

    // ====================================================
    // (2) mother ↔ daughter: containment
    //     (top-level volumes under the excluded World have
    //      mother_id == kNoMother and get no mother interface)
    // ====================================================

    if (mother_id == VolumeInstance::kNoMother)
      continue;

    auto mit = id_to_index.find(mother_id);
    if (mit == id_to_index.end())
      continue;
    const VolumeInstance &mother = volumes[mit->second];

    // tight (not tolerance-padded) box of the mother, for the
    // containment check of each daughter below
    Bnd_Box motherTightBox;
    BRepBndLib::AddOptimal(mother.shape, motherTightBox, Standard_False,
                           Standard_False);

    // Each daughter's flush/boolean/subtract work is independent and
    // often the most expensive part of this loop; parallelized the
    // same way as the sibling pairs above. steal_for() locks only its
    // access to the shared containers, see there.
#pragma omp parallel for schedule(dynamic)
    for (size_t dpos = 0; dpos < daughters.size(); ++dpos) {
      size_t di = daughters[dpos];
      const VolumeInstance &daughter = volumes[di];

      if (cache[mit->second].box.IsOut(cache[di].box))
        continue;

      // A daughter of the same material as its mother has no optical
      // boundary against it, so its containment interface below is only
      // a hidden one, and only built if the daughter has daughters that
      // could steal from it. Where it lies flush on the mother's wall it
      // still takes over the mother's outward interfaces (steal_for):
      // there the daughter, not the mother, borders whatever lies beyond
      // the wall. Concrete case: a PMT's PhotocathodeRegionVacuum inside
      // the PMTvacuum, whose cap lies on the glass (OMSim attaches a
      // G4LogicalBorderSurface to exactly that pair).
      const bool same_material = (mother.material == daughter.material);

      // faces of the daughter that lie flush against the mother's
      // OUTER wall (the daughter touches M's boundary from inside).
      // There M has zero thickness: the surface there is really
      // daughter↔(whatever borders M), not mother↔daughter.
      TopoDS_Shape flush = FindSharedFacesCached(
          cache[mit->second].faces, cache[mit->second].faceBox, cache[di].faces,
          cache[di].faceBox, fuzzy_mm, kAreaFloor);
      bool has_flush = HasRealSurface(flush, kAreaFloor);

      // re-attribute M's outward surface under the flush
      // footprint to the daughter. Done BEFORE emitting M↔D so the
      // freshly-created M↔D is not itself a steal target.
      if (has_flush)
        steal_for(daughter, mother, flush, pending_steals); // locks itself

      if (same_material && !has_daughters(daughter))
        continue;

      // The containment interface starts from the daughter's whole
      // surface. Geant4 requires every daughter to lie inside its mother,
      // so Common(mother, daughter) would only return the daughter again,
      // at the cost of a solid Boolean that can fail on tessellated
      // shapes. A daughter sticking out of its mother is a geometry error
      // (Geant4's own navigation is undefined there; run its overlap
      // check), which clipping would only hide, so it is reported, not
      // repaired. The box test catches gross cases only: a daughter can
      // stick out of its mother and still lie inside the mother's box.
      const TopoDS_Shape &result = daughter.shape;
      {
        Bnd_Box daughterTightBox;
        BRepBndLib::AddOptimal(daughter.shape, daughterTightBox,
                               Standard_False, Standard_False);
        double mx0, my0, mz0, mx1, my1, mz1, dx0, dy0, dz0, dx1, dy1, dz1;
        motherTightBox.Get(mx0, my0, mz0, mx1, my1, mz1);
        daughterTightBox.Get(dx0, dy0, dz0, dx1, dy1, dz1);
        const double t = fuzzy_mm;
        if (dx0 < mx0 - t || dy0 < my0 - t || dz0 < mz0 - t ||
            dx1 > mx1 + t || dy1 > my1 + t || dz1 > mz1 + t) {
#pragma omp critical(iface_extract)
          std::cout << "  [WARN] daughter " << daughter.name
                    << " extends beyond the bounding box of its mother "
                    << mother.name << " (check Geant4 overlaps)\n";
        }
      }

      if (!HasRealSurface(result, kAreaFloor))
        continue;

      // patches to cut out of M↔D (no double coverage):
      //   - regions shared with touching siblings
      //   - faces flush with the mother's outer wall, which
      //     carry no mother material and were re-attributed above
      //
      // shared_per_daughter is only ever written for THIS group's own
      // daughters (by phase (1) above, already complete by this point
      // in program order for this thread), so no other group can be
      // concurrently writing the SAME key -- but with groups now
      // running concurrently (see the level-parallel loop above),
      // another group's own phase (1) may still be live at this exact
      // moment, so the underlying unordered_map itself (shared across
      // all groups) still needs the same lock its writers use.
      std::vector<TopoDS_Shape> patches;
#pragma omp critical(iface_extract)
      {
        auto pit = shared_per_daughter.find(daughter.id);
        if (pit != shared_per_daughter.end())
          patches = pit->second;
      }
      if (has_flush)
        patches.push_back(flush);

      // iface_id here is only ever used for a printed warning label;
      // assembly.interfaces.size() would race against emit()'s
      // push_back under parallel execution, so use the daughter's own
      // (immutable, already-assigned) volume id instead.
      bool warned = false;
      TopoDS_Shape boundary = SubtractPatches(
          result, patches, fuzzy_mm, kAreaFloor, (int)daughter.id, warned);

      if (!HasRealSurface(boundary, kAreaFloor))
        continue; // whole surface shared away with siblings / flush

      if (same_material) {
#pragma omp critical(iface_extract)
        emit(daughter, mother, hidden(boundary, daughter, mother), false,
             false);
        continue;
      }

      bool mother_det = is_det(mother);
      if (mother_det) {
#pragma omp critical(iface_extract)
        std::cout << "  [WARN] mother volume " << mother.name
                  << " is an optical detector but forced to lv_outside\n";
      }

      OrientResult orient = OrientInterfaceForced(boundary, daughter, mother);

      // daughter passed as A so the detector channel resolves to it
#pragma omp critical(iface_extract)
      emit(daughter, mother, orient, is_det(daughter), mother_det);
    }

    // Apply this mother_id's accumulated steals (see pending_steals
    // above) in one combined SubtractPatches call per target interface,
    // instead of the sequential per-daughter cuts steal_for used to do.
    // Runs after the daughters loop above so every steal_for call this
    // iteration has already contributed before any interface is cut.
    //
    // The read and write of assembly.interfaces[idx] are each wrapped
    // separately (SubtractPatches itself runs lock-free in between):
    // some OTHER group of the batch may be mid-emit() (which can
    // reallocate the shared assembly.interfaces vector) at the same
    // moment. idx itself never collides across concurrent groups: an
    // interface is only stolen from by daughters of its two endpoints'
    // groups, and the colouring above never runs those together.
    for (auto &kv : pending_steals) {
      int idx = kv.first;
      TopoDS_Shape I_boundary;
#pragma omp critical(iface_extract)
      I_boundary = assembly.interfaces[idx].boundary;

      bool warned = false;
      TopoDS_Shape shrunk = SubtractPatches(I_boundary, kv.second, fuzzy_mm,
                                            kAreaFloor, idx, warned);

#pragma omp critical(iface_extract)
      {
        assembly.interfaces[idx].boundary = shrunk;
        if (!HasRealSurface(shrunk, kAreaFloor))
          std::cout << "  [INFO] interface " << idx
                    << " fully re-attributed to daughter(s) of mother_id="
                    << mother_id << "\n";
      }
    }
  }
    } // end batch loop

    level_begin = level_end;
  } // end level-parallel loop

  // --------------------------------------------------------
  // deterministic ordering: sibling pairs and daughters above are
  // now processed in parallel (schedule(dynamic)), so the ORDER
  // interfaces get emit()-ed in — and hence their ids, previously
  // assigned purely by emission order — is no longer reproducible
  // run-to-run. Sort by the (volumeA, volumeB) id pair (volume ids
  // themselves come from AssemblyBuilder's single-threaded,
  // deterministic traversal, so this key is always reproducible)
  // before any id gets assigned below.
  // --------------------------------------------------------

  // drop the hidden same-material interfaces (see has_daughters/hidden)
  long n_hidden = 0;
  {
    std::vector<OpticalInterface> visible;
    visible.reserve(assembly.interfaces.size());
    for (auto &iface : assembly.interfaces) {
      if (iface.materialA == iface.materialB) {
        ++n_hidden;
        continue;
      }
      visible.push_back(std::move(iface));
    }
    assembly.interfaces = std::move(visible);
  }

  std::sort(assembly.interfaces.begin(), assembly.interfaces.end(),
            [](const OpticalInterface &x, const OpticalInterface &y) {
              auto key = [](const OpticalInterface &i) {
                return std::minmax(i.volumeA, i.volumeB);
              };
              return key(x) < key(y);
            });

  // --------------------------------------------------------
  // compaction: a mother↔X interface whose region was FULLY
  // re-attributed to a flush daughter is left with an empty
  // boundary. Drop such interfaces and renumber ids 0..N-1 in
  // the now-deterministic order above (SurfaceMesher/
  // WriteInterfacesJSON key the STL filename off iface.id).
  // --------------------------------------------------------

  {
    std::vector<OpticalInterface> kept;
    kept.reserve(assembly.interfaces.size());
    for (auto &iface : assembly.interfaces) {
      if (!HasRealSurface(iface.boundary, kAreaFloor)) {
        std::cout << "  [INFO] dropping interface " << iface.id << " ("
                  << iface.pv_inside << " -> " << iface.pv_outside
                  << "): fully re-attributed to a flush daughter\n";
        continue;
      }
      iface.id = (int)kept.size();
      kept.push_back(std::move(iface));
    }
    assembly.interfaces = std::move(kept);
  }

  std::cout << "\nTotal interfaces found: " << assembly.interfaces.size()
            << " (" << n_same_material_contacts
            << " contacts between siblings of the same material cut out, "
            << n_hidden << " hidden same-material interfaces dropped)"
            << std::endl;
  PrintBooleanAlerts();
}

// ============================================================
// WriteInterfacesJSON
// called after SurfaceMesher has populated n_triangles/area_mm2
// ============================================================

void InterfaceExtractor::WriteInterfacesJSON(const DetectorAssembly &assembly,
                                             const std::string &outDir) {
  json arr = json::array();

  for (const auto &iface : assembly.interfaces) {

    json det_id = nullptr;
    if (iface.is_detector)
      det_id = iface.detector_channel;

    json entry;
    entry["id"] = iface.id;
    entry["stl"] =
        "cad/interfaces/interface_" + std::to_string(iface.id) + ".stl";
    entry["pv_inside"] = iface.pv_inside;
    entry["pv_outside"] = iface.pv_outside;
    entry["lv_inside"] = iface.lv_inside;
    entry["lv_outside"] = iface.lv_outside;
    entry["material_inside"] = iface.mat_inside;
    entry["material_outside"] = iface.mat_outside;
    entry["surface"] = iface.is_detector ? "detector" : "default";
    entry["detector_id"] = det_id;
    entry["n_triangles"] = iface.n_triangles;
    entry["area_mm2"] = iface.area_mm2;
    entry["mesh_area_mm2"] = iface.mesh_area_mm2;
    entry["n_open_edges"] = iface.n_open_edges;
    entry["n_nonmanifold_edges"] = iface.n_nonmanifold_edges;
    entry["n_degenerate_tris"] = iface.n_degenerate_tris;
    entry["mesh_empty"] = iface.mesh_empty;
    // the mesh in the frame of pv_inside (its placement followed by
    // the shift onto the centre of its solid's bounding box), shared
    // between interfaces with identical surfaces, and world <- frame
    // as 3x4 (rows, mm): p_world = R * p_frame + t
    entry["mesh"] = iface.mesh.empty() ? json(nullptr) : json(iface.mesh);
    json transform = json::array();
    for (int r = 1; r <= 3; ++r) {
      json row = json::array();
      for (int c = 1; c <= 4; ++c)
        row.push_back(iface.world_from_frame.Value(r, c));
      transform.push_back(row);
    }
    entry["transform"] = transform;

    arr.push_back(entry);
  }

  std::string path = outDir + "/metadata/interfaces.json";
  std::ofstream f(path);

  if (!f) {
    std::cerr << "ERROR: could not write " << path << std::endl;
    return;
  }

  f << std::setw(2) << arr << std::endl;
  std::cout << "Wrote " << path << std::endl;
}
