#include "SurfaceMesher.hh"

#include "DetectorAssembly.hh"
#include "InterfaceExtractor.hh"
#include "OpticalInterface.hh"

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>

#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>

#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_Surface.hxx>

#include <Poly_Triangulation.hxx>

#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>

#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>

#include <TopLoc_Location.hxx>

#include <TopAbs_ShapeEnum.hxx>

#include <gp_Mat.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <filesystem>
#include <stdexcept>
#include <fstream>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;

// ============================================================
// Meshing in local frames with shared meshes
//
// Every interface is meshed in the frame of its pv_inside volume
// (VolumeInstance::world_from_frame: the placement of the solid followed by
// the shift onto the centre of its bounding box). In that frame the
// coordinates stay small, and identical surfaces of different placements of
// the same logical volume coincide, so they can share one mesh.
//
// Placements of one logical volume are not always identical: neighbours
// cut different contact patches out of them. Interfaces therefore only
// share a mesh if
//   1. they have the same lv_inside and the same fingerprint in the local
//      frame (area, centroid and matrix of inertia of the surface), and
//   2. a strict comparison with the group's representative passes: face by
//      face the same area and centroid, the same boundary (vertices, edge
//      types and lengths) and the same orientation. The underlying surfaces
//      are not compared by type or parameters, so faces of any surface type
//      can be shared.
// Each interface is checked against the FIRST representative with a
// matching fingerprint only; if the strict check fails it is meshed on its
// own (one comparison per interface at most).
//
// Output per interface:
//   cad/meshes/mesh_<id>.stl      the (shared) mesh in the local frame
//   cad/interfaces/interface_<id>.stl
//                                 the same triangles in world coordinates,
//                                 for tools that read world meshes; written
//                                 from the shared triangulation, no second
//                                 meshing
// interfaces.json records the mesh, the frame volume and the transform,
// and a quality audit of the mesh (see AuditMesh).
// ============================================================

namespace {

// mesh accuracy, see the comment at the BRepMesh call. Both deflections can
// be overridden with environment variables, e.g. for tests of the accuracy the
// tracing needs:
//   OCC_MESHER_LINEAR_DEFLECTION   linear deflection in mm
//   OCC_MESHER_ANGULAR_DEFLECTION  angular deflection in rad
constexpr double kDefaultLinearDeflection  = 1e-3;  // mm
constexpr double kDefaultAngularDeflection = 0.01;  // rad

// positive value of the environment variable `name`, or `fallback` if unset
double EnvDeflection(const char* name, double fallback)
{
  const char* env = std::getenv(name);
  if (env == nullptr || *env == '\0') return fallback;
  char* end = nullptr;
  double v = std::strtod(env, &end);
  if (end == env || *end != '\0' || !(v > 0.0))
    throw std::runtime_error(std::string("invalid ") + name + ": " + env);
  return v;
}

// tolerances of the comparison in the local frame
constexpr double kLenTol = 1e-5;  // mm: positions, lengths, radii
constexpr double kRelTol = 1e-7;  // relative: areas, inertia

// set to true to also dump a .brep per interface (debug only)
constexpr bool kWriteBrep = false;

struct Fingerprint {
    bool   valid = false;
    double area  = 0.0;
    gp_Pnt centroid;
    gp_Mat inertia;
};

Fingerprint MakeFingerprint(const TopoDS_Shape& s)
{
    Fingerprint fp;
    GProp_GProps props;
    BRepGProp::SurfaceProperties(s, props);
    fp.area     = props.Mass();
    fp.centroid = props.CentreOfMass();
    fp.inertia  = props.MatrixOfInertia();
    fp.valid    = fp.area > 0.0;
    return fp;
}

bool CloseRel(double a, double b, double scale)
{
    return std::abs(a - b) <= kRelTol * scale;
}

bool SameFingerprint(const Fingerprint& a, const Fingerprint& b)
{
    if (!a.valid || !b.valid) return false;
    if (!CloseRel(a.area, b.area, std::max(a.area, b.area))) return false;
    if (a.centroid.Distance(b.centroid) > kLenTol) return false;
    double scale = 0.0;
    for (int r = 1; r <= 3; ++r)
        for (int c = 1; c <= 3; ++c)
            scale = std::max(scale, std::abs(a.inertia(r, c)));
    for (int r = 1; r <= 3; ++r)
        for (int c = 1; c <= 3; ++c)
            if (!CloseRel(a.inertia(r, c), b.inertia(r, c), scale)) return false;
    return true;
}

// ------------------------------------------------------------
// strict comparison of two interfaces in the local frame
// ------------------------------------------------------------

// Boundary of a face: its vertices and its edges (type and length, sorted).
// Degenerated edges (e.g. at a cone apex) are skipped.
struct Boundary {
    std::vector<gp_Pnt> vertices;
    std::vector<std::pair<int, double>> edges;
};

Boundary FaceBoundary(const TopoDS_Face& f)
{
    Boundary bd;
    TopTools_IndexedMapOfShape verts;
    TopExp::MapShapes(f, TopAbs_VERTEX, verts);
    for (int i = 1; i <= verts.Extent(); ++i)
        bd.vertices.push_back(BRep_Tool::Pnt(TopoDS::Vertex(verts(i))));
    TopTools_IndexedMapOfShape edges;
    TopExp::MapShapes(f, TopAbs_EDGE, edges);
    for (int i = 1; i <= edges.Extent(); ++i) {
        TopoDS_Edge e = TopoDS::Edge(edges(i));
        if (BRep_Tool::Degenerated(e)) continue;
        BRepAdaptor_Curve c(e);
        bd.edges.emplace_back((int)c.GetType(), GCPnts_AbscissaPoint::Length(c));
    }
    std::sort(bd.edges.begin(), bd.edges.end());
    return bd;
}

bool SameBoundary(const Boundary& a, const Boundary& b)
{
    if (a.vertices.size() != b.vertices.size() || a.edges.size() != b.edges.size())
        return false;
    // Every vertex of b needs its own vertex of a within kLenTol. Matching by
    // distance, not by comparing sorted rounded coordinates: two vertices that
    // agree to 1e-13 mm can still fall on different sides of a rounding step
    // and then swap places in the sorted order. A face has few vertices, and
    // vertices of one face lie much farther apart than kLenTol, so the first
    // match is the only one.
    std::vector<bool> used(a.vertices.size(), false);
    for (const gp_Pnt& p : b.vertices) {
        size_t k = 0;
        while (k < a.vertices.size() &&
               (used[k] || a.vertices[k].Distance(p) > kLenTol)) ++k;
        if (k == a.vertices.size()) return false;
        used[k] = true;
    }
    // edges are sorted by type and length: for one-dimensional values the
    // sorted pairing is the best one, so no matching is needed here
    for (size_t i = 0; i < a.edges.size(); ++i)
        if (a.edges[i].first != b.edges[i].first ||
            std::abs(a.edges[i].second - b.edges[i].second) > kLenTol) return false;
    return true;
}

// Oriented normal of face f at the surface parameters (u, v)
bool OrientedNormal(const TopoDS_Face& f, const Handle(Geom_Surface)& s,
                    double u, double v, gp_Dir& n)
{
    GeomLProp_SLProps props(s, u, v, 1, 1e-9);
    if (!props.IsNormalDefined()) return false;
    n = props.Normal();
    if (f.Orientation() == TopAbs_REVERSED) n.Reverse();
    return true;
}

// Same orientation: the normal of fb in the middle of its parameter range
// against the normal of fa at the projection of that point.
bool SameOrientation(const TopoDS_Face& fa, const TopoDS_Face& fb)
{
    Handle(Geom_Surface) sa = BRep_Tool::Surface(fa);
    Handle(Geom_Surface) sb = BRep_Tool::Surface(fb);
    double u0, u1, v0, v1;
    BRepTools::UVBounds(fb, u0, u1, v0, v1);
    double ub = 0.5 * (u0 + u1), vb = 0.5 * (v0 + v1);
    gp_Pnt pb = sb->Value(ub, vb);
    gp_Dir nb, na;
    if (!OrientedNormal(fb, sb, ub, vb, nb)) return false;
    GeomAPI_ProjectPointOnSurf proj(pb, sa);
    if (!proj.NbPoints() || proj.LowerDistance() > kLenTol) return false;
    double ua, va;
    proj.LowerDistanceParameters(ua, va);
    if (!OrientedNormal(fa, sa, ua, va, na)) return false;
    return na.Dot(nb) > 0.0;
}

struct FaceInfo {
    TopoDS_Face face;
    double      area;
    gp_Pnt      centroid;
};

std::vector<FaceInfo> Faces(const TopoDS_Shape& s)
{
    std::vector<FaceInfo> out;
    for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) {
        TopoDS_Face f = TopoDS::Face(e.Current());
        GProp_GProps props;
        BRepGProp::SurfaceProperties(f, props);
        out.push_back({f, props.Mass(), props.CentreOfMass()});
    }
    return out;
}

// Strict comparison: every face of b has a face of a with the same area,
// centroid, boundary and orientation. The underlying surfaces are not
// compared by their parameters: the boundary pins the surface along the
// edges, area and centroid integrate over the interior, and the projection
// in SameOrientation checks one interior point. On failure `why` says which
// test failed first.
bool SameInterface(const TopoDS_Shape& a, const TopoDS_Shape& b, std::string& why)
{
    std::vector<FaceInfo> fa = Faces(a), fb = Faces(b);
    if (fa.size() != fb.size()) { why = "face count"; return false; }
    std::vector<bool> used(fa.size(), false);
    for (const auto& f : fb) {
        size_t match = fa.size();
        for (size_t k = 0; k < fa.size(); ++k)
            if (!used[k] && CloseRel(fa[k].area, f.area, std::max(fa[k].area, f.area)) &&
                fa[k].centroid.Distance(f.centroid) <= kLenTol) { match = k; break; }
        if (match == fa.size()) { why = "no face with the same area and centroid"; return false; }
        used[match] = true;
        const TopoDS_Face& g = fa[match].face;
        if (!SameBoundary(FaceBoundary(g), FaceBoundary(f.face))) { why = "boundary"; return false; }
        if (!SameOrientation(g, f.face)) { why = "orientation"; return false; }
    }
    return true;
}

// ------------------------------------------------------------
// binary STL of the triangulation of `meshed`, mapped by `trsf`.
// Triangles of REVERSED faces are flipped, as StlAPI_Writer does.
// Returns the number of triangles written.
// ------------------------------------------------------------

size_t WriteSTL(const TopoDS_Shape& meshed, const gp_Trsf& trsf, const std::string& path)
{
    std::vector<float> data;  // 12 floats per triangle: normal + 3 vertices
    for (TopExp_Explorer e(meshed, TopAbs_FACE); e.More(); e.Next()) {
        TopoDS_Face face = TopoDS::Face(e.Current());
        TopLoc_Location loc;
        Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(face, loc);
        if (tri.IsNull()) continue;
        gp_Trsf t = trsf.Multiplied(loc.Transformation());
        bool reversed = face.Orientation() == TopAbs_REVERSED;
        for (int i = 1; i <= tri->NbTriangles(); ++i) {
            int n1, n2, n3;
            tri->Triangle(i).Get(n1, n2, n3);
            if (reversed) std::swap(n2, n3);
            gp_Pnt p1 = tri->Node(n1).Transformed(t);
            gp_Pnt p2 = tri->Node(n2).Transformed(t);
            gp_Pnt p3 = tri->Node(n3).Transformed(t);
            gp_Vec nrm = gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3));
            double len = nrm.Magnitude();
            if (len > 0) nrm /= len;
            for (double x : {nrm.X(), nrm.Y(), nrm.Z(), p1.X(), p1.Y(), p1.Z(),
                             p2.X(), p2.Y(), p2.Z(), p3.X(), p3.Y(), p3.Z()})
                data.push_back((float)x);
        }
    }
    std::ofstream out(path, std::ios::binary);
    char header[80] = {0};
    out.write(header, 80);
    uint32_t n = (uint32_t)(data.size() / 12);
    out.write(reinterpret_cast<const char*>(&n), 4);
    const uint16_t attr = 0;
    for (uint32_t i = 0; i < n; ++i) {
        out.write(reinterpret_cast<const char*>(&data[12 * i]), 12 * sizeof(float));
        out.write(reinterpret_cast<const char*>(&attr), 2);
    }
    return n;
}

// ------------------------------------------------------------
// mesh-quality audit
//
// The faces of a boundary carry independent triangulations (own node
// indices), so an edge shared by two faces can only be matched by
// position: edges are keyed by their two end points, quantized to
// kEdgeQuantum and ordered canonically. BRepMesh discretizes an edge
// once and copies its points into both faces, so the two sides give
// bit-identical keys. Count 1: rim of the surface (open edge; normal
// for every interface that is not a closed surface, hence informational
// only), > 2: non-manifold edge (overlapping or duplicated triangles).
//
// Degenerate triangles (~zero area) are counted but do not make a mesh
// broken: a ray never hits them. BRepMesh produces them at surface
// singularities, e.g. at the poles of a sphere, where two corners
// coincide; their two remaining edges then coincide as well and are
// left out of the edge count, which would otherwise report them as
// non-manifold.
// ------------------------------------------------------------

constexpr double kEdgeQuantum = 1e-4;           // mm
constexpr double kDegenerateAreaFloor = 1e-12;  // mm^2

struct EdgeKey {
    long long ax, ay, az, bx, by, bz;
    bool operator==(const EdgeKey& o) const {
        return ax == o.ax && ay == o.ay && az == o.az &&
               bx == o.bx && by == o.by && bz == o.bz;
    }
};

struct EdgeKeyHash {
    size_t operator()(const EdgeKey& k) const {
        size_t h = 1469598103934665603ULL;  // FNV-1a
        for (long long v : {k.ax, k.ay, k.az, k.bx, k.by, k.bz}) {
            h ^= static_cast<size_t>(v);
            h *= 1099511628211ULL;
        }
        return h;
    }
};

EdgeKey MakeEdgeKey(const gp_Pnt& p, const gp_Pnt& q)
{
    auto quantize = [](double v) { return std::llround(v / kEdgeQuantum); };
    long long ax = quantize(p.X()), ay = quantize(p.Y()), az = quantize(p.Z());
    long long bx = quantize(q.X()), by = quantize(q.Y()), bz = quantize(q.Z());
    if (std::tie(ax, ay, az) > std::tie(bx, by, bz)) {
        std::swap(ax, bx);
        std::swap(ay, by);
        std::swap(az, bz);
    }
    return {ax, ay, az, bx, by, bz};
}

struct MeshAudit {
    double area        = 0.0;
    int    open        = 0;
    int    nonmanifold = 0;
    int    degenerate  = 0;
    bool   empty       = true;

    bool Broken() const { return empty || nonmanifold > 0; }
};

// audit of the triangulation of `meshed`; all values are independent of
// the frame, so the audit of a shared mesh holds for every interface using it
MeshAudit AuditMesh(const TopoDS_Shape& meshed)
{
    MeshAudit a;
    std::unordered_map<EdgeKey, int, EdgeKeyHash> edge_count;
    for (TopExp_Explorer e(meshed, TopAbs_FACE); e.More(); e.Next()) {
        TopoDS_Face face = TopoDS::Face(e.Current());
        TopLoc_Location loc;
        Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(face, loc);
        if (tri.IsNull()) continue;
        const gp_Trsf& t = loc.Transformation();
        for (int i = 1; i <= tri->NbTriangles(); ++i) {
            int n1, n2, n3;
            tri->Triangle(i).Get(n1, n2, n3);
            gp_Pnt p1 = tri->Node(n1).Transformed(t);
            gp_Pnt p2 = tri->Node(n2).Transformed(t);
            gp_Pnt p3 = tri->Node(n3).Transformed(t);
            double area = 0.5 * gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3)).Magnitude();
            a.area += area;
            if (area < kDegenerateAreaFloor) ++a.degenerate;
            a.empty = false;
            EdgeKey k[3] = {MakeEdgeKey(p1, p2), MakeEdgeKey(p2, p3),
                            MakeEdgeKey(p3, p1)};
            bool collapsed = false;  // two corners in one quantum cell
            for (const EdgeKey& e : k)
                if (e.ax == e.bx && e.ay == e.by && e.az == e.bz) collapsed = true;
            if (collapsed) continue;
            for (const EdgeKey& e : k) ++edge_count[e];
        }
    }
    for (const auto& kv : edge_count) {
        if (kv.second == 1) ++a.open;
        else if (kv.second > 2) ++a.nonmanifold;
    }
    return a;
}

// seconds since `t0`, for the phase timing
double SecondsSince(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

// ============================================================
// mesh all optical interfaces
// ============================================================

void SurfaceMesher::MeshInterfaces(

    DetectorAssembly &assembly) {

  std::cout << "\nMeshing optical interfaces...\n" << std::endl;

  fs::create_directories("cad/interfaces");
  fs::create_directories("cad/meshes");
  fs::create_directories("metadata");

  auto& interfaces = assembly.interfaces;
  const int n = static_cast<int>(interfaces.size());

  std::unordered_map<uint64_t, size_t> volume_index;
  for (size_t i = 0; i < assembly.volumes.size(); ++i)
    volume_index[assembly.volumes[i].id] = i;

  // --------------------------------------------------------
  // 1. local frame and fingerprint of every interface (parallel; each
  //    iteration only reads its own boundary and writes its own slots)
  // --------------------------------------------------------

  auto t_phase = std::chrono::steady_clock::now();

  std::vector<TopoDS_Shape> local(n);
  std::vector<Fingerprint>  fingerprint(n);
  // char, not bool: std::vector<bool> packs bits, so parallel writes to
  // neighbouring entries would race
  std::vector<char>         meshable(n, 0);

#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < n; ++i) {
    auto& iface = interfaces[i];
    TopAbs_ShapeEnum shape_type = iface.boundary.ShapeType();
    if (shape_type == TopAbs_SOLID || shape_type == TopAbs_COMPSOLID) {
#pragma omp critical(mesher_cout)
      std::cout << "Skipping volumetric intersection:\n"
                << "  interface " << iface.id << std::endl;
      continue;
    }
    auto it = volume_index.find((uint64_t)iface.volume_inside);
    if (it != volume_index.end())
      iface.world_from_frame = assembly.volumes[it->second].world_from_frame;
    local[i] = BRepBuilderAPI_Transform(
        iface.boundary, iface.world_from_frame.Inverted(), Standard_True).Shape();
    fingerprint[i] = MakeFingerprint(local[i]);
    iface.area_mm2 = fingerprint[i].area;
    meshable[i] = 1;
  }

  std::cout << "  phase 1 (local frames, fingerprints): " << SecondsSince(t_phase)
            << " s" << std::endl;
  t_phase = std::chrono::steady_clock::now();

  // --------------------------------------------------------
  // 2. assign every interface its mesh owner: a representative with the
  //    same lv_inside and fingerprint that passes the strict comparison,
  //    or itself (serial; deterministic in interface order)
  // --------------------------------------------------------

  std::vector<int> owner(n, -1);
  std::map<std::string, std::vector<int>> representatives;  // per lv_inside
  int n_failed = 0;

  for (int i = 0; i < n; ++i) {
    if (!meshable[i]) continue;
    auto& reps = representatives[interfaces[i].lv_inside];
    int candidate = -1;
    for (int r : reps)
      if (SameFingerprint(fingerprint[r], fingerprint[i])) { candidate = r; break; }
    if (candidate < 0) {
      owner[i] = i;
      reps.push_back(i);
      continue;
    }
    std::string why;
    if (SameInterface(local[candidate], local[i], why)) {
      owner[i] = candidate;
    } else {
      owner[i] = i;   // meshed on its own, no further comparisons
      ++n_failed;
      std::cout << "  [INFO] interface " << interfaces[i].id << " ("
                << interfaces[i].pv_inside << " -> " << interfaces[i].pv_outside
                << ") matches the fingerprint of interface "
                << interfaces[candidate].id << " but not the strict check ("
                << why << "); meshed separately" << std::endl;
    }
  }

  std::vector<int> owners;
  for (int i = 0; i < n; ++i)
    if (owner[i] == i) owners.push_back(i);

  std::cout << "  phase 2 (mesh owners): " << SecondsSince(t_phase) << " s"
            << std::endl;
  t_phase = std::chrono::steady_clock::now();

  // largest first: the run time of phase 3 is set by its largest meshes,
  // which must not be handed out last to an otherwise idle team. Only the
  // order of the work changes, not its result.
  std::stable_sort(owners.begin(), owners.end(), [&](int a, int b) {
    return fingerprint[a].area > fingerprint[b].area;
  });

  // --------------------------------------------------------
  // 3. mesh the owners in their local frame (parallel)
  //
  // Standard_False for the parallel flag: the outer OpenMP loop
  // owns the cores. Leaving BRepMesh's own in-parallel flag on
  // would nest parallelism and oversubscribe.
  // --------------------------------------------------------

  std::vector<int> n_triangles(n, 0);
  std::vector<MeshAudit> audit(n);
  const double linearDeflection =
      EnvDeflection("OCC_MESHER_LINEAR_DEFLECTION", kDefaultLinearDeflection);
  const double angularDeflection =
      EnvDeflection("OCC_MESHER_ANGULAR_DEFLECTION", kDefaultAngularDeflection);
  std::cout << "Meshing with linear deflection " << linearDeflection << " mm, angular "
            << angularDeflection << " rad" << std::endl;

#pragma omp parallel for schedule(dynamic)
  for (int k = 0; k < (int)owners.size(); ++k) {
    int i = owners[k];
    BRepMesh_IncrementalMesh mesher(
        local[i],
        linearDeflection,    // linear deflection in mm (default 1 um)
        Standard_False,      // isRelative — absolute, see above
        angularDeflection,   // angular deflection in radians (default ~0.57 deg)
        Standard_False       // NOT in parallel — outer OpenMP loop owns the cores
    );
    mesher.Perform();
    std::string mesh_name = "cad/meshes/mesh_" + std::to_string(interfaces[i].id) + ".stl";
    n_triangles[i] = (int)WriteSTL(local[i], gp_Trsf(), mesh_name);
    audit[i] = AuditMesh(local[i]);
    if (audit[i].Broken()) {
#pragma omp critical(mesher_cout)
      std::cout << "  [WARN] mesh quality of " << mesh_name << " ("
                << interfaces[i].pv_inside << " -> " << interfaces[i].pv_outside
                << "): nonmanifold_edges=" << audit[i].nonmanifold
                << (audit[i].empty ? " (EMPTY MESH)" : "") << std::endl;
    }
    if (kWriteBrep)
      BRepTools::Write(local[i], ("cad/meshes/mesh_" + std::to_string(interfaces[i].id)
                                  + ".brep").c_str());
  }

  std::cout << "  phase 3 (meshing " << owners.size() << " meshes): "
            << SecondsSince(t_phase) << " s" << std::endl;
  t_phase = std::chrono::steady_clock::now();

  // --------------------------------------------------------
  // 4. per interface: reference to the shared mesh, and the same
  //    triangles in world coordinates (parallel; the owner's
  //    triangulation is only read)
  // --------------------------------------------------------

#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < n; ++i) {
    if (owner[i] < 0) continue;
    auto& iface = interfaces[i];
    int o = owner[i];
    iface.mesh = "cad/meshes/mesh_" + std::to_string(interfaces[o].id) + ".stl";
    iface.n_triangles = n_triangles[o];
    iface.mesh_area_mm2 = audit[o].area;
    iface.n_open_edges = audit[o].open;
    iface.n_nonmanifold_edges = audit[o].nonmanifold;
    iface.n_degenerate_tris = audit[o].degenerate;
    iface.mesh_empty = audit[o].empty;
    WriteSTL(local[o], iface.world_from_frame,
             "cad/interfaces/interface_" + std::to_string(iface.id) + ".stl");
  }

  std::cout << "  phase 4 (world STLs): " << SecondsSince(t_phase) << " s"
            << std::endl;

  int n_shared = 0, n_broken = 0;
  for (int i = 0; i < n; ++i) {
    if (owner[i] >= 0 && owner[i] != i) ++n_shared;
    if (owner[i] >= 0 && audit[owner[i]].Broken()) ++n_broken;
  }

  std::cout << "Finished interface meshing: " << n << " interfaces, "
            << owners.size() << " meshes (" << n_shared
            << " interfaces reuse a mesh, " << n_failed
            << " fingerprint matches failed the strict check).\n" << std::endl;
  if (n_broken > 0)
    std::cout << "[WARN] " << n_broken << " / " << n
              << " interfaces use a mesh with quality issues (empty mesh or "
                 "non-manifold edges), see n_nonmanifold_edges/mesh_empty "
                 "in interfaces.json\n" << std::endl;

  // --------------------------------------------------------
  // write interfaces.json now that all stats are populated
  // --------------------------------------------------------

  InterfaceExtractor extractor;
  extractor.WriteInterfacesJSON(assembly, ".");
}
