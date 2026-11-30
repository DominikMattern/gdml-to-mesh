#include "VolumeSTLExporter.hh"

#include "DetectorAssembly.hh"
#include "VolumeInstance.hh"

#include <BRepMesh_IncrementalMesh.hxx>
#include <StlAPI_Writer.hxx>
#include <TopoDS_Shape.hxx>

#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>

#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace fs = std::filesystem;

// ============================================================
// volumes exported if no names are given
// ============================================================

static const std::vector<std::string> kDefaultVolumes = {
    "lar_pv",
    "bege_pv",
    "pen_bege_pv",
    "icpc_pv",
    "pen_icpc_pv",
    "sipm_top_0",
    "sipm_bot_0",
};

// Volumes of these materials (fiber layers: often thousands of small
// placements) are written into one combined STL, fiber_bundle.stl,
// instead of one file each.
static bool IsFiberLayerMaterial(const std::string &mat) {
  return mat == "tpb_on_fibers" || mat == "pmma_cl2" || mat == "pmma" ||
         mat == "ps_fibers";
}

// ============================================================
// export
// ============================================================

void VolumeSTLExporter::Export(
    const DetectorAssembly& assembly,
    const std::string& outDir,
    const std::vector<std::string>& names
) {
    fs::create_directories(outDir);

    // build filter set
    const std::vector<std::string>& filter =
        names.empty() ? kDefaultVolumes : names;

    std::set<std::string> wanted(filter.begin(), filter.end());

    int exported = 0;

    // collects the fiber-layer volumes, written once at the end
    TopoDS_Compound fiber_bundle;
    BRep_Builder fiber_builder;
    fiber_builder.MakeCompound(fiber_bundle);
    bool has_fiber = false;

    for (const auto& vol : assembly.volumes) {

        if (wanted.find(vol.name) == wanted.end())
            continue;

        if (vol.shape.IsNull()) {
            std::cout
                << "VolumeSTLExporter: skipping null shape for "
                << vol.name
                << std::endl;
            continue;
        }

        if (IsFiberLayerMaterial(vol.material)) {
            fiber_builder.Add(fiber_bundle, vol.shape);
            has_fiber = true;
            ++exported;
            continue;
        }

        // ----------------------------------------------------
        // tessellate, deflection relative to the size of each edge/face
        // (an absolute one over-tessellates large volumes); good enough
        // for visualization
        // ----------------------------------------------------

        BRepMesh_IncrementalMesh mesher(vol.shape, 0.1, Standard_True, 0.5);
        mesher.Perform();

        // ----------------------------------------------------
        // write STL
        // ----------------------------------------------------

        std::string path =
            outDir + "/" + vol.name + "_" + std::to_string(exported) + ".stl";

        // binary STL: same geometry, several times smaller than ASCII
        StlAPI_Writer writer;
        writer.ASCIIMode() = Standard_False;
        writer.Write(vol.shape, path.c_str());

        std::cout
            << "VolumeSTLExporter: wrote "
            << path
            << "  (material: "
            << vol.material
            << ")"
            << std::endl;

        ++exported;
    }

    // the combined fiber-layer STL
    if (has_fiber) {
        BRepMesh_IncrementalMesh mesher(fiber_bundle, 0.1, Standard_True, 0.5);
        mesher.Perform();

        std::string path = outDir + "/fiber_bundle.stl";

        StlAPI_Writer writer;
        writer.ASCIIMode() = Standard_False;
        writer.Write(fiber_bundle, path.c_str());

        std::cout
            << "VolumeSTLExporter: wrote "
            << path
            << "  (bundled all fiber-layer volumes)"
            << std::endl;
    }

    std::cout
        << "VolumeSTLExporter: exported "
        << exported
        << " / "
        << wanted.size()
        << " requested volumes to "
        << outDir
        << std::endl;
}
