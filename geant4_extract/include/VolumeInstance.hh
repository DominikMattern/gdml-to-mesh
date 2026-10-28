#pragma once

#include <TopoDS_Shape.hxx>
#include <gp_Trsf.hxx>

#include <string>
#include <cstdint>

struct VolumeInstance {

    // sentinel for "no mother" (top-level volume directly under the World)
    static constexpr uint64_t kNoMother = ~0ull;

    uint64_t id;

    // id of the mother VolumeInstance, or kNoMother if the mother is the
    // (excluded) World volume
    uint64_t mother_id = kNoMother;

    std::string name;

    std::string lv_name;

    std::string material;

    TopoDS_Shape shape;

    // world <- frame of this volume: the placement of the solid in the world
    // followed by the shift onto the centre of the solid's bounding box (in
    // the solid's own frame). The shift depends on the solid only, so every
    // placement of the same logical volume gets the same frame relative to
    // its solid. Interfaces are meshed in the frame of their inside volume.
    gp_Trsf world_from_frame;
};
