#pragma once

#include <string>

#include <TopoDS_Shape.hxx>
#include <gp_Trsf.hxx>

struct OpticalInterface {

  int id;

  int volumeA;
  int volumeB;

  std::string nameA;
  std::string nameB;

  std::string materialA;
  std::string materialB;

  // filled by InterfaceExtractor::Extract
  std::string pv_inside;
  std::string pv_outside;
  std::string lv_inside;
  std::string lv_outside;
  std::string mat_inside;
  std::string mat_outside;
  bool is_detector = false;
  int detector_channel = -1; // GDML channel id, -1 if not a detector

  // normals point from pv_inside toward pv_outside
  TopoDS_Shape boundary;

  // VolumeInstance::id of the pv_inside volume, whose frame the interface
  // is meshed in
  int volume_inside = -1;

  // filled by SurfaceMesher
  int n_triangles = 0;
  double area_mm2 = 0.0;        // analytic area of the boundary (OCC)
  gp_Trsf world_from_frame;     // frame of pv_inside, see VolumeInstance
  std::string mesh;             // shared mesh in that frame ("" if none)

  // mesh-quality audit of that mesh (filled by SurfaceMesher)
  double mesh_area_mm2 = 0.0;   // summed over the triangles
  int n_open_edges = 0;         // edges of exactly 1 triangle: the rim of
                                // an open surface, informational only
  int n_nonmanifold_edges = 0;  // edges of more than 2 triangles
  int n_degenerate_tris = 0;    // triangles with ~zero area (harmless,
                                // e.g. at the poles of a sphere)
  bool mesh_empty = false;      // tessellation produced no triangles
};
