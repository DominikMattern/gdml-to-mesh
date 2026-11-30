"""
legend_theia/geometry.py

Scene builder for LEGEND-Theia v0.
Reads the four artifacts from gdml-to-mesh and builds a Theia Scene.

Usage
-----
Fully automatic:

    from legend_theia.geometry import build_scene
    scene, detectors, media, mat_store = build_scene("path/to/gdml-to-mesh/output")

With parts built by hand (sub-scenes, portals, ...), see `prepare_scene`:

    from legend_theia.geometry import prepare_scene
    prep = prepare_scene("path/to/gdml-to-mesh/output", ignore_lvs=[...])
"""

from __future__ import annotations

import json
import warnings
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import hephaistos as hp
import numpy as np

from theia.lookup import Table
from theia.material import Material, MaterialFlags, MaterialStore, Medium
from theia.property import FloatProperty, TableProperty
from theia.scene import MeshInstance, MeshStore, RectBBox, Scene, Transform, loadMesh
import theia.units as u
from theia.surface import (AbsorbingSurface, DielectricRoughSurface, DielectricSurface,
                           LambertianReflectingSurface, MetalRoughSurface, MetalSurface)
from theia.volume import Transparent

from .materials import (WAVELENGTH_MAX, WAVELENGTH_MIN, WAVELENGTH_N,
                        _create_equidistant_table, build_media)
from .surfaces import get_surface_for_interface, load_surfaces


def _surface_flags(surface_type: str) -> tuple[MaterialFlags, MaterialFlags]:
    """
    Map interface surface classification to Theia MaterialFlags.

    Parameters
    ----------
    surface_type
        One of 'specular', 'blackbody', 'detector', 'default'.

    Returns
    -------
    Tuple of (inward_flags, outward_flags).
    """
    if surface_type == "detector":
        return MaterialFlags.DETECTOR, MaterialFlags.DETECTOR
    return MaterialFlags(0), MaterialFlags(0)


def _wavelength_table(
    prop: dict,
    wavelength_min: float,
    wavelength_max: float,
    n_samples: int,
    clip: tuple[float, float] | None = None,
    interp_by_energy: bool = False,
) -> np.ndarray:
    """
    A wavelength-dependent surface property from surfaces.json on the global
    wavelength grid, interpolated linearly in wavelength or, with
    `interp_by_energy`, in photon energy as Geant4 does (the same as for the
    media, see legend_theia.materials). The exporter writes the points in
    Geant4's order, i.e. ascending in energy and therefore *descending* in
    wavelength, so they are sorted first.
    """
    wl = np.asarray(prop["wavelength_nm"], dtype=float)
    v  = np.asarray(prop["values"], dtype=float)
    order = np.argsort(wl)
    table = _create_equidistant_table(wl[order], v[order], wavelength_min, wavelength_max,
                                      n_samples, interp_by_energy)
    return table if clip is None else np.clip(table, *clip)


def _detector_efficiency(
    surface: dict | None,
    wavelength_min: float,
    wavelength_max: float,
    n_samples: int,
    interp_by_energy: bool = False,
) -> np.ndarray | None:
    """
    Extract wavelength-dependent detector efficiency from a surface entry.

    Parameters
    ----------
    surface
        Surface dict from surfaces.json, or None.
    wavelength_min
        Minimum wavelength in nm.
    wavelength_max
        Maximum wavelength in nm.
    n_samples
        Number of samples on the wavelength grid.
    interp_by_energy
        Interpolate linearly in photon energy, as Geant4 does.

    Returns
    -------
    Efficiency array on the global wavelength grid, or None if not available.
    """
    if surface is None:
        return None

    mpt = surface.get("MPT", {})
    if "EFFICIENCY" not in mpt:
        return None

    return _wavelength_table(mpt["EFFICIENCY"], wavelength_min, wavelength_max,
                             n_samples, clip=(0.0, 1.0), interp_by_energy=interp_by_energy)


def _surface_name(g4_surface: dict) -> str:
    return g4_surface.get("g4_name", "?")


def _surface_constant(g4_surface: dict, key: str) -> float | None:
    """
    A surface property Theia only supports as a constant. Geant4 stores the
    UNIFIED lobe constants as vectors over the photon energy; a vector that is
    not constant is replaced by its mean, with a warning.
    """
    p = g4_surface.get("MPT", {}).get(key)
    if p is None:
        return None
    if "value" in p:
        return float(p["value"])
    v = np.asarray(p["values"], dtype=float)
    if not np.allclose(v, v[0]):
        warnings.warn(
            f'{key} of surface "{_surface_name(g4_surface)}" depends on the '
            f"wavelength, which Theia cannot model; using its mean {v.mean():.4g}"
        )
        return float(v.mean())
    return float(v[0])


def _roughness_properties(g4_surface: dict) -> dict:
    """
    sigma_alpha of a UNIFIED surface, the "value" attribute of the GDML
    opticalsurface: the width (rad) of the Gaussian facet slope distribution.
    """
    if "sigma_alpha" not in g4_surface:
        raise ValueError(
            f'surfaces.json has no sigma_alpha for surface "{_surface_name(g4_surface)}"; '
            f"re-export it with the current gdml-to-mesh"
        )
    return {"roughness_parameter": FloatProperty(float(g4_surface["sigma_alpha"]))}


def _lobe_properties(g4_surface: dict) -> dict:
    """
    Split of the reflected light of a rough UNIFIED surface, following Geant4
    (G4OpBoundaryProcess::ChooseReflection): specular spike, specular lobe and
    backscatter default to 0, the Lambertian (diffuse) lobe takes the rest.
    Geant4 does not read DIFFUSELOBECONSTANT at all.

    Geant4 compares one random number against the cumulative sums spike,
    spike + lobe and spike + lobe + backscatter, so if those exceed 1 the later
    channels are cut off. That is applied here, because Theia would instead
    rescale all four to a sum of 1.
    """
    name = _surface_name(g4_surface)
    if "DIFFUSELOBECONSTANT" in g4_surface.get("MPT", {}):
        warnings.warn(f'DIFFUSELOBECONSTANT of surface "{name}" is ignored, as in Geant4')
    spike = max(_surface_constant(g4_surface, "SPECULARSPIKECONSTANT") or 0.0, 0.0)
    lobe  = max(_surface_constant(g4_surface, "SPECULARLOBECONSTANT") or 0.0, 0.0)
    back  = max(_surface_constant(g4_surface, "BACKSCATTERCONSTANT") or 0.0, 0.0)
    if spike + lobe + back > 1.0:
        warnings.warn(
            f'lobe constants of surface "{name}" sum to {spike + lobe + back:.4g} > 1; '
            f"cut off in the order spike, lobe, backscatter as in Geant4"
        )
    spike = min(spike, 1.0)
    lobe  = min(lobe, 1.0 - spike)
    back  = min(back, 1.0 - spike - lobe)
    return {
        "prob_specularspike": FloatProperty(spike),
        "prob_specularlobe":  FloatProperty(lobe),
        "prob_backscatter":   FloatProperty(back),
        "prob_diffuselobe":   FloatProperty(1.0 - spike - lobe - back),
    }


def _metal_reflectance(
    g4_surface: dict,
    inside: Medium | None,
    outside: Medium | None,
    derived_media: dict[tuple, Medium],
    wavelength_min: float,
    wavelength_max: float,
    n_samples: int,
    interp_by_energy: bool = False,
) -> tuple[dict, Medium | None, Medium | None]:
    """
    Reflectance of a dielectric-metal surface with Geant4's priority
    (G4OpBoundaryProcess::PostStepDoIt): REFLECTIVITY, else the complex
    refractive index REALRINDEX + i IMAGINARYRINDEX, else 1.

    Theia's metal models read the complex index not from the material but from
    the medium on the far side of the ray (refractive_index and
    extinction_coefficient). It is therefore attached to a copy of the metal
    medium, which is the side without a refractive index: rays never enter it,
    so the copy changes nothing but this surface. Copies with the same index
    are shared.

    Returns (material properties, inside medium, outside medium).
    """
    mpt = g4_surface.get("MPT", {})
    table = lambda key, clip=None: _wavelength_table(
        mpt[key], wavelength_min, wavelength_max, n_samples, clip=clip,
        interp_by_energy=interp_by_energy)

    if "REFLECTIVITY" in mpt:
        refl = table("REFLECTIVITY", clip=(0.0, 1.0))
        return ({"reflectivity": TableProperty(Table(refl, (wavelength_min, wavelength_max)))},
                inside, outside)

    if "REALRINDEX" in mpt and "IMAGINARYRINDEX" in mpt:
        has_index = lambda m: m is not None and "refractive_index" in m.properties
        if has_index(inside) == has_index(outside):
            raise ValueError(
                f'cannot tell the metal side of surface "{_surface_name(g4_surface)}": '
                f"exactly one of its media must lack a refractive index"
            )
        metal = outside if has_index(inside) else inside
        key = (metal.name if metal is not None else None,
               json.dumps(mpt["REALRINDEX"], sort_keys=True),
               json.dumps(mpt["IMAGINARYRINDEX"], sort_keys=True))
        if key not in derived_media:
            props = dict(metal.properties) if metal is not None else {}
            props["refractive_index"] = TableProperty(
                Table(table("REALRINDEX"), (wavelength_min, wavelength_max)))
            props["extinction_coefficient"] = TableProperty(
                Table(table("IMAGINARYRINDEX"), (wavelength_min, wavelength_max)))
            derived_media[key] = Medium(
                f"{metal.name if metal is not None else 'vacuum'}"
                f"__complex_rindex_{len(derived_media)}",
                (wavelength_min, wavelength_max), props,
                metal.physicModel if metal is not None else Transparent(),
            )
        copy = derived_media[key]
        return ({}, inside, copy) if metal is outside else ({}, copy, outside)

    # Geant4's default; Theia would otherwise compute a Fresnel reflectance
    return {"reflectivity": TableProperty.createConstTable(1.0)}, inside, outside


def _surface_model(
    g4_surface: dict | None,
    matInside: str,
    matOutside: str,
    media: dict[str, Medium],
    derived_media: dict[tuple, Medium],
    wavelength_min: float,
    wavelength_max: float,
    n_samples: int,
    interp_by_energy: bool = False,
    ) -> tuple:
    """
    Return (SurfaceModel, extra_properties, inside_medium, outside_medium) for a
    given interface.

    Parameters
    ----------
    g4_surface
        Surface dict from surfaces.json, or None.
    matInside
        Medium on the inside of the surface.
    matOutside
        Medium on the outside of the surface.
    media
        Dictionary of media.
    derived_media
        Copies of metal media carrying a surface's complex refractive index,
        shared between materials and extended by this function.
    wavelength_min
        Minimum wavelength in nm.
    wavelength_max
        Maximum wavelength in nm.
    n_samples
        Number of samples on the wavelength grid.
    interp_by_energy
        Interpolate the surface tables linearly in photon energy, as Geant4 does.

    Returns
    -------
    Tuple of (model instance, dict of extra Material properties, inside medium,
    outside medium). The media are those of `media` unless the surface needs a
    copy of the metal medium (see `_metal_reflectance`).
    """
    inside, outside = media.get(matInside), media.get(matOutside)

    def _has_rindex(med):
        return med is not None and "refractive_index" in med.properties

    both_rindex = _has_rindex(inside) and _has_rindex(outside)

    # no surface properties specified -> default case (Geant4: polished
    # dielectric_dielectric, see below); the same for a logical surface
    # without an optical surface (model "unknown"), which Geant4 ignores
    if g4_surface is None or g4_surface.get("model") == "unknown":
        if both_rindex:
            return DielectricSurface(), {}, inside, outside
        else:
            return AbsorbingSurface(), {}, inside, outside

    model     = g4_surface.get("model", "")
    surf_type = g4_surface.get("surf_type", "")
    finish    = g4_surface.get("finish", "")
    mpt       = g4_surface.get("MPT", {})
    name      = _surface_name(g4_surface)

    # Geant4 (G4OpBoundaryProcess::PostStepDoIt) kills a photon at a polished
    # or ground dielectric_dielectric surface if the medium beyond has no
    # RINDEX (status NoRINDEX), before it looks at any other property of the
    # surface - REFLECTIVITY, the lobes and EFFICIENCY included, so it is never
    # detected either. The painted finishes and dielectric_metal do not need it.
    if surf_type == "dielectric_dielectric" and finish in ("polished", "ground") \
            and not both_rindex:
        return AbsorbingSurface(), {}, inside, outside

    if model != "unified":
        raise ValueError(f"Unsupported surface model: {model!r} (surface: {name})")

    if surf_type == "dielectric_dielectric":
        if finish == "polished":
            return DielectricSurface(), {}, inside, outside
        if finish == "ground":
            props = _roughness_properties(g4_surface) | _lobe_properties(g4_surface)
            return DielectricRoughSurface(model="unified"), props, inside, outside
        if finish == "groundfrontpainted":
            # Geant4 reflects with REFLECTIVITY (default 1) and always Lambertian
            if "TRANSMITTANCE" in mpt:
                raise ValueError(
                    f"TRANSMITTANCE of groundfrontpainted surface {name} is not "
                    f"supported: Theia's Lambertian surface does not transmit"
                )
            if "REFLECTIVITY" in mpt:
                refl = _wavelength_table(mpt["REFLECTIVITY"], wavelength_min, wavelength_max,
                                         n_samples, clip=(0.0, 1.0),
                                         interp_by_energy=interp_by_energy)
                prop = TableProperty(Table(refl, (wavelength_min, wavelength_max)))
            else:
                prop = TableProperty.createConstTable(1.0)
            return LambertianReflectingSurface(), {"reflectivity": prop}, inside, outside

    elif surf_type == "dielectric_metal":
        if finish in ("polished", "ground"):
            props, inside, outside = _metal_reflectance(
                g4_surface, inside, outside, derived_media,
                wavelength_min, wavelength_max, n_samples, interp_by_energy)
            if finish == "polished":
                return MetalSurface(), props, inside, outside
            props |= _roughness_properties(g4_surface) | _lobe_properties(g4_surface)
            return MetalRoughSurface(model="unified"), props, inside, outside

    raise ValueError(
        f"Unsupported unified surface: {surf_type!r} with finish {finish!r} "
        f"(surface: {name})"
    )


def _surface_key(g4_surface: dict | None) -> tuple | None:
    """
    Everything about a surface that affects the built Material (model /
    surf_type / finish / MPT), as a hashable key.

    Interfaces with the same media, the same surface type and the same key
    share one Material. Keying on optical content rather than g4_name means
    surfaces with identical properties (e.g. all per-fiber border surfaces)
    collapse to a single Material, while genuinely different surfaces stay
    separate.
    """
    if g4_surface is None:
        return None
    return (g4_surface.get("model"), g4_surface.get("surf_type"),
            g4_surface.get("finish"),
            json.dumps(g4_surface.get("MPT", {}), sort_keys=True))


@dataclass
class Placement:
    """
    One placed mesh: what `MeshStore.createInstance` needs for an interface.

    Attributes
    ----------
    mesh
        Key of the mesh in `PreparedScene.meshes`.
    material
        Name of the material.
    transform
        Placement in the world (translation in m), or None for meshes already
        in world coordinates.
    detector_id
        Detector id of the instance (see `PreparedScene.detectors`), 0 if it is
        no detector.
    interface_id
        Id of the interface in interfaces.json.
    """

    mesh:         str
    material:     str
    transform:    Transform | None
    detector_id:  int
    interface_id: int

    def instantiate(self, mesh_store: MeshStore) -> MeshInstance:
        return mesh_store.createInstance(
            self.mesh,
            self.material,
            self.transform,
            detectorId=self.detector_id,
            scale=1.0 * u.mm,  # vertices are in mm, Theia's internal unit is m
        )


@dataclass
class PreparedScene:
    """
    The automatically built part of a scene, see `prepare_scene`.

    Attributes
    ----------
    meshes
        Every loaded mesh, keyed by its file path relative to the export
        directory (e.g. "cad/meshes/mesh_12.stl"). Vertices are in mm.
    placements
        One Placement per (not ignored) interface.
    materials
        The materials these placements reference, by name.
    media
        All media of materials.json by Geant4 material name, plus the copies of
        metal media carrying a surface's complex refractive index.
    detectors
        Detector id → GDML uid of the optical detector channel. The ids are
        compact, 0 ... N-1 in the order of the uids, so that they can index an
        `IntegratingHitResponse(detectorCount=len(detectors))`. All surfaces of
        one channel share its id.
    """

    meshes:       dict[str, hp.Mesh]
    placements:   list[Placement]
    materials:    dict[str, Material]
    media:        dict[str, Medium]
    detectors:    dict[int, int]

    def create_instances(self, mesh_store: MeshStore) -> list[MeshInstance]:
        """
        Instances of all placements. `mesh_store` must contain `meshes` under
        the same keys. Keep it alive as long as any scene built from them: the
        Scene does not hold a reference, and once the store is garbage collected
        the TLAS points at freed BLAS memory and rays silently miss.
        """
        return [p.instantiate(mesh_store) for p in self.placements]


def prepare_scene(
    output_dir: str | Path,
    *,
    ignore_lvs: Iterable[str] = (),
    wavelength_min: float = WAVELENGTH_MIN,
    wavelength_max: float = WAVELENGTH_MAX,
    n_samples: int = WAVELENGTH_N,
    step_sampling: bool = False,
    interp_by_energy: bool = False,
    surfaces_json: str | Path | None = None,
    verbose: bool = True,
) -> PreparedScene:
    """
    Build everything of a scene that follows automatically from the
    gdml-to-mesh output: media, materials, meshes and their placements.

    Parts that need to be built by hand (e.g. sub-scenes and portals) are left
    out via `ignore_lvs`. Adding the missing meshes, instances and materials and
    assembling the Scene/MultiScene is then up to the caller, e.g.::

        prep = prepare_scene(out, ignore_lvs=["fiber_core"])
        mesh_store = MeshStore(prep.meshes | {"seg": my_mesh})
        instances = prep.create_instances(mesh_store)
        instances.append(mesh_store.createInstance("seg", "my_material", trafo))
        store = MaterialStore([*prep.materials.values(), my_material],
                              media=list(prep.media.values()))
        scene = Scene(instances=instances, materials=store)

    Parameters
    ----------
    output_dir
        Root directory containing cad/ and metadata/ subdirectories.
    ignore_lvs
        Logical volumes to leave out: every interface with one of them on
        either side is skipped, i.e. neither its material nor its mesh is built.
    wavelength_min
        Minimum wavelength in nm.
    wavelength_max
        Maximum wavelength in nm.
    n_samples
        Number of uniform samples on the wavelength grid.
    step_sampling
        Build the emission CDFs of the media on the tabulated points only, as
        Geant4 does (see legend_theia.materials).
    interp_by_energy
        Interpolate and integrate the media tables, and interpolate the
        surface tables (REFLECTIVITY, EFFICIENCY, complex refractive index),
        linearly in photon energy, as Geant4 does (see legend_theia.materials).
    surfaces_json
        Surface file to use instead of the export's metadata/surfaces.json,
        e.g. a copy with modified surface properties. It must describe the
        border surfaces of the export (looked up by their physical volumes).
    verbose
        Print progress information.

    Returns
    -------
    The PreparedScene.
    """
    output_dir = Path(output_dir)
    ignore_lvs = set(ignore_lvs)

    interfaces_path = output_dir / "metadata" / "interfaces.json"
    materials_path  = output_dir / "metadata" / "materials.json"
    surfaces_path   = (output_dir / "metadata" / "surfaces.json" if surfaces_json is None
                       else Path(surfaces_json))

    # ── 1. build media ────────────────────────────────────────────────────────
    if verbose:
        print("\n[1/4] Building media from materials.json...")
    media = build_media(
        materials_path,
        wavelength_min=wavelength_min,
        wavelength_max=wavelength_max,
        n_samples=n_samples,
        step_sampling=step_sampling,
        interp_by_energy=interp_by_energy,
        verbose=verbose,
    )

    # ── 2. load interfaces and surfaces ───────────────────────────────────────
    if verbose:
        print("\n[2/4] Loading interfaces and surfaces...")
    with open(interfaces_path) as f:
        all_interfaces = json.load(f)

    known_lvs = {iface[k] for iface in all_interfaces for k in ("lv_inside", "lv_outside")}
    if unknown := ignore_lvs - known_lvs:
        warnings.warn(f"ignore_lvs not found in any interface: {sorted(unknown)}")
    interfaces = [iface for iface in all_interfaces
                  if iface["lv_inside"] not in ignore_lvs
                  and iface["lv_outside"] not in ignore_lvs]
    if verbose and ignore_lvs:
        print(f"  ignoring {len(all_interfaces) - len(interfaces)} of "
              f"{len(all_interfaces)} interfaces ({len(ignore_lvs)} LVs)")

    # Surfaces no photon can reach are skipped: photons only exist in media
    # with a refractive index, so a surface between two media without one is
    # never hit, and a detector (always pv_inside) is only hit from the outside.
    def has_rindex(name):
        med = media.get(name)
        return med is not None and "refractive_index" in med.properties

    def reachable(iface):
        if iface["surface"] == "detector":
            return has_rindex(iface["material_outside"])
        return has_rindex(iface["material_inside"]) or has_rindex(iface["material_outside"])

    n_before = len(interfaces)
    interfaces = [iface for iface in interfaces if reachable(iface)]
    if verbose and len(interfaces) < n_before:
        print(f"  skipping {n_before - len(interfaces)} unreachable interfaces")

    # compact detector ids, over the detectors that are actually built
    uids = set()
    for iface in interfaces:
        if iface["surface"] == "detector":
            if iface.get("detector_id") is None:
                raise ValueError(f'detector interface {iface["id"]} has no detector_id')
            uids.add(iface["detector_id"])
    detectors = dict(enumerate(sorted(uids)))
    detector_id = {uid: n for n, uid in detectors.items()}

    surface_index = load_surfaces(surfaces_path)

    # ── 3. build Material objects ─────────────────────────────────────────────
    if verbose:
        print("\n[3/4] Building materials...")

    materials:        dict[tuple, Material] = {}
    iface_mat_name:   dict[int, str]        = {}
    derived_media:    dict[tuple, Medium]   = {}
    for iface in interfaces:
        mat_inside  = iface["material_inside"]
        mat_outside = iface["material_outside"]
        surface     = iface["surface"]
        g4_surface  = get_surface_for_interface(iface, surface_index)
        key         = (mat_inside, mat_outside, surface, _surface_key(g4_surface))

        if key not in materials:
            # the index keeps names unique when only the surface differs
            mat_name = f"{mat_inside}__{mat_outside}__{surface}__{len(materials)}"
            flags_in, flags_out = _surface_flags(surface)

            properties = {}

            if surface == "detector":
                eff = _detector_efficiency(
                    g4_surface, wavelength_min, wavelength_max, n_samples, interp_by_energy
                )
                if eff is not None:
                    properties["efficiency"] = TableProperty(
                        Table(eff, (wavelength_min, wavelength_max))
                    )

            surf_model, surf_props, med_inside, med_outside = _surface_model(
                g4_surface, mat_inside, mat_outside, media, derived_media,
                wavelength_min, wavelength_max, n_samples, interp_by_energy)
            properties.update(surf_props)

            materials[key] = Material(
                name       = mat_name,
                inside     = med_inside,
                outside    = med_outside,
                flags      = (flags_in, flags_out),
                physicModel= surf_model,
                properties = properties if properties else None,
            )

            if verbose:
                print(f"  material: {mat_name}  flags=({flags_in}, {flags_out})")

        iface_mat_name[iface["id"]] = materials[key].name

    # ── 4. load meshes into MeshStore ─────────────────────────────────────────
    # Interfaces of congruent volumes share one mesh ("mesh"), given in the
    # local frame of their pv_inside; "transform" places it in the world.
    # Exports without them have one world-frame STL per interface ("stl").
    # Every mesh file is loaded only once.
    named_meshes: dict[str, object] = {}
    placements:   list[tuple[dict, str, Transform | None]] = []

    for iface in interfaces:
        mesh_file = iface.get("mesh") or iface["stl"]
        if mesh_file not in named_meshes:
            mesh_path = output_dir / mesh_file
            if not mesh_path.exists():
                print(f"  WARNING: mesh not found: {mesh_path}")
                named_meshes[mesh_file] = None
                continue
            named_meshes[mesh_file] = loadMesh(mesh_path)
        if named_meshes[mesh_file] is None:
            continue

        transform = None
        if iface.get("mesh") and iface.get("transform") is not None:
            matrix = np.array(iface["transform"], dtype=float)  # 3x4, translation in mm
            matrix[:, 3] *= 1.0 * u.mm
            transform = Transform(matrix)
        placements.append((iface, mesh_file, transform))

    named_meshes = {k: m for k, m in named_meshes.items() if m is not None}
    if verbose:
        print(f"\n[4/4] Loaded {len(named_meshes)} meshes for {len(placements)} interfaces")

    placements = [
        Placement(
            mesh         = mesh_file,
            material     = iface_mat_name[iface["id"]],
            transform    = transform,
            detector_id  = (detector_id[iface["detector_id"]]
                            if iface["surface"] == "detector" else 0),
            interface_id = iface["id"],
        )
        for iface, mesh_file, transform in placements
    ]

    return PreparedScene(
        meshes       = named_meshes,
        placements   = placements,
        materials    = {m.name: m for m in materials.values()},
        media        = media | {m.name: m for m in derived_media.values()},
        detectors    = detectors,
    )


def build_scene(
    output_dir: str | Path,
    *,
    wavelength_min: float = WAVELENGTH_MIN,
    wavelength_max: float = WAVELENGTH_MAX,
    n_samples: int = WAVELENGTH_N,
    step_sampling: bool = False,
    interp_by_energy: bool = False,
    surfaces_json: str | Path | None = None,
    scene_medium: str = "liquid_argon",
    verbose: bool = True,
) -> tuple[Scene, dict[int, int], dict[str, Medium], MaterialStore]:
    """
    Build a Theia Scene from gdml-to-mesh output artifacts, fully automatically:
    `prepare_scene` without ignored volumes, compiled into a single Scene.

    Parameters
    ----------
    output_dir
        Root directory containing cad/ and metadata/ subdirectories.
    wavelength_min
        Minimum wavelength in nm.
    wavelength_max
        Maximum wavelength in nm.
    n_samples
        Number of uniform samples on the wavelength grid.
    step_sampling
        See `prepare_scene`.
    interp_by_energy
        See `prepare_scene`.
    surfaces_json
        See `prepare_scene`.
    scene_medium
        Name of the bulk medium the scene is immersed in.
    verbose
        Print progress information.

    Returns
    -------
    scene
        The compiled Theia Scene ready for the propagator. It keeps its
        MeshStore alive as `scene.mesh_store`.
    detectors
        Dict mapping detector id → GDML uid, see `PreparedScene.detectors`.
    media
        Dict mapping medium name → Medium.
    mat_store
        The MaterialStore of the scene.
    """
    prep = prepare_scene(
        output_dir,
        wavelength_min=wavelength_min,
        wavelength_max=wavelength_max,
        n_samples=n_samples,
        step_sampling=step_sampling,
        interp_by_energy=interp_by_energy,
        surfaces_json=surfaces_json,
        verbose=verbose,
    )

    if verbose:
        print("\nCompiling scene...")

    mesh_store = MeshStore(prep.meshes)
    instances = prep.create_instances(mesh_store)
    mat_store = MaterialStore(
        list(prep.materials.values()),
        media=list(prep.media.values()),
    )

    scene = Scene(
        instances = instances,
        materials = mat_store,
    )
    # The Scene does not keep the MeshStore alive; once it is garbage
    # collected the TLAS points at freed BLAS memory and rays silently miss.
    scene.mesh_store = mesh_store

    if verbose:
        print(f"\nScene built successfully:")
        print(f"  interfaces : {len(instances)}")
        print(f"  meshes     : {len(prep.meshes)}")
        print(f"  materials  : {len(prep.materials)}")
        print(f"  media      : {len(prep.media)}")
        print(f"  detectors  : {len(prep.detectors)}")
        print(f"  scene_medium: {scene_medium}")

    return scene, prep.detectors, prep.media, mat_store
