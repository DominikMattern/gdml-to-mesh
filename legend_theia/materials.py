"""
legend_theia/materials.py

Builds Theia Medium objects from metadata/materials.json.

All tables live on an equidistant wavelength grid of `n_samples` points over
[wavelength_min, wavelength_max] (samplers on [0, 1]). Two options make the
tables follow Geant4 more closely, for remage <-> Theia comparisons:

* `interp_by_energy`: Geant4 interpolates every material property linearly in
  photon *energy* (G4PhysicsVector::Value) and integrates emission spectra over
  energy. With this option the tables are built that way; otherwise linearly in
  wavelength.
* `step_sampling`: Geant4 builds the emission CDF only on the tabulated points
  and inverts it linearly in between (G4OpWLS / G4Scintillation), i.e. it
  samples a density that is constant between two points. With this option the
  CDF uses the original points as well; otherwise the spectrum is first
  resampled linearly onto `n_samples` points.

Media are named after their Geant4 material. Each one gets the volume model
that matches its properties: Fluorescent if it has any WLS property, Attenuating
if it absorbs or scatters, Transparent otherwise.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

import theia.units as u
from theia.lookup import Table
from theia.material import Medium
from theia.model import RayleighScatteringPhaseFunction
from theia.property import FloatProperty, Property, TableProperty
from theia.volume import Attenuating, Fluorescent, Transparent

# ─────────────────────────────────────────────────────────────────────────────
# Global wavelength grid — locked per base design §4
# ─────────────────────────────────────────────────────────────────────────────

WAVELENGTH_MIN: float = 110.0   # nm
WAVELENGTH_MAX: float = 700.0   # nm
WAVELENGTH_N:   int   = 512 * 64

WLS_KEYS = ("WLSABSLENGTH", "WLSMEANNUMBERPHOTONS", "WLSTIMECONSTANT", "WLSCOMPONENT")
ATTENUATION_KEYS = ("ABSLENGTH", "RAYLEIGH")


def _create_equidistant_table(wavelengths, values, wavelength_min, wavelength_max,
                              num_values=1024, interp_by_energy=False):
    """
    `values` on the equidistant wavelength grid. With `interp_by_energy` each grid
    point is evaluated by linear interpolation in E ~ 1/lambda between the
    tabulated points, as G4PhysicsVector::Value does; outside the tabulated range
    both variants clamp to the edge values, like Geant4.
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    values = np.asarray(values, dtype=float)
    grid = np.linspace(wavelength_min, wavelength_max, num_values)
    if interp_by_energy:
        # np.interp needs an ascending abscissa: energies ascend when the
        # wavelengths are reversed
        return np.interp(1.0 / grid, np.flip(1.0 / wavelengths), np.flip(values))
    return np.interp(grid, wavelengths, values)


def _length_to_coefficient(length):
    """Mean free path in mm to coefficient in 1/m."""
    return 1000.0 / np.clip(length, 1e-6, None)


def _trim_plateaus(x, cdf):
    """
    Drops the points where the spectrum is zero at either end, keeping the last
    (first) zero point as the new edge. Inverting the CDF there would otherwise
    start the PPF table at the beginning of the zero plateau, and the linear
    interpolation of the first table interval would emit photons where the
    spectrum is zero (e.g. ps_fibers is tabulated from 131 nm, but only emits
    above ~450 nm). Outside the trimmed range the CDF stays 0 resp. 1.
    """
    lo = max(np.searchsorted(cdf, 0.0, side="right") - 1, 0)
    hi = min(np.searchsorted(cdf, 1.0, side="left") + 1, len(cdf))
    return x[lo:hi], cdf[lo:hi]


def _energy_cdf(wavelengths, values, num_values, step_sampling):
    """
    Cumulative distribution of an emission spectrum in *energy* space, the way
    Geant4 builds it: the tabulated density is integrated with the trapezoid rule
    over photon energy (G4OpWLS / G4Scintillation BuildPhysicsTable) and later
    inverted by linear interpolation between exactly those points
    (G4PhysicsFreeVector::GetEnergy). With `step_sampling` the original support
    points are used, otherwise an equidistant energy grid.

    The tabulated `values` are a density per wavelength (the exporter divides
    Geant4's density per energy by lambda^2), so the density per energy is
    values * lambda^2 - exactly Geant4's numbers again, up to a constant. The
    constant hc drops out when the CDF is normalized, hence E = 1/lambda is enough.

    Returns (energies, cdf), both ascending in energy.
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    values = np.asarray(values, dtype=float)
    energies = np.flip(1.0 / wavelengths)
    density = np.flip(values * wavelengths**2)
    if not step_sampling:
        support = np.linspace(energies[0], energies[-1], num_values)
        density = np.interp(support, energies, density)
        energies = support
    cdf = cumulative_trapezoid(density, energies, initial=0)
    cdf /= cdf[-1]
    return _trim_plateaus(energies, cdf)


def _wavelength_cdf(wavelengths, values, num_values, step_sampling):
    """
    Same as `_energy_cdf`, but integrated over wavelength. Returns
    (wavelengths, cdf), both ascending.
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    values = np.asarray(values, dtype=float)
    if not step_sampling:
        support = np.linspace(wavelengths[0], wavelengths[-1], num_values)
        values = np.interp(support, wavelengths, values)
        wavelengths = support
    cdf = cumulative_trapezoid(values, wavelengths, initial=0)
    cdf /= cdf[-1]
    return _trim_plateaus(wavelengths, cdf)


def _compute_ppf(wavelengths, values, num_values=1024, step_sampling=False,
                 interp_by_energy=False):
    """
    Percent point function (inverse CDF) of an emission spectrum: the wavelength
    as a function of the random number on an equidistant grid over [0, 1].
    """
    x_values = np.linspace(0, 1, num_values)
    if interp_by_energy:
        energies, cdf = _energy_cdf(wavelengths, values, num_values, step_sampling)
        # inverting in energy gives a wavelength that *decreases* with u; flip it
        # so the table keeps the usual increasing-in-u convention (u -> 1 - u
        # leaves the sampled distribution unchanged)
        return np.flip(1.0 / np.interp(x_values, cdf, energies))
    support, cdf = _wavelength_cdf(wavelengths, values, num_values, step_sampling)
    # inverse cdf -> swap x-axis and y-axis
    return np.interp(x_values, cdf, support)


def _compute_cdf(wavelengths, values, wavelength_min, wavelength_max,
                 num_values=1024, step_sampling=False, interp_by_energy=False):
    """
    Cumulative distribution P(lambda' <= lambda) of an emission spectrum,
    tabulated over [wavelength_min, wavelength_max]. Unlike the percent point
    function this table has a physical abscissa, so it must be built on the same
    grid that the property later declares - otherwise the shader reads it at the
    wrong wavelength whenever the spectrum's support is narrower than the
    medium's wavelength range. Outside the support np.interp clamps to 0 below
    and 1 above, which is exactly the correct continuation of a CDF.

    The CDF is evaluated at the grid points between the same points the PPF
    uses, so both describe the same distribution: Fluorescent uses it to restrict
    the re-emission to longer wavelengths, as G4OpWLS restricts it to lower
    energies.
    """
    grid = np.linspace(wavelength_min, wavelength_max, num_values)
    if interp_by_energy:
        energies, cdf = _energy_cdf(wavelengths, values, num_values, step_sampling)
        # P(lambda' <= lambda) = 1 - P(E' <= 1/lambda)
        return 1.0 - np.interp(1.0 / grid, energies, cdf)
    support, cdf = _wavelength_cdf(wavelengths, values, num_values, step_sampling)
    return np.interp(grid, support, cdf)


# theia keys particle-dependent scintillation properties by the *absolute* PDG
# code of the particle appended as a suffix, with a shared "_ion" fallback for
# nuclear codes and the generic (suffix-less) property as last resort. Bare
# Geant4 keys (no particle prefix, e.g. the emission spectrum, time constants
# and RESOLUTIONSCALE, which are material- rather than particle-level) go into
# the generic keys. Geant4 treats the ELECTRON properties as the default, so
# they are written both under the electron code and into the generic keys;
# ELECTRON comes last so it overrides any bare generic.
_PARTICLE_SUFFIXES = {
    "": ("",),                    # bare/generic Geant4 keys (spectrum, ...)
    "PROTON": ("_2212",),
    "DEUTERON": ("_1000010020",),
    "TRITON": ("_1000010030",),
    "ALPHA": ("_1000020040",),
    "ION": ("_ion",),             # generic ion fallback (no single PDG code)
    "ELECTRON": ("_11", ""),      # electron code AND generic fallback
}


def _to_property(value, range_min, range_max):
    if isinstance(value, Property):
        return value
    arr = np.asarray(value)
    if arr.ndim == 0:
        return TableProperty.createConstTable(arr.item())
    return TableProperty(Table(arr, (range_min, range_max)))


def _rayleigh_phase_properties(wavelength_min, wavelength_max, num_values):
    """
    The angular Rayleigh properties, built by theia itself.

    `log_phase_function` and `phase_sampling` do NOT share an abscissa: the former
    is an `angular_property` over cos(theta) in [-1, 1], the latter a
    `numerical_sampler_property`, i.e. the inverse CDF, over the random number in
    [0, 1]. Sampling both on the same grid and declaring the same range silently
    halves the phase function's domain, so that every look-up below
    cos(theta) = 0 clamps to the forward-scattering minimum and backscattering
    comes out a factor 2 too weak. `checkMedium` catches it.

    `OpticalModel.createProperties` takes each range from the property's own
    decorator, so the two cannot drift apart.
    """
    props = RayleighScatteringPhaseFunction().createProperties(
        wavelengthRange=(wavelength_min, wavelength_max), numSamples=num_values
    )
    # createProperties also returns phase_m12/m22/m33, the Mueller matrix elements
    # of Rayleigh scattering; add them here once polarized rays are used.
    return {k: props[k] for k in ("log_phase_function", "phase_sampling")}


def build_medium(
    name: str,
    properties: dict,
    *,
    wavelength_min: float = WAVELENGTH_MIN,
    wavelength_max: float = WAVELENGTH_MAX,
    n_samples: int = WAVELENGTH_N,
    step_sampling: bool = False,
    interp_by_energy: bool = False,
) -> Medium:
    """
    Build one Theia Medium from the properties of a materials.json entry.

    Parameters
    ----------
    name
        Medium name (the Geant4 material name).
    properties
        The entry's "properties" dict.
    wavelength_min, wavelength_max
        Wavelength range of the tables in nm.
    n_samples
        Number of points of every table.
    step_sampling
        Build emission CDFs on the tabulated points only, as Geant4 does.
    interp_by_energy
        Interpolate and integrate linearly in photon energy, as Geant4 does.

    Returns
    -------
    The Medium, with a Fluorescent, Attenuating or Transparent volume model.
    """
    def table(key, scale=1.0):
        p = properties[key]
        return _create_equidistant_table(
            p["wavelength_nm"], np.asarray(p["values"], dtype=float) * scale,
            wavelength_min, wavelength_max, n_samples, interp_by_energy)

    def wavelength_property(arr):
        return _to_property(arr, wavelength_min, wavelength_max)

    def sampler(key):
        p = properties[key]
        return _to_property(
            _compute_ppf(p["wavelength_nm"], p["values"], n_samples,
                         step_sampling, interp_by_energy), 0, 1)

    def constant(key):
        return FloatProperty(float(properties[key]["value"]))

    kwargs: dict[str, Property] = {}

    if "RINDEX" in properties:
        kwargs["refractive_index"] = wavelength_property(table("RINDEX"))

    if "GROUPVEL" in properties:
        # mm/ns -> m/ns
        kwargs["group_velocity"] = wavelength_property(table("GROUPVEL", 1e-3))

    if "ABSLENGTH" in properties:
        kwargs["absorption_coef"] = wavelength_property(
            _length_to_coefficient(table("ABSLENGTH")))

    if "RAYLEIGH" in properties:
        kwargs["scattering_coef"] = wavelength_property(
            _length_to_coefficient(table("RAYLEIGH")))
        kwargs.update(_rayleigh_phase_properties(wavelength_min, wavelength_max, n_samples))

    # ── scintillation ────────────────────────────────────────────────────────
    for particle, suffix in (
        (p, s) for p, suffixes in _PARTICLE_SUFFIXES.items() for s in suffixes
    ):
        for n in (1, 2, 3):
            key = f"{particle}SCINTILLATIONCOMPONENT{n}"
            if key in properties:
                kwargs[f"scintillation_spectrum_sampler_{n}{suffix}"] = sampler(key)

            key = f"{particle}SCINTILLATIONTIMECONSTANT{n}"
            if key in properties:
                kwargs[f"scintillation_time_constant_{n}{suffix}"] = constant(key)

            # Geant4's SCINTILLATIONYIELD<n> is the branching ratio of component n
            key = f"{particle}SCINTILLATIONYIELD{n}"
            if key in properties:
                kwargs[f"scintillation_branching_ratio_{n}{suffix}"] = constant(key)

        # The yield vector is the integrated yield Y * E, a straight line through
        # the origin, so any point gives Y = value / E. The wavelength is turned
        # into an energy in eV with e/hc = 806554.394 / (eV m).
        key = f"{particle}SCINTILLATIONYIELD"
        if key in properties:
            p = properties[key]
            scint_yield = p["values"][0] * 806554.394 * p["wavelength_nm"][0] * 1e-9 / u.eV
            kwargs[f"scintillation_yield{suffix}"] = FloatProperty(float(scint_yield))

        key = f"{particle}RESOLUTIONSCALE"
        if key in properties:
            kwargs[f"scintillation_resolutionscale{suffix}"] = constant(key)

    for n in (1, 2, 3):
        key = f"SCINTILLATIONRISETIME{n}"
        if key in properties:
            kwargs[f"scintillation_rise_time_{n}"] = constant(key)

    # ── wavelength shifting ──────────────────────────────────────────────────
    fluorescent = any(k in properties for k in WLS_KEYS)
    if fluorescent:
        if "WLSABSLENGTH" in properties:
            kwargs["fluorescence_coef"] = wavelength_property(
                _length_to_coefficient(table("WLSABSLENGTH")))

        # without WLSMEANNUMBERPHOTONS G4OpWLS emits exactly one photon
        kwargs["fluorescence_efficiency"] = (
            constant("WLSMEANNUMBERPHOTONS") if "WLSMEANNUMBERPHOTONS" in properties
            else FloatProperty(1.0))

        if "WLSTIMECONSTANT" in properties:
            kwargs["fluorescence_time_shift"] = constant("WLSTIMECONSTANT")

        if "WLSCOMPONENT" in properties:
            p = properties["WLSCOMPONENT"]
            kwargs["fluorescence_emission_sampling"] = sampler("WLSCOMPONENT")
            kwargs["fluorescence_emission_quantile"] = wavelength_property(
                _compute_cdf(p["wavelength_nm"], p["values"], wavelength_min,
                             wavelength_max, n_samples, step_sampling, interp_by_energy))

    # ── volume model ─────────────────────────────────────────────────────────
    if fluorescent:
        volume_model = Fluorescent(timeModel="exponential")
    elif any(k in properties for k in ATTENUATION_KEYS):
        volume_model = Attenuating()
    else:
        volume_model = Transparent()

    return Medium(name, (wavelength_min, wavelength_max), kwargs, volume_model)


def build_media(
    materials_json: str | Path,
    *,
    wavelength_min: float = WAVELENGTH_MIN,
    wavelength_max: float = WAVELENGTH_MAX,
    n_samples: int = WAVELENGTH_N,
    step_sampling: bool = False,
    interp_by_energy: bool = False,
    verbose: bool = True,
) -> dict[str, Medium]:
    """
    Build a dict of Geant4 material name → Medium from materials.json.

    Parameters
    ----------
    materials_json
        Path to metadata/materials.json produced by gdml-to-mesh.
    wavelength_min
        Minimum wavelength in nm for the simulation grid.
    wavelength_max
        Maximum wavelength in nm for the simulation grid.
    n_samples
        Number of uniform samples of every table.
    step_sampling
        Build emission CDFs on the tabulated points only, as Geant4 does.
    interp_by_energy
        Interpolate and integrate linearly in photon energy, as Geant4 does.
    verbose
        Print every medium with its model and properties.

    Returns
    -------
    Dict mapping the Geant4 material name to a Theia Medium.
    """
    with open(materials_json) as f:
        raw = json.load(f)

    entries = raw.get("materials", raw) if isinstance(raw, dict) else raw

    media: dict[str, Medium] = {}
    for entry in entries:
        if not isinstance(entry, dict) or not entry.get("name"):
            continue
        medium = build_medium(
            entry["name"], entry.get("properties", {}),
            wavelength_min=wavelength_min, wavelength_max=wavelength_max,
            n_samples=n_samples, step_sampling=step_sampling,
            interp_by_energy=interp_by_energy,
        )
        media[medium.name] = medium
        if verbose:
            print(f"  medium: {medium.name} [{medium.physicModel.name}] "
                  f"({list(medium.properties)})")

    return media
