# Forward-LUT simulation policies

Build and install `offline/packages/PHGarfield` and then
`calibrations/tpc/TpcForwardTransport` before building `g4tpc`. The simulation
links the forward runtime library; LUT generation tools and unit-test
executables are not part of `libg4tpc`. Only `make check` links the tools
library to build synthetic adaptive-table fixtures for the consumer tests.

Legacy displacement remains the default. For a forward LUT, configure one
static map on your `PHG4TpcDistortion` instance before `Init()`.

```cpp
transport->set_application_mode(PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport);
transport->set_do_static_distortions(true);
transport->set_static_distortion_filename("lut.root");
transport->set_do_time_ordered_distortions(false);
```

Select fallback, cell policy and optional read limits before `Init()`. Changing
them after a successful load throws `std::logic_error`. For LUT generation, see
`calibrations/tpc/TpcForwardTransport/PHGarfieldForwardMap.md`.

The reader and direct fallback honor the LUT's recorded radial field extension;
the physical gas geometry must still match. Gas-model/reference drift-time
and reference-velocity differences produce warnings; they do not rescale drift
times or change diffusion. Reference velocities must remain finite and positive.
Magnetic-file checksum differences also warn: full and cropped maps can differ
as files. Users must ensure their fields agree throughout the gas volume;
geometry, zero-field mode, supported field type and field-scale mismatches still fail.

For a zero-field LUT, configure Geant with a zero uniform field or a zero-scale
field map. Also call `electronDrift->set_zero_bfield_flag(true)` on the
`PHG4TpcElectronDrift` instance before `InitRun()` to select zero-field
transverse diffusion.

The full arrival window, including extended readout, must fit
inside the pad-plane time bins or `InitRun()` rejects the configuration.

The default noncertified-cell policy is `Reject`. With direct fallback disabled,
initialization rejects a table containing noncertified leaves. Enabling
`set_garfield_boundary_fallback(true)` evaluates those leaves using the gas,
fields, geometry and integration step pinned by the LUT.

For an explicitly approximate, interpolation-based fast simulation, select
`FastApproximate` and disable fallback before `Init()`:

```cpp
transport->set_garfield_noncertified_cell_policy(
    PHG4TpcDistortion::NonCertifiedCellPolicy::FastApproximate);
transport->set_garfield_boundary_fallback(false);
```

`FastApproximate` treats leaves as follows:

| Source leaf | Result |
|---|---|
| Certified | Existing certified interpolation, unchanged |
| Mixed or sampled-all-lost | Policy discard, regardless of the direct-fallback setting |
| Numeric/budget leaf with eight usable corners | Relaxed interpolation, explicitly flagged as noncertified |
| Numeric/budget leaf without usable corners | Direct fallback only if explicitly enabled; otherwise a separately counted policy discard |

Usable corners must be finite, reaching, geometrically anchored and angularly
consistent; resulting endpoint/time values must satisfy physical bounds. The
10 µm certification guard is intentionally not enforced for relaxed queries.
Mixed, angularly ambiguous and incomplete-support cells are never blindly
interpolated. The schema-9 runtime table retains eligible noncertified corner
values directly from generation. No intermediate adaptive ROOT file, converter,
external conversion proof or source-binding setter is required. Older
experimental schemas are not accepted.

Policy discards are approximations and may remove otherwise reaching charge.
They are reported as `DiscardedByLutPolicy`, distinct from physical loss and
`Invalid`. `PHG4TpcElectronDrift` skips their charge while continuing the event;
malformed tables or invalid queries still fail. Certified output values and
the default behavior are unchanged.

The sample retains the original leaf class/reason and sets
`used_relaxed_interpolation` for relaxed results. `PrintSummary()` reports
certified-source queries, relaxed queries, physical-class policy discards,
unavailable/unsafe support and direct calls separately. Relaxed queries form a
subset of the overall `lut_reaching` count, not certified queries. ElectronDrift
also reports discarded query count and electron multiplicity, counting a shared
primary-cluster decision once and its electrons individually. Its counters
reset in module `Init` and accumulate until `End`; no truth information is used.

When detailed ElectronDrift QA is enabled, both transport modes fill the same
histograms. Tangential displacement is `r_start * delta_phi`; LUT longitudinal
displacement is the signed mean drift-time difference times the simulation
reference velocity, without creation time or diffusion. The transport-survival
fraction includes policy discards and starts outside the gas, before timing
and pad-acceptance cuts. Detailed QA remains disabled by default.

Keep fast-mode efficiency, charge loss and error measurements separate from
certified/fallback results. New physical inputs still require a matching LUT;
changing this runtime policy does not make an older physical model compatible.
