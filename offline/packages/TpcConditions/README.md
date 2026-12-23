# TPC Conditions

The `TpcConditions` package provides event-by-event access to TPC operating
conditions stored in the sPHENIX Conditions Database (CDB).

`TpcConditionsReco` retrieves the `TPC_CONDITIONS` payload for the current
run and uses the event BCO to select the most recent conditions record at or
before the event.  The resulting conditions are made available to other
Fun4All modules through a transient `TpcConditions` object on the node tree.

The `TpcConditions` object is a `PHDataNode` and is intended only for
communication between reconstruction modules.  It is not intended to be
written to an output DST.

## Event Selection

Two flags describe whether the TPC had recovered from an HV trip:

- `FieldOK` indicates that the complete GEM/transfer-gap voltage stack has
  recovered the proper total voltage required for the TPC drift field.
- `GainOK` indicates that the GEMs have recovered their appropriate operating
  voltages.

`TpcConditionsReco` returns `Fun4AllReturnCodes::ABORTEVENT` if either
`FieldOK` or `GainOK` is false.

## Available Conditions

The following quantities are available for the current event:

- Gas temperature
- Gas pressure
- `FieldOK`
- `GainOK`
- Median G4 load current for all undamaged GEMs
- Median G4 load current for the North side
- Median G4 load current for the South side
- Median G4 load current separately for R1, R2, and R3 on each side

The corresponding load-current accessors are:

```cpp
get_LoadCurrent()   // all undamaged GEMs
get_LoadNorth()     // North
get_LoadSouth()     // South

get_LoadNR1()       // North R1
get_LoadNR2()       // North R2
get_LoadNR3()       // North R3

get_LoadSR1()       // South R1
get_LoadSR2()       // South R2
get_LoadSR3()       // South R3
```

The load-current quantities are provided separately so that downstream
calibrations may select the grouping appropriate to their application.
No current-to-calibration conversion is performed by `TpcConditionsReco`.

## Using TpcConditions in a Fun4All Module

A consumer can obtain the current-event conditions using the standard PHOOL
node-tree lookup:

```cpp
#include <tpcconditions/TpcConditions.h>

#include <phool/getClass.h>

TpcConditions *conditions =
    findNode::getClass<TpcConditions>(topNode, "TpcConditions");
```

The conditions can then be accessed directly:

```cpp
float temperature = conditions->get_Temperature();
float pressure    = conditions->get_Pressure();

bool fieldOK = conditions->get_FieldOK();
bool gainOK  = conditions->get_GainOK();

float load      = conditions->get_LoadCurrent();
float loadNorth = conditions->get_LoadNorth();
float loadSouth = conditions->get_LoadSouth();

float loadNR1 = conditions->get_LoadNR1();
float loadNR2 = conditions->get_LoadNR2();
float loadNR3 = conditions->get_LoadNR3();

float loadSR1 = conditions->get_LoadSR1();
float loadSR2 = conditions->get_LoadSR2();
float loadSR3 = conditions->get_LoadSR3();
```

`TpcConditionsReco` must be registered before modules that consume the
`TpcConditions` node so that the conditions have been updated for the
current event before they are used.

## CDB Payload

The conditions are stored in CDB under

```text
TPC_CONDITIONS
```

Each payload contains a time history for one run.  The individual records
are indexed internally by BCO.  For each event, `TpcConditionsReco` selects
the latest conditions sample whose BCO is less than or equal to the event
BCO.

The payload contains the gas temperature, gas pressure, TPC HV status flags,
and individual GEM G4 currents used to calculate the load-current quantities.

## TPC Hit Pruning (`TpcHitPruner`)

`TpcHitPruner` removes hits associated with channels identified as dead or
unreliable by the TPC dead-channel calibration. It operates directly on the
TPC hit sets in `TRKR_HITSET`, before clustering and track reconstruction.
The pruning decision uses integer hit-set keys and pad indices, without
coordinate transformations or floating-point calculations in the hit loop
(other than optional QA histogram filling).

### Registration in Fun4All

Register the pruner after TPC hit unpacking and laser-event rejection, and
before modules that consume the TPC hits for physics reconstruction.

```cpp
#include <tpcconditions/TpcHitPruner.h>
R__LOAD_LIBRARY(libTpcConditions.so)
```

```cpp
auto *pruner = new TpcHitPruner();
se->registerSubsystem(pruner);
```

Here `se` is the Fun4All server. Configure the usual CDB global tag and
`TIMESTAMP` before initializing the run.

### Dead-channel calibration

The calibration is retrieved through `CDBInterface` under the name

```text
TPC_DEADCHANNELMAP
```

The payload identifies channels by side, sector, layer and pad, and includes
the reason for masking, the relative occupancy (epsilon), and a BCO key.
The reason codes are 1 (HV), 2 (FEE), 4 (SAMPA), and 0 (other low-response
channels). Pad indices use reconstruction conventions, not raw electronics
channel ordering.

The currently validated calibration is run-integrated (BCO key zero).
The implementation also provides for BCO-dependent masks using aligned
BCO buckets of width 2^29 clock ticks, with key zero as the fallback mask.
Production of time-dependent calibrations and validation of their use are
future work.

### Occupancy QA

Occupancy histogramming is enabled by default. For each of the 24 TPC
side/sector combinations, two histograms record hit occupancy as a function
of sector-local pad and layer, before and after pruning. The histograms
are registered with the standard Fun4All QA histogram manager.

The BEFORE histograms retain the information needed to evaluate and improve
the calibration; the AFTER histograms permit independent verification of
which hits were removed. The metadata histogram records the run, segment,
number of processed events, number of removed hits, and number of events
without calibration. A named object records the CDB payload path.

For specialized jobs that do not require occupancy QA, histogramming may
be disabled before run initialization:

```cpp
pruner->set_save_occupancy(false);
```

Keeping occupancy QA enabled is recommended for production. The steering
macro must save the QA histogram manager after `se->End()` using the normal
QA output mechanism. If the decision to save QA depends on the pruner's
occupancy setting, query `pruner->get_save_occupancy()` after initialization
rather than relying on the original requested setting.

### Missing calibration

If the CDB lookup returns an empty payload path, the pruner issues a warning,
continues with an empty mask, and forces occupancy QA on. No hits are removed.
The `EventsWithoutCalibration` metadata bin records the affected event count.
This allows reconstruction and diagnostic data collection to proceed without
silently treating the run as calibrated for physics analysis.

A nonempty but invalid calibration payload is an error, rather than an
ordinary missing-calibration case. The missing-calibration fallback does not
itself write a QA file; the steering macro remains responsible for saving it.

### Standalone test and analysis

The companion macros in the sPHENIX macros repository are
`Fun4All_TpcHitPruner.C` and `Analyze_TpcHitPruner.C`. The former runs the
pruner on unpacked TPC data and saves its QA output; the latter compares the
measured occupancies with the CDB calibration and checks the pruning result.

For example, from the directory containing the macros:

```sh
root -l -b -q 'Fun4All_TpcHitPruner.C(1000,79513,0)'
root -l -b -q 'Analyze_TpcHitPruner.C("TpcHitPruner_79513_0_qa.root","TpcHitPrunerAnalysis_QA.root")'
```

The example requires accessible input data, the installed reconstruction
libraries, and an appropriate CDB global tag. The analysis produces ROOT
histograms, plots, and channel-level discrepancy reports. It supports both
normal calibrated QA files and missing-calibration QA files. In the latter
case, unity is used as a diagnostic proxy for the unknown CDB epsilon, not
as a measurement of channel efficiency.

The current standalone analysis is intended for a single run-integrated
mask and single-segment QA output. Interpretation of merged metadata and
mixed or time-dependent calibration samples requires further development.

### Current scope

The real-data path has been tested with run-integrated dead-channel maps,
including a deliberately forced empty calibration response. Simulation-mode
detection and validation of the simulation path remain to be completed.
