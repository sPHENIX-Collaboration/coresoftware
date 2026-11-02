# sepd_mip_calib

The sEPD MIP-scale calibration Fun4All package: fill per-tile MIP ADC spectra, fit the per-channel MIP
peak (Landau⊗Gauss), rescue low-statistics channels by slope, and write the `SEPD_NMIP_CALIB` CDB
payload — then validate the result against a target MIP peak.

## Modules (`*.cc/.h`, all SubsysReco)

| Module | Role |
|---|---|
| `SEpdMipCalib` | Event-loop **fill**: per-tile sEPD MIP ADC spectra (`h_tile_*`) behind MB-trigger / MBD-t0 / vertex / centrality selection (uses `CentralityInfo`, `MbdOut`). `arm` index 0 = South (z < 0), 1 = North. |
| `SEpdMipFitter` | Per-channel **fit**: RooFit Landau⊗Gauss → MPV, with fit-status flags (`FIT_BOUNDARY_HIT`, `FIT_EXTREME_RATIO` = σ/MPV > 55%); emits the per-channel CDB payload. |
| `SEpdSlopeRescue` | **Pass-2 slope rescue**. Reads the fitter intermediates + merged histos, applies N_min / MPV_min guardrails, writes final `SEPD_NMIP_CALIB` + `SEPD_BAD_CHANNELS` CDBTTrees + a per-run YAML manifest. All work in `End()`. |
| `SEpdMipValidator` | **Validate**: apply a calibration and check the resulting MIP peak against a target (`SetTargetMipPeak`); the source of the ring-validation plots. Ring map = `GetRingFromTile`. |

## macro/

Fun4All wrappers — `Fun4All_SEpdMipCalib.C`, `Fun4All_SEpdMipFitter.C`, `Fun4All_SEpdSlopeRescue.C`,
`Fun4All_SEpdMipValidator.C` (one per module), and `Fun4All_sEPD_MipCalib_Templates.C` (the two-template
cand-vs-EMCal calibration driver). Plotting: `compare_mip_templates.C` (local ROOT cand-vs-EMCal
comparison), `make_overlay_books.C` (per-channel book with genuine RooFit Landau⊗Gauss curves overlaid),
`probe_cdb_tags.C` (CDB tag probe).

## scripts/

`runSEpdCalib.py` (the main driver, ~21 KB) + `genSEpdCalib.sh`; CDB macros `insertSEpdCDB.C`,
`checkSEpdCDB.C`, `printSEpdCDBUrl.C`, `testSEpdCDB.C`; trend/stability plotters `plotChannelMPVTrends.C`,
`stabilityAnalysis.C`; `test_slope_rescue_run77099.sh`; `collect_transfer_bundle.sh`.

## Build (autotools)
```
./autogen.sh --prefix=$MYINSTALL && make -j4 install
```
Headers install to `sepdmipcalib/`, so include as `#include <sepdmipcalib/SEpdMipCalib.h>`.

## Housekeeping (flagged, not actioned)

- **This package is not under version control at all** — no `.git` here and no functional parent repo.
- `incoming/` is a ~2.5 GB unpruned staging dump: 7 `sepd_bundle_*.tar.gz` (300–400 MB each),
  underscore-prefixed throwaway `.C` variants, and near-duplicate timestamped `run3{pp,oo,auau}_retest*`
  dirs — nothing marks which is current.
- `scripts/` has a 142 MB `sepd_bundle_*.tar.gz` and three multi-MB `channel_mpv_trends_*.pdf` sitting
  beside the source.
