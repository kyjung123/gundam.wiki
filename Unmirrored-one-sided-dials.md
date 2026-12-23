# Unmirrored one-sided GENIE dials for GUNDAM

This page describes how we treat the four GENIE dials that only have a weight for x = +1, and how to apply the same change to your own analysis.

| Dial | Branch in the GUNDAM input file |
|---|---|
| CCQE vector form factor shape | `VecFFCCQEshape` |
| MEC decay angle | `DecayAngMEC` |
| Delta → N π decay angle | `Theta_Delta2Npi` |
| Delta → N γ decay angle | `ThetaDelta2NRad` |

> **All three parts are needed:** the converter, the GUNDAM patch and the GUNDAM config. A wrong combination runs without an error. See [Common mistakes](#common-mistakes).

## Problem

GENIE gives one weight per event, `w1`, at x = +1. The converter used to copy it to the negative side, so x = -1 had the same weight as x = +1.

- The response is then symmetric, and the spline through the points is flat at x = 0.
- The fit cannot tell +x from -x, so the likelihood can have two minima.
- Near these minima the data term can have negative curvature. The Hesse error then becomes larger than the prior.

## Solution

1. **Opposite response for x < 0.** Each event continues its own straight line:

   `w(x) = max(0, 1 + x (w1 - 1))`

   Some events have `w1 > 2`, which would give a negative weight at x = -1. Those weights are set to 0. In our sample this only happens for `DecayAngMEC`.

2. **Extra penalty for x < 0.** These dials have no physical meaning at negative x, so a steep term is added to the usual prior:

   | Range | Penalty |
   |---|---|
   | x ≥ 0 | x² |
   | x < 0 | x² + k x⁴, with k = 100 |

   The x⁴ term has zero value, slope and curvature at x = 0. It does not change the likelihood shape at x = 0, and small negative values are still allowed.

## How to apply it

### 1. Converter (medulla)

Use `to_gundam` from the [`ccpionproton`](https://github.com/kyjung123/medulla/tree/ccpionproton) branch at commit [`d565c9c`](https://github.com/kyjung123/medulla/commit/d565c9cd2164336abe9ec2f1230d7b982d9c7725) or later. The only change in the code is in `systematics/src/to_gundam.cc`:

```cpp
// weights at x = -1, -0.5, 0, 0.5, 1

// before: mirror copy
weights = { w1, w05, 1.0, w05, w1 };

// after: opposite response, not below 0
weights = { std::max(0.0, 2.0 - w1),
            std::max(0.0, 2.0 - w05),
            1.0, w05, w1 };
```

Here `w05 = 1 + 0.5 (w1 - 1)`. The dials that get this treatment are listed in `morph_names` in the same file.

Set `input.path` and `output.path` in `systematics/toml/proton_pion_gundam.toml`, then build and run from the medulla `build` directory:

```bash
make to_gundam
./systematics/to_gundam ../systematics/toml/proton_pion_gundam.toml
```

`to_gundam` overwrites an existing output file, so use a new output name. The mirrored version of the converter is in commit [`bc800cf`](https://github.com/kyjung123/medulla/commit/bc800cfc0482a4c3eeabe0cb605ee24c96a2d276).

### 2. GUNDAM 1.9

> **GUNDAM 2.3.0 or later:** no patch is needed. Skip this step and see [Newer GUNDAM versions](#newer-gundam-versions-externalconstraints).

The x⁴ term is not part of GUNDAM 1.9. We added it as a new parameter option, `lowSideQuarticPenalty`.

- **Branch:** [`ICARUSNuMIXSec/1.9.0_Main_lowSideQuarticPenalty`](https://github.com/kyjung123/gundam/tree/ICARUSNuMIXSec/1.9.0_Main_lowSideQuarticPenalty) in `kyjung123/gundam`
- **Penalty commit:** [`ef4c044f`](https://github.com/kyjung123/gundam/commit/ef4c044fc210457cda3a0c5d32017e9fa7980698)

The branch is [`ICARUSNuMIXSec/1.9.0_Main`](https://github.com/jedori0228/gundam/tree/ICARUSNuMIXSec/1.9.0_Main) of `jedori0228/gundam` (at `b133996e`) plus two commits: the penalty, and [`2d61af59`](https://github.com/kyjung123/gundam/commit/2d61af59b7fdb468de7e3b1789765fa7868bbd6b), a small `gundamCalcXsec` fix that is not related to the penalty. It makes all samples share the same normalization throw in each toy, as in [PR #1030](https://github.com/gundam-organization/gundam/pull/1030). See the [full comparison](https://github.com/jedori0228/gundam/compare/ICARUSNuMIXSec/1.9.0_Main...kyjung123:gundam:ICARUSNuMIXSec/1.9.0_Main_lowSideQuarticPenalty).

To add only the penalty to an existing GUNDAM 1.9 checkout, then rebuild:

```bash
git fetch https://github.com/kyjung123/gundam.git ICARUSNuMIXSec/1.9.0_Main_lowSideQuarticPenalty
git cherry-pick ef4c044f
```

| File (under `src/`) | Change |
|---|---|
| `ParametersManager/include/Parameter.h` | stores k for each parameter (default 0, which means off) |
| `ParametersManager/src/Parameter.cpp` | reads `lowSideQuarticPenalty` from the config |
| `StatisticalInference/Likelihood/src/LikelihoodInterface.cpp` | adds the penalty to the likelihood |

The part that adds the penalty, at the end of `evalPenaltyLikelihood`:

```cpp
// one-sided quartic penalty: k*((x - prior)/sigma)^4 for x < prior
for( const auto& par : parSet_.getParameterList() ){
  const double k{par.getLowSideQuarticPenalty()};
  if( k == 0 or not par.isEnabled() or par.isFixed() ){ continue; }
  const double t{(par.getParameterValue() - par.getPriorValue()) / par.getStdDevValue()};
  if( t < 0 ){ buffer += k * t*t*t*t; }
}
```

### 3. GUNDAM config

The dial settings are in the **GENIE dial definition file**. In our setup, the fitter config reaches it like this (paths are relative to `$GUNDAM_CONFIG_DIR`, and your file names may differ):

```
config_Fitter.yaml
├─ parameterSetList: Configs_ParameterSetList/parameterSetList_PionAngle_PionKE.yaml
│    └─ Configs_ParameterSet/GENIEDials/parameterSet_GENIEDials_kyjung.yaml
│         └─ parameterDefinitions: Configs_ParameterSet/GENIEDials/GENIEDialsDef_kyjung.yaml
└─ dataSetList: your dataset list yaml
```

| File | What to change |
|---|---|
| `GENIEDialsDef_kyjung.yaml` | the four dials, as shown below |
| dataset list yaml | the input file path: use the new `to_gundam` output from step 1 |

To keep the mirrored setup as well, copy `GENIEDialsDef_kyjung.yaml` to a new name and edit the copy. Then also copy the two files above it (`parameterSet_GENIEDials_kyjung.yaml` and the parameter set list), and make each file, starting from `config_Fitter.yaml`, point to the next copy.

In `GENIEDialsDef_kyjung.yaml`, add `lowSideQuarticPenalty` and set `useMirrorDial` to `false` for each of the four dials:

```yaml
- parameterName: "Theta_Delta2Npi"
  lowSideQuarticPenalty: 100      # new
  isEnabled: true
  dialSetDefinitions:
    - dialType: Spline
      minDialResponse: 0
      maxDialResponse: 10
      dialLeafName: "Theta_Delta2Npi"
      useMirrorDial: false        # was true
      mirrorLowEdge: -1
      mirrorHighEdge: 1
      applyCondition: "[is_data]==0"
```

With these edges, `useMirrorDial: true` folds the response back at x = -1 and x = +1. With `false`, the response continues beyond ±1 (GUNDAM extrapolates by default), so it also changes for x > 1. This option is not what made the response symmetric around x = 0; that came from the converter. The two edge lines are ignored when `useMirrorDial` is `false`.

## Newer GUNDAM versions: `externalConstraints`

GUNDAM 2.3.0 and later can add the same x⁴ penalty from the config alone, with [`externalConstraints`](https://github.com/gundam-organization/gundam/blob/2.3.1/docs/configuration/LikelihoodInterface.md#externalconstraints). The converter change (step 1) and `useMirrorDial: false` (step 3) are still needed. Leave out `lowSideQuarticPenalty`, which only exists in our 1.9 branch.

Each constraint adds `((formula - mean) / stdDev)²` to the penalty, on top of the usual prior. To get k x⁴ for x < 0 only:

| Setting | Value | Why |
|---|---|---|
| `formula` | `([dial] < 0) * [dial]^2` | x² for x < 0, and 0 for x ≥ 0 |
| `mean` | 0 | |
| `stdDev` | 1 / √k | k = 100 gives 0.1 |

The added term is then (x² / 0.1)² = 100 x⁴ for x < 0.

Add one entry per dial under `likelihoodInterfaceConfig` in the fitter config (`config_Fitter.yaml`), not in the dial definition file:

```yaml
fitterEngineConfig:
  likelihoodInterfaceConfig:
    externalConstraints:
      isEnabled: true               # off by default
      constraintsList:
        - name: "Theta_Delta2Npi_lowSide"
          parameters:
            - name: dial            # name used in the formula
              parameterSetName: "Cross section Systematics"
              parameterName: "Theta_Delta2Npi"
          formula: "([dial] < 0) * [dial]^2"
          type:
            name: gaussian
            mean: 0
            stdDev: 0.1             # 1 / sqrt(k), so k = 100
        # repeat for VecFFCCQEshape, DecayAngMEC and ThetaDelta2NRad,
        # each with its own name
```

- `parameterSetName` and `parameterName` must match your own config.
- The formula uses the parameter value itself. It assumes prior = 0 and σ = 1, as for these dials. Otherwise use `([dial] - prior) / sigma` in place of `[dial]`, with your numbers.
- Unlike `lowSideQuarticPenalty`, the constraint also stays active for fixed parameters.

We checked this config for all four dials with the GUNDAM 2.3.1 code: the added penalty is 100 x⁴ for x < 0 and 0 for x ≥ 0. We have not run a full fit with it yet.

## How to check it

**Input file.** Print a few events. The weights at -x and +x should add up to 2, unless the negative side was set to 0:

```python
import ROOT
f = ROOT.TFile.Open("your_gundam_input.root")
t = f.Get("events/nominal/selected_merged")   # your tree name
shown = 0
for ev in t:
    g = getattr(ev, "Theta_Delta2Npi").At(0)
    w = [g.GetPointY(i) for i in range(g.GetN())]
    if abs(w[-1] - 1) > 1e-6:
        print([round(v, 3) for v in w])
        shown += 1
        if shown == 5: break
```

**Fit log (1.9 branch).** There should be one line like this for each of the four dials:

```
Cross section Systematics/#50_Theta_Delta2Npi: one-sided quartic penalty below the prior, k = 100
```

**Fit result.**
- An Asimov fit returns the input values.
- The Hesse errors of the four dials are not larger than their priors.
- No dial is pulled far below 0. Small negative values are expected.

## Common mistakes

| Combination | What happens |
|---|---|
| Old input file + new config | The response is still symmetric around x = 0 |
| New input file + old config | Opposite response, but no x⁴ penalty, and the response still folds back at x = ±1 |
| `lowSideQuarticPenalty` in a GUNDAM version without our patch | It has no effect; only x² is used |
| `externalConstraints` in GUNDAM older than 2.3.0 | It has no effect; only x² is used |

## Limitations

- `k = 100` was tested with the 1μ1π1p selection. Check it again for other samples.
- The penalty only acts in the fit. `gundamCalcXsec` throws toys from the symmetric Hesse covariance, so toys can still have x < 0.
- For events with `w1 > 2`, the response at x < 0 is not a straight line, because the weights are cut at 0.
