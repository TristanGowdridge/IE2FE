# IE2FE

This repository contains software used to generate the initial scenarios in the [Population-based SHM Engineered Asset Resource (PEAR)](https://github.com/dsbrennan/pear) dataset. The scripts contained within take a list of Irreducible Element (IE) models, convert them to a [LUSAS](https://www.lusas.com/) Finite Element (FE) model, run different scenarios (a loadcase) on the model, and then save the generated results in the [PBSHM Schema](https://github.com/dynamics-research-group/pbshm-schema) format.


Please note: you need a valid [LUSAS](https://www.lusas.com/) licence to run these scripts.

## Usage

There are two main ways to run the scripts: either an individual run, or as a batch where you can do multiple sets of runs.

### Individual run

In individual mode, it will process a set of IE models that are in the same directory, create a corresponding FE model, find a loadcase from the corresponding folder, and save the features.

```
python run.py `
    --ie-directory IE_DIRECTORY `
    --fe-directory FE_DIRECTORY `
    --loadcase-directory LOADCASE_DIRECTORY `
    --result-directory RESULT_DIRECTORY `
    --feature-directory FEATURE_DIRECTORY `
    --parameters-file PARAMETERS_FILE `
    --log-file LOG_FILE `
    --verbose
```

### Batch run

In batch mode, you instead pass it a list of `base` directories. It will then append the templated subdirectories to each of those base directories and run the individual run file for each base directory. This allows you to process IE models across multiple types while keeping the outputs and associates logs separate.

```
python batch.py `
    --base-directory FIRST_SUBTYPE_DIRECTORY `
    --base-directory SECOND_SUBTYPE_DIRECTORY `
    --ie-directory IE_DIRECTORY `
    --fe-directory FE_DIRECTORY `
    --loadcase-directory LOADCASE_DIRECTORY `
    --result-directory RESULT_DIRECTORY `
    --feature-directory FEATURE_DIRECTORY `
    --parameters-file PARAMETERS_FILE `
    --log-file LOG_FILE `
    --verbose
```

### Structure Types

Which specific structure type and associated rules are used for creating the model depend upon the name used for the IE model. Each file needs to have the following identifiers included in the name: structure type ID, structure subclass ID, population ID e.g `structure-2-1-1` would be a mast lattice tower for population 1.

| Structure ID | Structure Type | Subclass ID | Subclass Type |
| --- | --- | --- | --- |
| 1 | Bridge | 1 | Beam and Slab |
| 1 | Bridge | 2 | Ladder Deck |
| 2 | Mast | 1 | Lattice Tower |
| 2 | Mast | 2 | Monopole |
| 3 | Windturbine | 1 | Horizontal Axis |
| 3 | Windturbine | 2 | Vertical Axis |

### Options
| Option | Description | Default Value |
| --- | --- | --- |
| `--limit` | the maximum number of models to process | Unlimited |
| `--dispatch-clear` | the number of dispatches to LUSAS before clearing all instances | 10 |
| `--retry-count` | number of times to retry a model on a system crash | 5 |
| `--retry-timeout` | the number of seconds to wait before attempting a retry | 150 |

### Parameters

| Option | Parameter | Description | Default Values |
| --- | --- | --- | --- |
| `--vertical-direction` | `verticalDirection`| vertical direction of the FE model, the direction gravity acts in | "Z" |
| `--analysis-category` | `analysisCategory`| default setup of the FE model | "3D" |
| `--model-units` | `modelUnits`| units used in the FE model | "kN,m,t,s,C" |
| `--use-line-distance` / `--no-use-line-distance` | `useLineDistance`| use the line mesh distance as a base for all meshes in the model | True |
| `--line-mesh-spacing` | `lineMeshSpacing`| number of mesh nodes per line | [2] |
| `--line-mesh-distance` | `lineMeshDistance`| spacing used between nodes for the line mesh | [0.5] |
| `--surface-mesh-spacing` | `surfaceMeshSpacing`| spacing used between nodes for the surface mesh per edge | [0, 0] |
| `--volume-mesh-spacing` | `volumeMeshSpacing`| spacing used between nodes for the volume mesh per surface | [2, 2, 2] |
| `--n-modal-features` | `nModalFeatures`| number of modal analysis features | 10 |
| `--freq-threshold` | `freqThreshold`| frequency threshold for frequency to be included in features | 0.1 |
| `--mass-threshold` | `massThreshold`| mass threshold for frequency to be included in features | 0.01 |
| `--feature-groups` | `featureGroups`| the regex used to group the results into features | [] |
| `--loadcase-format` | `loadcaseFormat`| the regex used to match the loadcase to the model | "^{structure_label}-{subclass_id}-{population_id}-{structure_id}\.lvb$" |
| `--save-displacement` / `--no-save-displacement` | `saveDisplacement`| save displacement data | True |
| `--save-reaction` / `--no-save-reaction` | `saveReaction`| save reaction data | True |
| `--save-force-moment-beam` / `--no-save-force-moment-beam` | `saveForceMomentBeam`| save force moment beam data | True |
| `--save-force-moment-shell` / `--no-save-force-moment-shell` | `saveForceMomentShell`| save force moment shell data | True |
| `--save-loading` / `--no-save-loading` | `saveLoading`| save loading data | True |
| `--save-modal` / `--no-save-modal` | `saveModal`| save modal analysis data | True |

## Contributors

**Tristan Gowdridge** ([@tristangowdridge](https://github.com/tristangowdridge)): original author\
**Dan Brennan** ([@dsbrennan](https://github.com/dsbrennan)): PBSHM integration and architecture\
**Connor O'Higgins** ([@connorohiggins](https://github.com/connorohiggins)): LUSAS integration and testing