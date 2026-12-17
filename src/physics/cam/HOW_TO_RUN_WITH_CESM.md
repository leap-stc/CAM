# Running ML convection scheme (Yuval-O'Gorman) with CESM3

This guide shows how to create and run a CESM test case
with the the convection scheme inferred by a machine learning model.

## Before you begin

This guide assumes you are running on Derecho and that environment variables such as `$WORK` and `$SCRATCH` are already set.

In the examples below, the case name is `test_run`.

## Clone and populate the CESM repository

Use the leap-stc fork of the [CESM3-MLe repository](https://github.com/leap-stc/CESM3-MLe). The branch with the up-to-date configuration is [mle-dev](https://github.com/leap-stc/CESM3-MLe/tree/mle-dev).

```bash
git clone https://github.com/leap-stc/CESM3-MLe.git
cd CESM3-MLe
git switch mle-dev
./bin/git-fleximod update --optional
```

> [!IMPORTANT]
> The `--optional` flag is required to fetch `FTorch`.

> [!CAUTION]
> Avoid modifying entries in `.gitmodules` inside an already populated CESM checkout. `git-fleximod` may not propagate those changes correctly on later invocations. Populating a fresh, unpopulated repository is safe.

## Create a CESM3 case

Create a test case with:

```bash
./cime/scripts/create_newcase --case $WORK/CESM_cases/test_run --compset F2000dev --res f09_f09_mg17 --project <PROJECT_ID> --run-unsupported
```

> [!NOTE]
> In the snippets above, the case is chosen by the `--compset` flag and selects the configuration.
> The `--res` flag selects the grid resolution.
> The case we present above is just for demonstration of a test case using CAM7 and you may need 
> to adapt them based on the needs of your simulation.

This creates a new case directory at `$WORK/CESM_cases/test_run`.

## Configure the case

Navigate to the case directory and apply the required shared settings:

```bash
cd $WORK/CESM_cases/test_run
./xmlchange USE_FTORCH=True
./xmlchange OS=Linux
```

> [!NOTE]
> Setting `OS=Linux` avoids an incorrect legacy Catamount target on Derecho, which can break dynamic library handling during the build. Additional background is in [this comment](https://github.com/m2lines/clubb_ML/issues/38#issuecomment-4344734458).

Here, one can also configure the duration of the test run, e.g.

```bash
./xmlchange STOP_N=6
./xmlchange STOP_OPTION=nsteps
```

would run for 6 time steps.

Then we need to initialize the setup:

```bash
./case.setup
```

After `./case.setup`, CESM creates user namelist files such as:

```text
user_nl_cam
user_nl_cice
user_nl_clm
user_nl_cpl
user_nl_docn
user_nl_docn_streams
```
## Choose a run mode

### Run with ML PUMAS disabled

Build and submit the case directly:

```bash
./case.build
./case.submit
```

### Run with the ML convection scheme enabled

Edit `user_nl_cam` and add:

```fortran
yog_scheme = 'on'

yog_nn_weights = '/glade/u/home/dkamm/CESM-MLe/NNs/convection_4mle/config_3017_new_regridding_old_HPs_corrected_100_hpa_10062026_gSAM_model.pt'
yog_nn_scale   = '/glade/u/home/dkamm/CESM-MLe/NNs/convection_4mle/config_3017_new_regridding_old_HPs_corrected_100_hpa_10062026_gSAM_metadata.nc'
SAM_sounding   = '/glade/u/home/dkamm/CESM-MLe/NNs/convection_4mle/gSAM_Sounding.nc'

```

The first parameter `yog_scheme` enables ML evaluation of the PUMAS parameterization (`on`). The second sets the path to the TorchScript model.
The third and fourth parameter set the paths to the scaling weights of the input and the SAM sounding profile for the neural network respectively. In the absence of a shared store for ML models of the MLe project, copies of these input files can currently be accesses from `/glade/u/home/dkamm/CESM-MLe/NNs/convection_4mle/` on derecho.

Then build and submit the case:

```bash
./case.build
./case.submit
```

## Monitor the run

You can monitor job progress through the PBS queueing system:

```bash
qstat -u $USER
```

Two dependent jobs are typically submitted: one to run the case and one to post-process and archive the results.

Example output. Job names will vary with the case configuration:

```text
$ qstat -u $USER

desched1:
                                                            Req'd  Req'd   Elap
Job ID          Username Queue    Jobname    SessID NDS TSK Memory Time  S Time
--------------- -------- -------- ---------- ------ --- --- ------ ----- - -----
6149848.desche* user     cpudev   run.test_* 220541   1   1   10gb 01:00 R 00:00
6149849.desche* user     cpudev   st_archiv*    --    1   1   10gb 00:20 H   --
```

## Locate outputs and logs

After both jobs succeed, outputs and **logs** are available under `$SCRATCH/archive/test_run`.

Example archive layout:

```text
$ tree $SCRATCH/archive/test_run
/glade/derecho/scratch/user/archive/test_run
├── atm
│   └── hist
│       └── test_run.cam.h0i.2006-01-17-12600.nc
├── cpl
│   └── hist
├── esp
│   └── hist
├── ice
│   └── hist
├── lnd
│   └── hist
│       ├── test_run.clm2.h0a.2006-01.nc
│       └── test_run.clm2.h0i.2006-01.nc
├── logs
│   ├── atm.log.6149848.desched1.260515-042609.gz
│   ├── CASEROOT
│   ├── cesm.log.6149848.desched1.260515-042609.gz
│   ├── drv.log.6149848.desched1.260515-042609.gz
│   ├── ice.log.6149848.desched1.260515-042609.gz
│   ├── lnd.log.6149848.desched1.260515-042609.gz
│   ├── med.log.6149848.desched1.260515-042609.gz
│   └── ocn.log.6149848.desched1.260515-042609.gz
└── ocn
    └── hist

14 directories, 11 files
```

Compressed run logs can be viewed with `zcat`, for example:

```bash
zcat atm.log.6149848.desched1.260515-042609.gz | less
```
