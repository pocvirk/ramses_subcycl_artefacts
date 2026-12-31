# patch/seed: star-formation seed in SF_PARAMS

`read_hydro_params.f90` is the official file with `iseed` added to the `&SF_PARAMS` namelist. Officially, `iseed`
(pm_parameters, the start value of the per-rank star-formation random streams, see `rans` in `pm/star_formation.f90`)
is only read in `&STELLAR_PARAMS`, which is active only with the sink-based stellar model.

The default `iseed=0` gives RAMSES's default seed, so runs without the parameter are unchanged.
Independent realizations of the same run use `iseed=2`, `iseed=3`, and so on.

Build together with the diagnostic patch:

    make ... PATCH=../study/patch/rtdiag:../study/patch/seed
