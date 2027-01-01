# CarpetX for AsterX resistive mode

This is the CarpetX that AsterX resistive mode 0.3.0 needs (tag `resistive/v0.3.0`, branch `resistive/stable`; development continues on `resistive/next`). On top of 0.1.0, it adds the fourth-order `ARK436L2SA` IMEX integrator and a shorter path around each implicit stage for fixed spacetimes (`ODESolvers::imex_stage_base_poststep`), and it fixes periodic boundaries, subcycling and checkpoints. From 0.2.2 on, a sync also leaves the covered coarse cells of a group with the tag `restrict="no"` alone, which fourth-order resistive runs with mesh refinement need.

New in 0.3.0:

- `ODESolvers::imex_stage_base_poststep` has the value `"auto"`, which is the new default: the driver takes the shorter path where its conditions hold, and the log says which path runs. `"light"` has the same conditions. The scheduled group `ODESolvers_PostImplicitStep` and the tags `implicit_step_sets` and `implicit_step_static_thorns` belong to it.
- A sync sends the ghost zones of all groups and levels in one message per neighbour. A run stops if such a message has more values than MPI can count.
- The function `ODESolvers_IMEXFirstStageExplicit` is gone.
- The source files that took longest to compile are split.

The second point concerns every run. The first concerns a run without resistive mode only if one of its thorns gives an evolved group the tag `implicit_step_sets`; AsterX does so in resistive runs. The release notes, build steps and known limits are in the AsterX repository, https://github.com/tvh0021/AsterX, branch `resistive/stable`, in `README-resistive.md`. Its `CHANGELOG-resistive.md` lists the changes to CarpetX.

The releases 0.0.1 to 0.2.2 were published as 1.0.1 to 1.2.2; the AsterX changelog has the table of old and new names. The code of 0.2.3 is that of 0.2.2, commit `684efae3d`; only this file and `README.md` differ. The tests of 0.3.0 ran on `2f92a9bb7`. The branch `resistive/v1` stays at `684efae3d` for the thornlists of the releases 0.1.0 to 0.2.2 and gets no updates.
