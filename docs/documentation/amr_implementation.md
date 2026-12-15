@page amr_implementation AMR Implementation Reference

@ref amr describes what AMR does. This page describes how it is built (modules, index spaces, data layout, the
step, regrid and communication, and the invariants that are easy to break). Routines are cited by name (greppable in
`src/simulation/m_amr*.fpp`, `m_global_parameters.fpp`, `m_time_steppers.fpp`).

## Modules

Each module may `use` only those above it. Callers write `use m_amr, only: ...` because `m_amr` re-exports the chain.

| Module | Responsibility |
| :--- | :--- |
| `m_box` | Box type, per-rank partition arithmetic and the Morton key (common) |
| `m_amr_restart_io` | Fine-level restart file layout shared by the writer, the reader and post_process (common) |
| `m_global_parameters` | Block metadata pools, the working-slot mirrors, `s_amr_select_slot` |
| `m_amr_state` | Per-block module state: flat store, wave buffers, swap mirrors (`sw_*`) |
| `m_amr_distribution` | Block cost, SFC cut and owner placement, owned-block lists, box arithmetic |
| `m_amr_store` | Flat store: local index, reserve/compact, slot alloc/free, solver bridge load/store |
| `m_amr_wave` | Nonblocking exchange engine: pooled sides, post/send/wait |
| `m_amr_ghost` | Coarse-to-fine ghost fill: slab table, linear or quartic fill, quartic guard, volume-fraction closure |
| `m_amr_seam` | Fine-fine seams between same-level blocks, coarse conservative halo |
| `m_amr_exchange` | Coarse-patch gathers and the fill waves |
| `m_amr_frame` | Grid-state swap to a block or batch and back; 6-equation fine relaxation |
| `m_amr_registers` | Flux registers: capture during the RHS and reflux apply |
| `m_amr_transfer` | Prolongation, restriction, reflux and restriction waves |
| `m_amr_advance` | Batched fine RHS + RK advance, IB and Lagrangian fine services |
| `m_amr_cluster` | Berger-Rigoutsos clustering |
| `m_amr_regrid` | Tagging, box shaping, migration and slot rebuild |
| `m_amr_nest` | Child nesting for levels above 1, and the shared tag sensor |
| `m_amr_restart` | Hierarchy checkpoint (serial and MPI-IO) |
| `m_amr_stage` | Hooks called by `s_tvd_rk`: stage begin, fine stage, subcycled fine step, end-of-step fold |
| `m_phase_timing` | `rank_time_wrt` phase brackets, AMR memory table and report |
| `m_stage_hooks` | the post-RK hook lists shared by the coarse stage and the fine blocks |

## Index spaces

Mixing two of the four integer index spaces, which the compiler cannot tell apart, silently gives a wrong answer.

1. **Global slot `k`** (`1:amr_num_blocks`), replicated on every rank: `amr_block_level(k)`, `amr_block_owner(k)`,
   `amr_region_lo_all(:,k)`, `amr_region_hi_all(:,k)`, `amr_owns_all(k)`. Per-block routines read the *working* slot
   `amr_cur` set by `s_amr_select_slot` and take no slot argument. Block loops run on every rank and `cycle` on blocks
   the rank does not own. Flux registers are indexed by the global slot (through the dense map `amr_reg_of`).
2. **Local slot `loc = amr_loc_of(k)`** (`1:amr_loc_n`), per rank, defined only for owned blocks (`0` = not here). It
   indexes the last dimension of the flat store. Indices are recycled and re-densified at every reconcile
   (`s_amr_compact_store`).
3. **Box index** during regrid, where the new boxes `1:nboxes` and the old set (`old_*`) are both in scope. Reading one
   with the other's index is the classic regrid bug.
4. **Cells.** Block regions are stored in level-0 cell indices at every level. A level-`l` block's fine extent is
   `amr_ref_ratio**l * (region width) - 1`.

"Coarse" in the coupling routines means the block's parent level, which is level 0 only for level-1 blocks.

## Flat store and the solver bridge

`amr_cons_st(x, y, z, var, loc)` holds the conserved state of every owned block (`amr_stor_st` is the regrid stash). All
slots share the buffered extents `mbuf_lo:mbuf_hi`, sized for the largest block. The shared solver (`s_compute_rhs`
and the physics hooks) takes `scalar_field` arrays. A batch is therefore copied into the bridge `amr_cons_br`
(`s_amr_br_load_batch`), advanced, and copied back. A batch stacks up to `amr_bat_lim` blocks of one level along the
last dimension (offsets `amr_bat_off`). A smaller block joins a larger leader when padding wastes at most `amr_bat_pad`
of its cells. Fine blocks share one pooled `q_prim`/`rhs` scratch.

The store, which never shrinks, grows by `s_amr_st_reserve` on the device up to `amr_grow_dev_bytes` and through the
host above it.

## Grid-state swap

The solver reads module-level grid state (`m`, `n`, `p`, `idwint`, `idwbuff`, `x_cc`, `dx`, ...). `s_amr_swap_to_fine`
installs a block's (or batch's) grid, recomputes the spacing-dependent coefficients and pushes them to the device.
`s_amr_restore_coarse` puts the base grid back. Any module variable derived from the grid that a kernel reads
during the fine advance must be swapped there (see the swap contract at the `sw_*` declarations in `m_amr_state`) or
refreshed at its use site, including its device copy. CCE OpenACC reads a stale device copy.

In 2D axisymmetric coordinates (`amr_cyl`) the swap also sets `bc_y%%beg`. A block that rests on the axis gets the axis code, and every
other block gets an interior code, so the axis-row treatments (the hoop source, the viscous stress, the capillary hoop
term) act on the axis rows of a fine block and nowhere else. The swap recomputes the WENO y-coefficients for each block, since the
base grid is non-uniform at the axis. Restriction, prolongation, the ghost fill and the reflux weight each child by its volume
\f$r\,\Delta r\f$ (`f_amr_cyl_child_w`, `f_amr_cyl_child_xi`), and stacked batches are off.

AMR fails closed on physics switches. With `amr = T` the case validator rejects any logical switch set true that
is not in `AMR_VETTED_FLAGS` (`toolchain/mfc/case_validator.py`). New physics joins that list only after it meets the
swap contract above and has an AMR test.

## The step

`s_tvd_rk` calls, per RK stage:

```
s_amr_stage_begin          coarse cons halo for the coarse RHS
s_compute_rhs              level 0                                           [PH_COARSE]
s_amr_stage_fine           (lock-step only)
  fill waves               level-1 patches from level 0, then each level from its parent   [PH_HALO, PH_GATHER]
  seam halo                fine-fine faces between same-level blocks                       [PH_SEAM]
  batched advance          RHS + RK per batch, registers captured in the RHS                [PH_RHS, PH_RK, PH_SWAP]
  reflux                   level-1 faces as one wave, then one batched apply                [PH_REFLUX]
```

and after the stage loop:

```
s_amr_subcycle_fine        (subcycled only) each level takes amr_ref_ratio steps of its parent dt/ratio with time-interpolated ghosts,
                           recursively per level; then the registers correct the coarse state
s_amr_step_fold            restrict each level into its parent, bottom-up, and reflux level>=2 into its parent  [PH_RESTR]
```

## Regrid

Every `amr_regrid_int` steps, `s_amr_regrid` runs the following sequence: halo, tag (`s_amr_regrid_tag_cells`), cluster
(`s_amr_regrid_cluster_tags`), shape (pad, clamp, cap, keep clear of bodies, sources and bubble clouds), nest, and check
caps and disjointness. The routine returns early if the box set is unchanged (`amr_snap` widens this). Otherwise,
`s_amr_regrid_stash_migrate` stashes each old block at its old local index, assigns owners and ships stashes to new
owners. Then `s_amr_regrid_rebuild_slots` builds the new blocks level by level. Overlap with an old block is
copied from the stash and the rest is prolonged. Old slots are freed only after their last reader (`last_use`), after
which `s_amr_reconcile_slots` compacts the store.

## Communication

Every exchange is a wave on `m_amr_wave`, in which all receives are posted, the sends are packed and posted, and one
wait follows. No handshake is needed because both sides derive the same transfer list from replicated metadata. Matching
does not depend on posting order because messages carry keyed tags. The waves are the coarse halo, level-1 and parent
fill waves, seam halo, reflux faces, restriction and level>=2 register waves, and regrid migration. With
`amr_device_pack`, the fill waves pack and unpack in one fused kernel per family. Regrid adds a few collectives (tag
reductions, the box list, owners).

## Checking a feature {#amr-check}

The two runs must agree to roundoff in every block cell that the block's edges cannot reach during a run, since such a
cell advances exactly as the same cell of a uniform fine grid. To test this, `./mfc.sh amr_check case.py` runs the case
with one static block (the case's `amr_block_beg`/`amr_block_end`, else the central half of the domain) and on a uniform
grid at the block's resolution. The command then averages the fine run onto the block's cells and prints the largest
relative difference by distance from the block edge. The core is the cells farther from every edge than one
reconstruction stencil per Runge-Kutta stage and step. Block edges resting on a domain face a block may touch are not
coarse-fine edges and do not count, so the core reaches the cells next to such a face. The check passes when the core
differs by less than `--tol` (default `1e-8`).

With `--levels L` the case runs a static hierarchy of `L` levels and the uniform run is `amr_ref_ratio`\f$^L\f$ times
finer. The core is that of the innermost block, at the stencil reach of its level, and outer levels exclude the cells
within their own reach of their coarse-fine edges. The nested regions are taken from the run's
`[amr] static block level` lines.

The case needs a fixed `dt`, `t_step_start = 0`, and an initial condition that survives interpolation from the coarse
grid. Piecewise-constant patches whose faces lie on coarse cell faces, with part of the flow inside the core, form such
a condition. The command reports when either the initial data differs or the core never changes. The two runs are made
in `amr_check/amr` and `amr_check/fine` under the case directory. Parameters naming a file there are passed as absolute
paths, whereas input files the solver opens by a fixed relative name (e.g. `input/lag_bubbles.dat`) are not carried
over. Options after `--` go to `./mfc.sh run`.

A switch joins `AMR_VETTED_FLAGS` once a case that uses it passes this check and an AMR test covers it.

## Instrumentation

`rank_time_wrt = T` brackets the step phases (`PH_*` in `m_phase_timing`) with device-synchronizing timers and prints
mean, max and imbalance per phase as well as the block-balance report at each regrid. Regrid's rows split it into halo,
tag, cluster (bisect `cl.bis`, union `cl.uni`, merge `cl.mrg`), shape, checks (`rg.chk`: nest, snap, caps,
disjointness), owners, migration, build and reconcile. The brackets return immediately when the switch is off.

## Invariants and traps

- `amr_loc_of(k) > 0` exactly when this rank owns live block `k`. Also, `amr_st_cap >= amr_loc_n`.
- No box exceeds its level's cap (`s_amr_check_box_caps`). Same-level boxes are disjoint (`s_amr_check_box_disjoint`).
  A level>=2 box lies in exactly one parent, inside its nesting window or on its edge against a matching same-level box
  (`f_amr_nested`). Such a box's parent patch reads the parent's seam ghosts (`amr_nest_seam`). Each level's seams are
  then exchanged before the next level gathers. The reflux of such a box skips the face on the parent's edge.
- A missing `s_amr_select_slot` makes a per-block routine act on the previous block.
- Changing `amr_buf`, which sets the tag padding and also enters the box-merge distance, changes the box topology.
- The rank-to-GPU map is `mod(local_rank, ndevices)`. The `rocm-smi` numbering need not match.
