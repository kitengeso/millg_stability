# millg_stability

FEM–BEM coupling for the **Maxwell + Landau–Lifshitz–Gilbert (LLG)** system, with a
variant that includes the **inertial (second-order in time) LLG** term. The repository
contains the solver notebooks, a stability / convergence study, and a cost comparison
of the two models.

The magnetic body is the thin box `[0,1] × [0,1] × [0,0.08]`. Inside the body the
magnetisation and the electromagnetic fields are discretised with finite elements; the
exterior field is not meshed but represented by boundary integral operators, so the
two parts are glued together through tangential traces on the surface.

> **Naming.** In this repository `mllg` means the original (non-inertial) Maxwell–LLG
> model, and `millg` / MILLG means the inertial variant. Both solver notebooks name the
> main function `MLLGfunc`, so the function name does not tell you which model you are
> running; the notebook does.

---

## Repository contents

| Notebook | What it does |
|---|---|
| `mllg_fem_bem.ipynb` | Solver for the original (non-inertial) LLG coupled to Maxwell via FEM–BEM, with CPU-time, memory and complexity profiling. |
| `millg_fem_bem.ipynb` | Same solver for the **inertial** LLG model. Adds opt-in performance switches and a verification cell. |
| `stability.ipynb` | Single-cell study: spatial convergence, time-step variation and physical-parameter variation, with error plots and convergence rates. |
| `compare_millg_vs_mllg.ipynb` | Reads the performance records written by the two solver notebooks and compares cost and scaling. |

---

## The model

Unknowns and their discretisation:

| Unknown | Space | Variable in code | DOF count |
|---|---|---|---|
| Magnetisation `m` | vector P1 Lagrange | `V3` | `nMAG` |
| Fields `E`, `H` | Nédélec `N1curl` | `X` / `fenics_space` | `nFEM` |
| Boundary traces `φ ~ μ γ_T H`, `ψ ~ −γ_T E` | RWG on the surface | `trace_space` | `nBEM` |
| LLG tangent-plane multiplier `λ` | P1 (mixed space `VV`) | `VV` | about `nMAG/3` |

**Time discretisation.** BDF of order `pt` (the notebooks use `pt = 2`, i.e. BDF2). The
exterior problem is handled with **convolution quadrature** based on the Calderón
operator (`bempp.api.operators.boundary.maxwell.multitrace_operator`), with weights
computed at the contour points `ρ·exp(2πiℓ/L)`. BDF2 needs a starting value at `t = τ`,
which `startingdata` obtains by recursively calling `MLLGfunc` with `pt = 1`.

**One time step `t_j → t_{j+1}`:**

1. Half-step for `H` (GMRES on the `N1curl` mass matrix).
2. Intermediate `E` (GMRES on the mass matrix).
3. **Coupled FEM–BEM boundary system.** GMRES on a 4×4 blocked operator of dimension
   `2·nFEM + 2·nBEM`; its boundary block is the dense Maxwell Calderón operator.
4. Correction of `E` from the recovered boundary trace.
5. **LLG update.** A saddle-point system for `(v, λ)` solved with `solve(lhs == rhs, ...)`
   (direct solve), which keeps `v ⟂ m̂`. Then `m^{j+1} = m^r + τ/δ₀ · v`.
6. Final `H` update using the new `v`.

**Inertial variant.** The only change to the time-discrete equation in
`millg_fem_bem.ipynb` is in step 5: the LLG system is scaled by `τ`, and the velocity
carries over between steps (`v ← v + τ/δ₀ · v_prev`). The non-inertial notebook does
not do this.

---

## Requirements

The notebooks were run with (recorded by the notebooks' own environment stamp):

- Python 3.8
- FEniCS / `dolfin` 2019.1.0, built with **PETSc** and **SLEPc** (the notebooks exit
  early if either is missing)
- `bempp.api` 0.3.1 (the notebooks use `bempp.api.external.fenics` and the Maxwell
  multitrace operator)
- NumPy 1.19, SciPy 1.6
- `matplotlib`, `pandas`, `psutil`

`compare_millg_vs_mllg.ipynb` only needs `json`, `numpy`, `pandas` and `matplotlib`;
it does not need FEniCS or bempp.

`millg_fem_bem.ipynb` contains compatibility fixes for newer NumPy/SciPy (`np.object`,
the removed `scipy.sparse.linalg.interface` import, and the SciPy 1.12+ `tol` → `rtol`
rename in `gmres`). `mllg_fem_bem.ipynb` only has some of them: its solver cell still
uses `np.object` and a plain `gmres(..., tol=...)` call for the coupled system. In
practice, the FEniCS/bempp stack pins you to the older environment listed above anyway.

---

## How to run

### 1. Solver notebooks (`mllg_fem_bem`, `millg_fem_bem`)

Run the cells in this order:

| Cell | Contents | Needs FEniCS/bempp | Cost |
|---|---|---|---|
| **A** | Profiling and complexity harness (`Perf`, `gmres_timed`, memory and flop models) | no | instant |
| **B** | Solver: `MLLGfunc`, `initialdata`, `startingdata` | yes | instant (definitions) |
| **C** | Convergence-study driver over a sequence of meshes | yes | hours |
| **D** | Reporting library (tables, fits, plots) | no | instant |
| **E** | Cost report from the Cell C run | no | seconds |
| **F** | Convergence / EOC tables | no | seconds |
| **G** | Cost report reconstructed from the run already stored in the notebook | no | seconds |

If you only want to see the output format, run **A → D → G**; that path needs only
NumPy, SciPy, pandas and matplotlib. `millg_fem_bem.ipynb` also has **Cell H**, an A/B
check of the opt-in switches (see below) on the coarsest mesh.

For reproducible timings, set the thread counts before starting the kernel:

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
```

Cell C writes a `data1/` directory of `.pvd` files, so create it first
(`mkdir data1`). Set `WRITE_VTK = False` to skip VTK output.

**Default settings in Cell C:** `T = 0.125`, `Nref = 4`, `pt = 2`, `ps = 1`,
`hmult = [1, 2, 3, 4]` with `h0 = 2` (so 2, 4, 6, 8 cells per edge), `hrefadd = 4`
(the reference mesh has `4·h0 + 4 = 12` cells per edge), GMRES tolerance `1e-8`, and
material parameters `eps = 1.1`, `mu = 1.2`, `sig = 1.3`, `alpha = 1.4`.
`onof = 1.0` couples Maxwell and LLG; `0.0` uncouples them.

**Outputs written by Cell C:**

- `perf_records.json` — one performance record per mesh level (written after every
  level, so an interrupted run still leaves usable data)
- `convergence_data.npz` — mesh sizes, DOF counts and maximum errors for `m`, `E`, `H`,
  `φ`, `ψ`
- `cost_summary.csv` and `fig_*.png` from the reporting cells

Both solver notebooks write to the **same file names**. To compare them, rename the
outputs after each run (see the comparison section).

**Opt-in switches (`millg_fem_bem.ipynb`).** Both default to the original behaviour:

- `ZERO_BLOCK_MODE = "sparse"` replaces the dense `np.zeros` off-diagonal blocks of the
  4×4 operator with empty CSR matrices. These explicit zeros account for most of the
  predicted storage.
- `CACHE_FEM_OPERATORS = True` reuses the FEM and trace operators between the BDF2 run
  and its BDF1 startup run on the same mesh. The Calderón operator is not cached,
  because the two runs use different frequencies.

Check them with Cell H before trusting results.

### 2. Stability study (`stability.ipynb`)

A single cell with three experiments, using the same box mesh and material parameters
as above but `hmult = [1, …, 7]` (2 to 14 cells per edge) and a reference mesh of 18
cells per edge:

1. **Spatial discretisation.** Maximum-in-time errors of `m` (L²), `E` and `H`
   (H(curl)) against the reference solution, and the L² norms of the boundary
   quantities `φ` and `ψ`. Prints experimental orders of convergence (EOC) and saves
   `convergence_{m,E,H,Phi,Psi}.png` and `error_evolution_hmult_<h>.png`.
2. **Time-step variation.** `τ ∈ {T/2, T/4, T/8, T/16}` on a fixed mesh
   (`hmult[2]`); saves `error_vs_tau.png`.
3. **Physical-parameter variation.** `alpha ∈ {0.5, 1, 1.4, 2}` and
   `Ce ∈ {0.1, 0.25, 0.5, 1}` at fixed `τ = T/4`; saves `error_vs_alpha.png` and
   `error_vs_Ce.png`.

It also writes `.pvd` files to `data2/` (create the folder first).

**Important:** this notebook does `from spaceutilities import *` and calls
`MLLGfunc(...)` without defining it. **`spaceutilities.py` is not in this repository**,
so the notebook cannot run as it stands. Add that module (it should provide
`MLLGfunc` and its helpers, as in the solver notebooks) next to the notebook. The
stored run used a reference mesh with 18 cells per edge and took on the order of half
an hour for a single boundary-operator assembly, so expect a long runtime.

### 3. Comparison (`compare_millg_vs_mllg.ipynb`)

Compares the two models on cost and scaling. It reads:

- the LLG records: `perf_records_llg.json`
- the inertial-model records: `perf_records_millg.json` (or `perf_records.json`)

Because both solver notebooks write `perf_records.json`, rename the file after each run:

```bash
# after running mllg_fem_bem.ipynb
mv perf_records.json perf_records_llg.json
# after running millg_fem_bem.ipynb
mv perf_records.json perf_records_millg.json
```

It then produces a per-level table, a matched comparison by problem size, wall-time and
memory plots against `nBEM`, empirical complexity exponents, and (if the records carry
error data) an accuracy comparison.

Two things to be aware of:

- The two models solve **different physics** and use different mesh sequences, so this
  is a **performance and scaling comparison**, not a check that they compute the same
  solution.
- In the comparison tables, the records from `mllg_fem_bem.ipynb` are labelled `MLLG`
  and the records from `millg_fem_bem.ipynb` are labelled `MILLG`. The matched
  comparison cell (section 3) selects the LLG rows with `variant.str.startswith("LLG")`,
  which matches neither label, so it finds no LLG rows and prints "Need at least one
  record from each variant" (this is what the stored output shows). The second filter,
  `startswith("MLLG")`, does not match `MILLG` either. To fix it, pass `"LLG"` instead
  of `"MLLG"` as the label for the first file in the loading cell
  (`records_to_df(load_records(llg_path), ...)`), and change the second filter to
  `startswith("MILLG")`.
- The comparison notebook's text refers to `millg_fem_bem_instrumented.ipynb`, which
  is the earlier name of `millg_fem_bem.ipynb`.

---

## Quantities and error measures

- `m`: L² error against the reference solution (`normm = 'L2'`)
- `E`, `H`: H(curl) error (`normE = normH = 'Hcurl'`)
- `φ`, `ψ`: L² norm of the boundary coefficients. With a reference solution the code
  currently takes the norm of the approximate trace itself rather than the difference
  to a reference trace, because the traces live on different boundary meshes. Treat
  the `φ` and `ψ` columns as a size indicator, not a true error.
- Rates are EOCs `log(err_k/err_{k-1}) / log(h_k/h_{k-1})` using the measured `hmax`.

If `hrefadd = 0`, the code skips the reference solution and uses a manufactured
solution defined in the notebooks instead.

---

## Cost and complexity notes

The notebooks report these main findings from their stored runs:

- **Calderón assembly dominates the runtime** and is done twice per mesh (once for the
  BDF2 system and once for the BDF1 startup run, since the two use different
  frequencies).
- The dense boundary blocks make time and memory scale roughly like `O(nBEM²)`; with
  this mesh family, which refines only in the plane, all DOF counts grow like `h⁻²`.
- A large share of predicted storage is explicit zero blocks in the 4×4 operator
  (this is what `ZERO_BLOCK_MODE = "sparse"` removes).
- GMRES iteration counts for the coupled system level off as the mesh is refined.

Suggested next steps recorded in the notebooks: sparse zero blocks, an H-matrix or FMM
assembler for the Calderón operator, and a Calderón-based preconditioner.

---

## Known issues

- `stability.ipynb` depends on a missing `spaceutilities` module (see above).
- `Ce` is unpacked from the material parameters but not used anywhere in the solver
  code in the two solver notebooks. If `spaceutilities.MLLGfunc` behaves the same way,
  the `Ce` sweep in `stability.ipynb` will show no effect.
- In the solver notebooks, `bc_space` and `snc_space` are constructed in `MLLGfunc` but
  never used.
- The `.pvd` files are opened with the reference mesh and then written with functions
  from every level in turn, so all levels end up in one time series.
- The `if (i > 0)` branches in the original EOC loops index 2-D arrays that are 1-D
  when `mult` has a single entry; they are unreachable with `mult = [1]`.

---

## Citation / license

No license or citation information is included in this repository yet. Add them before
sharing or reusing the code.
