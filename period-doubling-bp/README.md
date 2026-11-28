# Period doubling and coexisting rhythms in a blood pressure regulation model

Code and data accompanying A. T. Layton, "Period Doubling and Coexisting Rhythms in a
Blood Pressure Regulation Model" (submitted to SIAM Journal on Applied Dynamical Systems).

The model is the circadian blood pressure regulation model of
https://github.com/Layton-Lab/Blood-pressure-and-circadian-rhythms (commit
7d2e190f7c6abfb10f23c34730438f06c836e8db), included unchanged in `published/`.
The analysis treats the model as an index-1 differential-algebraic system and works with
its daily return map on the differential variables.

## Contents

| Path | Contents |
| --- | --- |
| `published/` | MATLAB model equations and drivers (used by the Python code to build the DAE) |
| `pars.mat`, `equation_check.mat` | Parameters and reference values read by `code/diagnose_phase.py` |
| `code/diagnose_phase.py` | Builds the DAE and the daily integrator (`setup()`) |
| `code/sweep_adjacent.py` | Integrates a task list of (renal peak, vascular peak, sodium intake, reabsorption) cases, classifies the attractor, computes nocturnal dips |
| `code/shoot_two_day_adjacent.py` | Two-day orbit by two-node shooting; multipliers and dips |
| `code/continue_phiV.py` | Pseudo-arclength continuation of the two-day orbit in the reabsorption multiplier |
| `code/continue_orbits.py`, `code/shoot_cycle.py`, `code/reduce.py`, `code/flux.py` | Earlier continuation, shooting, Schur-complement and flux diagnostics |
| `tasks/` | Task lists for the runs reported in the paper |
| `data/` | Periodic-orbit seeds (`*.npy`) and small summary tables |
| `results/` | Summary tables from the runs reported in the paper |

## Requirements

Python 3.10 or later with NumPy, SciPy, CasADi, pandas, and Matplotlib:

    pip install -r requirements.txt

MATLAB is needed only for the drivers in `published/`.

## Running

All scripts read `pars.mat`, `equation_check.mat`, and `published/` from the working
directory. Run from the repository root:

    export OPENBLAS_NUM_THREADS=1 PYTHONPATH=code

Integrate a task list (for example, the vascular-peak verification at 16 h):

    python code/sweep_adjacent.py --tasks tasks/tasks_phiV16_verify.csv --output runs_phiV16_verify --amp .08 --va .12 --sleep 0

Continue the large two-day orbit in the reabsorption multiplier:

    python code/continue_phiV.py --help
    python code/shoot_two_day_adjacent.py --help

Large run outputs (`runs_*/`, `*.npz`) are not tracked; the summary tables that the paper
cites are in `results/`.

## Status

The scripts were written for the analyses in the paper. Integrations that do not reach a
periodic regime within the stated horizon are reported as unresolved, not as attractors.

## Citation

If you use this code, please cite the paper above and the published model repository.

## License

MIT (see `LICENSE`). The files in `published/` are from the repository cited above.
