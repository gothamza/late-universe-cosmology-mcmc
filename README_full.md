# Analytical late‑Universe cosmology (Cogato et al. 2023)

End‑to‑end pipeline to reproduce the MCMC fits in  
[Cogato et al. 2023, arXiv:2309.01375](https://ui.adsabs.harvard.edu/abs/2023arXiv230901375C) for late‑time cosmology using BAO, Cosmic Chronometers (CC), Supernovae (SN) and optional GRB probes. It builds emcee chains for six cosmological models and produces corner/trace plots and LaTeX‑ready tables.

## Repository layout

- `Analytical_Cosmo_Config.py` — model equations (ΛCDM / wCDM / w0waCDM, flat & curved), likelihoods for each probe combination, flat priors, and posterior helpers.
- `Analytical_Cosmo.py` — MCMC runner: loads BAO/CC/SN data, sets initial points, and calls emcee for each cosmology.
- `Plot_Table_Routine.py` — utilities to load chains, make trace + corner plots, and output summary tables.
- `check_progress.py` — helper script to monitor MCMC chain progress in real-time.
- `path/to/data/` — BAO, CC, SN data and covariances (GRB data not included here).
- `path/to/chains/` — sample chains (last 500 steps of full runs; full chains available on request). New runs save to probe-specific subdirectories (e.g., `BAOCCSN/`).
- `path/to/plots/` — precomputed trace and corner plots.
- `path/to/tables/` — precomputed parameter tables (LaTeX‑friendly).

## Requirements

- Python ≥ 3.8
- Packages: `numpy`, `scipy`, `astropy`, `pandas`, `matplotlib`, `emcee`, `chainconsumer`, `h5py`
- Optional (for progress bars): `tqdm`

Install into a fresh virtual environment:

```bash
python -m venv .venv
.venv\Scripts\activate   # Windows
# .venv/bin/activate     # Mac/Linux
pip install --upgrade pip
pip install numpy scipy astropy pandas matplotlib emcee chainconsumer h5py
pip install tqdm  # Optional: for progress bars
```

**Note for Windows users:** The script includes `freeze_support()` for proper multiprocessing on Windows. The code automatically handles path issues across platforms.

## Quickstart: run MCMC (default BAO+CC+SN for all models)

From the repository root:

```bash
python Analytical_Cosmo.py
```

What it does:

- Reads data from `path/to/data/`.
- Writes emcee HDF5 chains to `path/to/chains/{PROBE}/` subdirectories (one file per prior/cosmology/probe).
- Uses `nwalkers=250`, `Nsteps=5000` by default (see line ~189 in `Analytical_Cosmo.py`).
- Runs 6 cosmological models sequentially: FLCDM, LCDM, FwCDM, wCDM, Fw0waCDM, w0waCDM.

Notes:

- **First run:** Start with `Nsteps=100` for testing (~30-40 minutes for all chains). Set back to `5000` for production runs (several hours).
- **Stopping the script:** Press `Ctrl+C` to interrupt. Completed chains are saved incrementally.
- To change probes or models, edit the `run_MCMC(...)` calls near the end of `Analytical_Cosmo.py`.
- Data paths use absolute paths from the script location (works regardless of current directory).

## Monitoring Progress

### Real-time progress bars (recommended)

Install `tqdm` for visual progress indicators:

```bash
pip install tqdm
```

After installation, rerun the script to see progress bars like:

```text
100%|██████████| 5000/5000 [45:32<00:00, 1.83it/s]
```

### Manual monitoring options

**1. Check file creation and sizes:**

In a new terminal (while the script runs):

```powershell
# Windows PowerShell
Get-ChildItem path\to\chains\*.h5 | Select-Object Name, Length, LastWriteTime
```

Or watch file sizes grow in real-time:

```powershell
while ($true) { Clear-Host; Get-ChildItem path\to\chains\*.h5 | Format-Table Name, @{Label="Size (MB)";Expression={[math]::Round($_.Length/1MB,2)}}, LastWriteTime; Start-Sleep 5 }
```

**2. Verify HDF5 files are being written:**

Each completed chain saves to:

```text
path/to/chains/BAOCCSN/Chain_FlatPrior_{COSMO}_BAOCCSN.h5
```

Files are written incrementally, so you can check:

- File creation (new files appear)
- File size growth (files grow as steps complete)
- Last modified time (updates as the chain progresses)

**3. Use the progress checker script:**

A helper script `check_progress.py` monitors chain files:

```bash
# In a separate terminal (while Analytical_Cosmo.py runs)
python check_progress.py
```

This shows which chains have started, file sizes, and step counts (if `h5py` is installed).

**4. After completion - visualize results:**

Once a chain finishes, use `Plot_Table_Routine.py` to create trace and corner plots (see "Make plots and tables" section below).

## Using provided chain fragments

`path/to/chains/` contains text versions of the last 500 steps of existing runs (per probe/model). These are enough to regenerate plots/tables without re-running MCMC.

## Make plots and tables from existing chains

`Plot_Table_Routine.py` exposes helper functions; it is not a CLI script. Example session (Python REPL):

```python
from Plot_Table_Routine import plot_bestfitMCMC, table_paper

dir_chain = "path/to/chains/"   # ends with /
dir_plot  = "path/to/plots/"    # ends with /
dir_out   = "path/to/tables/"   # ends with /
chain_dim = 500                 # number of steps in stored text chains
nwalk     = 250                 # walkers used in the runs

# Plot trace + corner for flat ΛCDM with BAO+CC+SN
plot_bestfitMCMC("FLCDM", "BAOCCSN", chain_dim, nwalk, par_dim=7,
                 dir_chain=dir_chain, dir_plot=dir_plot)

# Build LaTeX-ready table for all cosmologies for the BAO+CC+SN probe
table_paper("BAOCCSN", chain_dim, nwalk, dir_chain, dir_out)
```

Adjust `par_dim` to match the model (total parameters including nuisance parameters):

- **FLCDM:** 7 params (H0, Om, M, a, b, intr, rd)
- **LCDM:** 8 params (H0, Om, OL, M, a, b, intr, rd)
- **FwCDM:** 8 params (H0, Om, w, M, a, b, intr, rd)
- **wCDM:** 9 params (H0, Om, OL, w, M, a, b, intr, rd)
- **Fw0waCDM:** 9 params (H0, Om, w0, wa, M, a, b, intr, rd)
- **w0waCDM:** 10 params (H0, Om, OL, w0, wa, M, a, b, intr, rd)

**Note:** Nuisance parameters (M, a, b, intr, rd) are included for SN, GRB, and BAO probes respectively.

## Customizing MCMC runs

- Change priors: edit `lnflatprior_*` in `Analytical_Cosmo_Config.py`.
- Change probe combinations: select the appropriate `lnflatprob{PROBE}_{MODEL}` in `Analytical_Cosmo.py`.
- Modify sampler settings: update `nwalkers`, `Nsteps`, or starting ranges near lines ~150–180.
- Add/remove datasets: edit the data-loading section in `Analytical_Cosmo.py` to point to new files.

## Outputs

- **Chains:** `path/to/chains/{PROBE}/Chain_{Prior}_{Cosmo}_{Probe}.h5` (new HDF5 runs) or `.txt` (provided fragments).  
  Example: `path/to/chains/BAOCCSN/Chain_FlatPrior_FLCDM_BAOCCSN.h5`
- **Plots:** `path/to/plots/ParStep_*.png`, `Corner_*.png`.
- **Tables:** `path/to/tables/Results_*.dat`, `Table_*_Paper.dat`.

## Troubleshooting

**Import errors:**

- Ensure `Analytical_Cosmo_Config.py` is in the same directory as `Analytical_Cosmo.py`.
- The import statement should be `from Analytical_Cosmo_Config import *` (no `.py` extension).

**Windows multiprocessing:**

- The script includes `if __name__ == "__main__":` guard for Windows compatibility.
- If you encounter multiprocessing issues, ensure you're running from the command line, not from an IDE.

**Path errors:**

- The script uses absolute paths from its location. Ensure the `path/to/data/` and `path/to/chains/` directories exist.
- Chains are saved to probe-specific subdirectories (e.g., `BAOCCSN/`), which are created automatically.

**Slow performance:**

- MCMC is computationally intensive. With 250 walkers and 5000 steps, expect several hours for all 6 chains.
- Use fewer steps (`Nsteps=100-500`) for testing.
- Install `tqdm` to see progress bars: `pip install tqdm`.

## Citation

If you use this code or derived products, please cite  
Cogato, Moresco, Amati, Cimatti 2023 — [arXiv:2309.01375](https://ui.adsabs.harvard.edu/abs/2023arXiv230901375C).
