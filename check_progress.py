"""
Quick script to check MCMC progress by monitoring HDF5 chain files.

Usage (while Analytical_Cosmo.py is running):
    python check_progress.py
"""

from pathlib import Path
import os
from datetime import datetime

def check_progress():
    """Check progress of MCMC chains by examining HDF5 files."""
    base_dir = Path(__file__).resolve().parent
    # Chains are saved directly to path/to/chains/, not in a BAOCCSN subdirectory
    chain_dir = base_dir / "path" / "to" / "chains" / "BAOCCSN"
    
    if not chain_dir.exists():
        print(f"Chain directory not found: {chain_dir}")
        return
    
    print("=" * 70)
    print(f"MCMC Chain Progress Monitor - {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)
    print()
    
    # Expected chain files
    models = ['FLCDM', 'LCDM', 'FwCDM', 'wCDM', 'Fw0waCDM', 'w0waCDM']
    
    for model in models:
        chain_file = chain_dir / f"Chain_FlatPrior_{model}_BAOCCSN.h5"
        
        if chain_file.exists():
            size_mb = chain_file.stat().st_size / (1024 * 1024)
            mtime = datetime.fromtimestamp(chain_file.stat().st_mtime)
            age = datetime.now() - mtime
            
            # Try to get step count from HDF5 (if h5py available)
            try:
                import h5py
                with h5py.File(chain_file, 'r') as f:
                    if 'chain' in f:
                        steps = f['chain'].shape[0]
                        walkers = f['chain'].shape[1]
                        print(f"✓ {model:10s}: {steps:5d} steps, {walkers} walkers, "
                              f"{size_mb:6.2f} MB, updated {age.total_seconds():.0f}s ago")
                    else:
                        print(f"✓ {model:10s}: File exists ({size_mb:.2f} MB), "
                              f"updated {age.total_seconds():.0f}s ago")
            except ImportError:
                print(f"✓ {model:10s}: File exists ({size_mb:.2f} MB), "
                      f"updated {age.total_seconds():.0f}s ago")
            except Exception as e:
                print(f"✓ {model:10s}: File exists ({size_mb:.2f} MB), "
                      f"but error reading: {e}")
        else:
            print(f"✗ {model:10s}: Not started yet")
    
    print()
    print("=" * 70)
    print("Note: Files are written incrementally. Larger size = more steps completed.")
    print("Install 'h5py' for detailed step counts: pip install h5py")

if __name__ == "__main__":
    check_progress()

