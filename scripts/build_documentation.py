"""Rebuild the current epidemiological manuscript from the original saved data."""
from pathlib import Path
import os,shutil,subprocess
root=Path(__file__).resolve().parents[1]
rscript=os.environ.get('RSCRIPT') or shutil.which('Rscript') or 'C:/Program Files/R/R-4.5.1/bin/Rscript.exe'
subprocess.run([rscript,'--vanilla',str(root/'epidemiology/analysis.R'),'--report'],cwd=root,check=True)
