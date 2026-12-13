from pathlib import Path
import subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
os.environ['OPENBLAS_NUM_THREADS']='1'
def run(path):
 print('Running',path,flush=True)
 with path.with_suffix('.log').open('wb') as log:
  subprocess.run([sys.executable,'-I',path.name],cwd=path.parent,stdout=log,stderr=subprocess.STDOUT,check=True)
 print('Finished',path,flush=True)
with ThreadPoolExecutor(3) as pool:
 list(pool.map(run,sorted((root/'CORRECTED_RESULTS').rglob('*.py'))))

