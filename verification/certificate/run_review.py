"""Replay the finite certificate from its decimal inputs."""
from pathlib import Path
import os,sys,subprocess,tempfile,shutil
if not __debug__ or os.environ.get("PYTHONOPTIMIZE") not in (None,"","0"):
    raise RuntimeError("Assertions are required")
import flint
root=Path(__file__).resolve().parent
print("Python",sys.version.split()[0],"python-flint",flint.__version__,flush=True)
with tempfile.TemporaryDirectory(prefix='fib_review_') as folder:
    dst=Path(folder)
    for f in root.glob('*.py'):shutil.copyfile(f,dst/f.name)
    for name in ['real_boxes','coeff_check','boundaries','strong','budget','rectangles','second_matrix','integer_test']:
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-B','-u',name+'.py'],cwd=dst,check=True)
    name='sylvester_matrix.txt'
    if (root/name).exists():
        if (dst/name).read_bytes()==(root/name).read_bytes():
            print('Reference and regenerated integer matrices match byte for byte.')
        else:
            print('The regenerated integer matrix differs from the reference. Check arithmetic versions.')
            print('The exact positivity tests above used the regenerated matrix.')
            subprocess.run([sys.executable,'-B','integer_test.py'],cwd=root,check=True)
print('PASS. Finite certificate checked. Analytic steps require separate review.')
